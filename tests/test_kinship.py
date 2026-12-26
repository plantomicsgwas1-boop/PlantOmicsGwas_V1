"""VanRaden genomic relationship matrix and external kinship in FaST-LMM."""

import numpy as np
import pandas as pd

from conftest import run_cli


def _direct_vanraden(prefix):
    from pysnptools.snpreader import Bed

    g = Bed(prefix, count_A1=False).read(dtype="float64").val
    p = np.nanmean(g, axis=0) / 2.0
    keep = np.minimum(p, 1 - p) >= 0.01
    g, p = g[:, keep], p[keep]
    z = np.where(np.isnan(g), 0.0, g - 2 * p)
    return z @ z.T / (2 * np.sum(p * (1 - p)))


def test_vanraden_matches_formula(dataset, tmp_path):
    from plantvarfilter.population_structure import vanraden_grm

    out = str(tmp_path / "k.npy")
    grm = vanraden_grm(dataset["prefix"], out, chunk_size=97)  # several chunks
    np.testing.assert_allclose(grm, _direct_vanraden(dataset["prefix"]), rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(np.load(out), grm)
    # unrelated, outbred samples: diagonal close to 1
    assert abs(np.mean(np.diag(grm)) - 1.0) < 0.1
    ids = pd.read_csv(tmp_path / "k.iid.tsv", sep="\t")
    assert list(ids.columns) == ["FID", "IID"] and len(ids) == grm.shape[0]


def test_kinship_command_then_gwas_with_external_kinship(dataset, tmp_path):
    kin = tmp_path / "grm.npy"
    assert run_cli("kinship", "--bed", dataset["prefix"], "--out", kin, "--quiet") == 0
    assert (tmp_path / "grm.iid.tsv").is_file()

    out = tmp_path / "gwas"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "FaST-LMM", "--kinship", kin, "--out", out,
                 "--no-plots", "--quiet")
    assert rc == 0
    res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]


def test_gwas_kinship_method_vanraden(dataset, tmp_path):
    out = tmp_path / "gwas"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "FaST-LMM", "--kinship-method", "vanraden", "--out", out,
                 "--no-plots", "--quiet")
    assert rc == 0
    assert (out / "kinship_vanraden.npy").is_file()
    res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]
    assert res.iloc[0]["PValue"] < 0.05 / 600