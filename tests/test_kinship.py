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


def test_gwas_default_kinship_is_vanraden(dataset, tmp_path):
    """Without --kinship-method, FaST-LMM uses the VanRaden matrix (same p-values)."""
    runs = {}
    for name, extra in (("default", []), ("vanraden", ["--kinship-method", "vanraden"])):
        out = tmp_path / name
        assert run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                       "--algo", "FaST-LMM", *extra, "--out", out, "--no-plots", "--quiet") == 0
        assert (out / "kinship_vanraden.npy").is_file()
        runs[name] = pd.read_csv(out / "gwas_results.csv").set_index("SNP").PValue
    np.testing.assert_allclose(runs["default"], runs["vanraden"].reindex(runs["default"].index))


def test_gwas_kinship_method_loco_still_available(dataset, tmp_path):
    for method in ("loco", "fastlmm"):
        out = tmp_path / method
        assert run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                       "--algo", "FaST-LMM", "--kinship-method", method, "--out", out,
                       "--no-plots", "--quiet") == 0
        assert not (out / "kinship_vanraden.npy").exists()
        res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
        assert res.iloc[0]["SNP"] == dataset["causal_snp"]


def test_pipeline_default_vanraden_when_called_directly(dataset, tmp_path):
    """The interface and batch GWAS call run_gwas_lmm directly: VanRaden by default."""
    from plantvarfilter.cli import _load_bed_pheno

    gwas, _bed, bed_fixed, pheno, chrom_mapping = _load_bed_pheno(dataset["prefix"], dataset["pheno"])
    out_csv = str(tmp_path / "gwas_results.csv")
    logs = []
    df, _ = gwas.run_gwas_lmm(bed_fixed, pheno, chrom_mapping, lambda m, *a, **k: logs.append(m),
                              out_csv, "FaST-LMM", dataset["prefix"] + ".bed", None, 0)
    assert (tmp_path / "kinship_vanraden.npy").is_file()
    assert any("VanRaden" in m for m in logs)
    assert df.sort_values("PValue").iloc[0]["SNP"] == dataset["causal_snp"]


def test_unknown_kinship_method_is_rejected():
    import pytest
    from plantvarfilter.gwas_pipeline import normalize_kinship_method

    assert normalize_kinship_method(None) == "vanraden"
    assert normalize_kinship_method("FastLMM") == "loco"
    with pytest.raises(ValueError):
        normalize_kinship_method("ibs")