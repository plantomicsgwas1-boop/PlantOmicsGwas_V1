"""Population-structure correction with LD-pruned principal components.

Synthetic data: two sub-populations with different allele frequencies and a
phenotype that differs between them but has no causal SNP. Without correction
every marker that differs in frequency looks associated (lambda_GC >> 1).
"""

import json
import shutil

import numpy as np
import pandas as pd
import pytest

from conftest import run_cli


@pytest.fixture(scope="module")
def structured(tmp_path_factory):
    from pysnptools.snpreader import Bed, SnpData

    root = tmp_path_factory.mktemp("structured")
    rng = np.random.default_rng(5)
    n, m = 200, 2000
    pop = np.repeat([0, 1], n // 2)
    base = rng.uniform(0.1, 0.9, m)
    shifted = np.clip(base + rng.normal(0.0, 0.15, m), 0.02, 0.98)
    geno = rng.binomial(2, np.where(pop[:, None] == 0, base, shifted)).astype(float)

    # Add 200 exact copies of existing markers: perfect LD that pruning must remove.
    dup = rng.choice(m, 200, replace=False)
    geno = np.concatenate([geno, geno[:, dup]], axis=1)
    m_total = geno.shape[1]
    chrom = np.repeat([1, 2, 3, 4], m_total // 4)
    order = np.argsort(np.r_[np.arange(m), dup + 0.5])  # place copies next to originals
    geno = geno[:, order]
    bp = np.tile(np.arange(1, m_total // 4 + 1) * 1000, 4)

    prefix = str(root / "struct")
    Bed.write(prefix,
              SnpData(iid=np.array([[f"F{i}", f"S{i}"] for i in range(n)]),
                      sid=np.array([f"c{c}_{p}" for c, p in zip(chrom, bp)]),
                      val=geno, pos=np.c_[chrom, np.zeros(m_total), bp]),
              count_A1=False, _require_float32_64=False)

    y = 1.0 * pop + rng.normal(0.0, 1.0, n)
    pheno = root / "pheno.txt"
    pd.DataFrame({"FID": [f"F{i}" for i in range(n)], "IID": [f"S{i}" for i in range(n)],
                  "y": y}).to_csv(pheno, sep="\t", header=False, index=False)
    return {"prefix": prefix, "pheno": str(pheno), "pop": pop, "m": m, "root": root}


def test_pc1_separates_subpopulations(structured, tmp_path):
    from plantvarfilter.population_structure import compute_pca_covariates

    out = tmp_path / "pcs.txt"
    res = compute_pca_covariates(structured["prefix"], str(out), n_pcs=3)
    pcs = pd.read_csv(out, sep="\t", header=None)
    assert pcs.shape == (200, 5)
    assert abs(np.corrcoef(pcs[2], structured["pop"])[0, 1]) > 0.95
    assert res.variance_explained[0] > res.variance_explained[1]


def test_ld_pruning_removes_duplicate_markers(structured, tmp_path):
    from plantvarfilter.population_structure import compute_pca_covariates

    res = compute_pca_covariates(structured["prefix"], str(tmp_path / "p.txt"), n_pcs=2)
    assert res.n_markers_used <= structured["m"]


def _lambda(out_dir, *extra):
    import io
    from contextlib import redirect_stdout

    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = run_cli("gwas", *extra, "--out", out_dir, "--no-plots", "--quiet")
    assert rc == 0
    text = buf.getvalue()
    obj, _ = json.JSONDecoder().raw_decode(text[text.index("{"):])
    return obj


def test_default_pcs_correct_inflation_in_linear_regression(structured, tmp_path):
    args = ("--bed", structured["prefix"], "--pheno", structured["pheno"],
            "--algo", "Linear regression")
    uncorrected = _lambda(tmp_path / "raw", *args, "--pcs", "0")
    corrected = _lambda(tmp_path / "pcs", *args)
    assert uncorrected["lambda_gc"] > 1.5
    assert corrected["lambda_gc"] < 1.15
    assert corrected["pca"]["n_pcs"] == 3


def test_fastlmm_gets_no_pcs_by_default(structured, tmp_path):
    out = _lambda(tmp_path / "lmm", "--bed", structured["prefix"],
                  "--pheno", structured["pheno"], "--algo", "FaST-LMM")
    assert out["pca"] is None


@pytest.mark.skipif(shutil.which("plink2") is None, reason="plink2 not on PATH")
def test_glm_plink2_with_pcs(structured, tmp_path):
    out = _lambda(tmp_path / "glm", "--bed", structured["prefix"],
                  "--pheno", structured["pheno"], "--algo", "GLM-PLINK2")
    assert out["pca"]["n_pcs"] == 3
    assert out["lambda_gc"] < 1.15