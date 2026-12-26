"""End-to-end CLI tests for every single-trait GWAS method."""

import shutil

import pandas as pd
import pytest

from conftest import run_cli

PVALUE_METHODS = ["FaST-LMM", "Linear regression"]
ML_METHODS = ["RandomForest", "XGBoost", "Ridge"]


@pytest.mark.parametrize("algo", PVALUE_METHODS)
def test_gwas_pvalue_methods_find_causal_snp(dataset, tmp_path, algo):
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", algo, "--out", out, "--quiet")
    assert rc == 0

    res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
    assert len(res) == 600
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]
    assert res.iloc[0]["PValue"] < 0.05 / 600
    assert (out / "manhatten_plot.png").is_file()
    assert (out / "qq_plot.png").is_file()


@pytest.mark.parametrize("algo", ML_METHODS)
def test_gwas_ml_methods_rank_causal_snp_first(dataset, tmp_path, algo):
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", algo, "--out", out, "--estimators", "50", "--quiet")
    assert rc == 0

    res = pd.read_csv(out / "gwas_results.csv").sort_values("MarkerScore", ascending=False)
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]


def test_plot_top_n_keeps_every_marker_in_results(dataset, tmp_path):
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "FaST-LMM", "--out", out, "--plot-top-n", "20", "--quiet")
    assert rc == 0
    assert len(pd.read_csv(out / "gwas_results.csv")) == 600


def test_deprecated_plot_limit_alias_still_accepted(dataset, tmp_path):
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "Linear regression", "--out", tmp_path / "out",
                 "--plot-limit", "5e-8", "--no-plots", "--quiet")
    assert rc == 0


@pytest.mark.skipif(shutil.which("plink2") is None, reason="plink2 not on PATH")
def test_gwas_glm_plink2(dataset, tmp_path):
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "GLM-PLINK2", "--out", out, "--quiet")
    assert rc == 0
    res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]