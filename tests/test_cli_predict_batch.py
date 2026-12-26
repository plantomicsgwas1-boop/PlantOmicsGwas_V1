"""CLI tests for genomic prediction and multi-trait (batch) GWAS."""

import pandas as pd
import pytest

from conftest import run_cli


@pytest.mark.parametrize("model", ["LMM", "GBLUP", "RandomForest", "XGBoost", "Ridge"])
def test_predict_every_model(dataset, tmp_path, model):
    out = tmp_path / "out"
    rc = run_cli("predict", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--model", model, "--out", out, "--models", "2",
                 "--estimators", "50", "--no-plots", "--quiet")
    assert rc == 0
    assert (out / "gp_predictions.csv").is_file()


@pytest.mark.parametrize("algo", ["FaST-LMM", "RandomForest", "XGBoost", "Ridge"])
def test_batch_gwas_every_trait(dataset, tmp_path, algo):
    out = tmp_path / "out"
    rc = run_cli("batch-gwas", "--bed", dataset["prefix"], "--pheno", dataset["multi"],
                 "--algo", algo, "--out", out, "--estimators", "50", "--quiet")
    assert rc == 0

    summary = pd.read_csv(out / "batch_gwas_summary.csv").set_index("Trait")
    assert list(summary.index) == ["t1", "t2"]
    assert summary.loc["t1", "Top_hit"] == dataset["causal_snp"]
    if algo == "FaST-LMM":
        assert summary.loc["t1", "ScoreType"] == "PValue"
        assert 0.5 < summary.loc["t2", "LambdaGC"] < 1.5
    else:
        assert summary.loc["t1", "ScoreType"] == "MarkerScore"


def test_batch_gwas_accepts_gui_algorithm_names(dataset, tmp_path):
    from plantvarfilter.batch_gwas import run_batch_gwas_for_all_traits
    from plantvarfilter.gwas_pipeline import GWAS
    from plantvarfilter.helpers import HELPERS

    result = run_batch_gwas_for_all_traits(
        gwas=GWAS(), helper=HELPERS(), bed_path=dataset["prefix"] + ".bed",
        pheno_path=dataset["multi"], cov_path=None, algorithm="Ridge Regression",
        out_dir=str(tmp_path / "out"), log_fn=lambda *a, **k: None,
    )
    assert len(result["per_trait"]) == 2