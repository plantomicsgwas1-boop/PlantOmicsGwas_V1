"""GBLUP / rrBLUP with REML variance components."""

import json

import numpy as np
import pandas as pd
import pytest

from conftest import run_cli


def _polygenic(n=300, m=1500, h2=0.5, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.binomial(2, rng.uniform(0.05, 0.5, m), size=(n, m)).astype(float)
    g = (X - X.mean(0)) @ rng.normal(0.0, 1.0, m)
    g = (g - g.mean()) / g.std()
    y = np.sqrt(h2) * g + np.sqrt(1 - h2) * rng.normal(size=n) + 5.0
    return X, y


def test_predictions_equal_ridge_with_reml_penalty():
    from sklearn.linear_model import Ridge
    from plantvarfilter.gblup import GBLUPRegressor

    X, y = _polygenic()
    model = GBLUPRegressor().fit(X, y)
    Z = X - X.mean(0)
    ridge = Ridge(alpha=model.delta_).fit(Z, y)
    np.testing.assert_allclose(model.predict(X), ridge.predict(Z), rtol=1e-8, atol=1e-8)
    np.testing.assert_allclose(model.coef_, ridge.coef_, rtol=1e-6, atol=1e-10)


def test_reml_matches_fastlmm():
    from fastlmm.inference.lmm import LMM
    from plantvarfilter.gblup import GBLUPRegressor

    X, y = _polygenic(seed=1)
    ours = GBLUPRegressor().fit(X, y)
    lmm = LMM()
    lmm.setG(X - X.mean(0))
    lmm.sety(y)
    lmm.setX(np.ones((len(y), 1)))
    h2 = lmm.findH2(REML=True)["h2"]
    assert ours.delta_ == pytest.approx((1 - h2) / h2, rel=0.01)


def test_heritability_recovered_in_simulation():
    from plantvarfilter.gblup import GBLUPRegressor

    estimates = [GBLUPRegressor().fit(*_polygenic(h2=0.5, seed=s)).h2_ for s in range(5)]
    assert 0.3 < np.mean(estimates) < 0.7


def test_predict_gblup_cli_outputs(dataset, tmp_path):
    import io
    from contextlib import redirect_stdout

    out = tmp_path / "gp"
    buf = io.StringIO()
    with redirect_stdout(buf):
        rc = run_cli("predict", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                     "--model", "GBLUP", "--out", out, "--models", "2",
                     "--no-plots", "--quiet")
    assert rc == 0
    text = buf.getvalue()
    result, _ = json.JSONDecoder().raw_decode(text[text.index("{"):])
    vc = result["variance_components"]
    assert vc["lambda_ridge"] > 0 and 0 <= vc["h2_genomic"] <= 1

    effects = pd.read_csv(out / "gp_predictions_marker_effects.csv")
    top = effects.loc[effects["MarkerEffect"].abs().idxmax(), "SNP"]
    assert top == dataset["causal_snp"]

    metrics = pd.read_csv(out / "gp_predictions_metrics.csv")
    assert np.isfinite(metrics["Pearson_r"]).all()