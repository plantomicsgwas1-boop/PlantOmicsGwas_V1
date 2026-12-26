"""panGWAS logistic regression: Firth fallback for separated markers."""

import numpy as np
import pandas as pd
import pytest
from scipy.optimize import minimize
from scipy.stats import chi2

from plantvarfilter.pangenome_module import pangwas_pipeline as pg


@pytest.fixture(scope="module")
def separated():
    rng = np.random.default_rng(3)
    n = 120
    c = rng.normal(size=n)
    g = rng.binomial(1, 0.3, n).astype(float)
    y = (rng.random(n) < 1 / (1 + np.exp(-(0.5 * c - 0.3)))).astype(float)
    y[g == 1] = 1.0  # every carrier is a case: complete separation
    ids = [f"s{i}" for i in range(n)]
    pav = pd.DataFrame({"sep": g, "rand": rng.binomial(1, 0.4, n).astype(float)}, index=ids)
    return {
        "D": np.column_stack([np.ones(n), c, g]),
        "y": y,
        "pav": pav,
        "pheno": pd.Series(y, index=ids),
        "cov": pd.DataFrame({"c": c}, index=ids),
    }


def _nelder_mead(f, k):
    opts = dict(xatol=1e-10, fatol=1e-12, maxiter=20000)
    return minimize(f, np.zeros(k), method="Nelder-Mead", options=opts)


def test_firth_matches_direct_maximisation(separated):
    D, y = separated["D"], separated["y"]
    neg = lambda b: -pg._firth_penalized_loglik(D, y, b)
    full = _nelder_mead(neg, 3)
    null = _nelder_mead(lambda b: neg(np.r_[b, 0.0]), 2)

    beta, pll, _, ok = pg._fit_firth(D, y)
    _, pll0, _, ok0 = pg._fit_firth(D, y, fixed_zero=2)

    assert ok and ok0
    np.testing.assert_allclose(beta, full.x, atol=1e-5)
    p_ours = chi2.sf(2 * (pll - pll0), 1)
    p_ref = chi2.sf(2 * (null.fun - full.fun), 1)
    np.testing.assert_allclose(np.log10(p_ours), np.log10(p_ref), rtol=1e-6)


def test_ordinary_fit_fails_under_separation(separated):
    _, _, converged = pg._fit_logistic_irls(separated["D"], separated["y"])
    assert not converged


def test_fallback_keeps_separated_marker(separated):
    kw = dict(covariates=separated["cov"])
    never = pg.pangwas_glm_logistic(separated["pav"], separated["pheno"], firth="never", **kw)
    fb = pg.pangwas_glm_logistic(separated["pav"], separated["pheno"], **kw).set_index("marker")

    assert "sep" not in set(never["marker"])  # old behaviour: silently dropped
    assert bool(fb.loc["sep", "firth"]) is True
    assert fb.loc["sep", "p_value"] < 1e-6
    assert np.isfinite(fb.loc["sep", "beta"]) and fb.loc["sep", "beta"] < 20
    # well-behaved marker keeps the ordinary fit and its exact result
    assert bool(fb.loc["rand", "firth"]) is False
    r_never = never.set_index("marker").loc["rand", "p_value"]
    assert fb.loc["rand", "p_value"] == pytest.approx(r_never, rel=1e-12)


def test_firth_null_calibration():
    rng = np.random.default_rng(5)
    n, m = 150, 600
    pav = pd.DataFrame(rng.binomial(1, rng.uniform(0.03, 0.5, m), (n, m)).astype(float),
                       index=[f"s{i}" for i in range(n)])
    y = pd.Series((rng.random(n) < 0.3).astype(float), index=pav.index)
    res = pg.pangwas_glm_logistic(pav, y)
    assert res["firth"].any()
    assert 0.02 < (res["p_value"] < 0.05).mean() < 0.08


def test_invalid_firth_mode(separated):
    with pytest.raises(ValueError, match="firth"):
        pg.pangwas_glm_logistic(separated["pav"], separated["pheno"], firth="sometimes")