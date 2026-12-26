"""panGWAS mixed model: vectorised GLS tests, missing-data modes and LOCO."""

import numpy as np
import pandas as pd
import pytest

from plantvarfilter.pangenome_module import pangwas_pipeline as pg


@pytest.fixture(scope="module")
def pav_data():
    rng = np.random.default_rng(1)
    n, m = 150, 400
    P = rng.binomial(1, rng.uniform(0.15, 0.85, m), (n, m)).astype(float)
    ids = [f"s{i}" for i in range(n)]
    cols = [f"chr{1 + j % 4}:{1000 + j}" for j in range(m)]
    y = P[:, 7] * 1.2 + rng.normal(size=n)
    P_missing = P.copy()
    mask = rng.random((n, m)) < 0.03
    mask[:, :200] = False  # first half of the markers complete
    P_missing[mask] = np.nan
    return {
        "pav": pd.DataFrame(P, index=ids, columns=cols),
        "pav_missing": pd.DataFrame(P_missing, index=ids, columns=cols),
        "y": pd.Series(y, index=ids),
        "cov": pd.DataFrame({"c1": rng.normal(size=n)}, index=ids),
        "causal": cols[7],
    }


def _reference(pav, y, cov):
    """Per-marker GLS on the full or sub-kinship, as in release 1.0.3."""
    X, yy, C, sample_ids = pg._align_inputs(pav, y, cov)
    fixed = pg._prepare_fixed_effects(C, len(yy))
    K = pg._prepare_kinship(None, X, sample_ids, 0.2, 2, 2)
    delta = pg._estimate_reml_delta(K, yy, fixed)["delta"]
    out = {}
    for m in X.columns:
        g = X[m].to_numpy(dtype=float)
        v = np.isfinite(g)
        res = pg._gls_marker_test(yy[v], fixed[v], g[v], K[np.ix_(v, v)], delta)
        if res is not None:
            out[m] = res["p_value"]
    return out


def test_vectorised_tests_match_per_marker_gls(pav_data):
    ref = _reference(pav_data["pav"], pav_data["y"], pav_data["cov"])
    res = pg.pangwas_lmm_emmax(pav_data["pav"], pav_data["y"], covariates=pav_data["cov"],
                               loco=False).set_index("marker")
    assert len(res) == len(ref)
    p_new = res.loc[list(ref), "p_value"].to_numpy()
    np.testing.assert_allclose(np.log10(p_new), np.log10(list(ref.values())), atol=1e-8)


def test_exact_missing_mode_matches_per_marker_gls(pav_data):
    ref = _reference(pav_data["pav_missing"], pav_data["y"], pav_data["cov"])
    res = pg.pangwas_lmm_emmax(pav_data["pav_missing"], pav_data["y"],
                               covariates=pav_data["cov"], loco=False,
                               missing="exact").set_index("marker")
    p_new = res.loc[list(ref), "p_value"].to_numpy()
    np.testing.assert_allclose(np.log10(p_new), np.log10(list(ref.values())), atol=1e-8)


def test_mean_impute_close_to_exact(pav_data):
    kw = dict(covariates=pav_data["cov"], loco=False)
    exact = pg.pangwas_lmm_emmax(pav_data["pav_missing"], pav_data["y"], missing="exact", **kw)
    imp = pg.pangwas_lmm_emmax(pav_data["pav_missing"], pav_data["y"], **kw)
    both = exact.merge(imp, on="marker", suffixes=("_e", "_i"))
    r = np.corrcoef(-np.log10(both.p_value_e), -np.log10(both.p_value_i))[0, 1]
    assert r > 0.99
    assert imp.iloc[0]["marker"] == pav_data["causal"]


def test_loco_on_by_default_with_chrom_pos_ids(pav_data):
    res = pg.pangwas_lmm_emmax(pav_data["pav"], pav_data["y"], covariates=pav_data["cov"])
    info = res.attrs["lmm_null_model"]
    assert info["loco"] is True
    assert sorted(info["per_chromosome"]) == ["chr1", "chr2", "chr3", "chr4"]
    assert set(res["method"]) == {"emmax_reml_loco"}
    assert res.iloc[0]["marker"] == pav_data["causal"]


def test_loco_off_with_external_kinship(pav_data):
    n = len(pav_data["y"])
    res = pg.pangwas_lmm_emmax(pav_data["pav"], pav_data["y"], kinship=np.eye(n))
    assert res.attrs["lmm_null_model"]["loco"] is False


def test_loco_requires_chromosomes(pav_data):
    pav = pav_data["pav"].copy()
    pav.columns = [f"gene{j}" for j in range(pav.shape[1])]
    with pytest.raises(ValueError, match="LOCO requires"):
        pg.pangwas_lmm_emmax(pav, pav_data["y"], loco=True)
    # explicit mapping enables it
    mapping = {c: f"chr{1 + j % 2}" for j, c in enumerate(pav.columns)}
    res = pg.pangwas_lmm_emmax(pav, pav_data["y"], marker_chromosomes=mapping)
    assert res.attrs["lmm_null_model"]["loco"] is True