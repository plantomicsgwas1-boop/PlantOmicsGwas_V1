"""Joint site-level tests over all alleles of a multi-allelic locus."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import f as f_dist

from plantvarfilter.pangenome_module import pangwas_pipeline as pg


@pytest.fixture(scope="module")
def data():
    rng = np.random.default_rng(7)
    n = 200
    cols, site = {}, {}
    for s in range(40):  # 3-allele sites
        g = rng.choice(4, size=n, p=[.4, .2, .2, .2])
        for k in (1, 2, 3):
            m = f"chr{1 + s % 3}:{1000 + s}:A:a{k}"
            cols[m] = (g == k).astype(float)
            site[m] = f"chr{1 + s % 3}:{1000 + s}"
    for j in range(300):  # biallelic background
        m = f"chr{1 + j % 3}:{5000 + j}:A:T"
        cols[m] = rng.binomial(1, rng.uniform(.1, .6), n).astype(float)
        site[m] = m.rsplit(":", 2)[0]
    ids = [f"s{i}" for i in range(n)]
    pav = pd.DataFrame(cols, index=ids)
    # allelic series: alleles 1 and 2 of the first site have opposite effects
    y = 0.5 * pav.iloc[:, 0] - 0.5 * pav.iloc[:, 1] + rng.normal(size=n)
    return {"pav": pav, "y": pd.Series(y.to_numpy(), index=ids), "site": site,
            "causal": "chr1:1000"}


def _nested_f(y, X0, X1):
    r0 = y - X0 @ np.linalg.lstsq(X0, y, rcond=None)[0]
    r1 = y - X1 @ np.linalg.lstsq(X1, y, rcond=None)[0]
    k = np.linalg.matrix_rank(X1) - np.linalg.matrix_rank(X0)
    d = len(y) - np.linalg.matrix_rank(X1)
    return f_dist.sf(((r0 @ r0 - r1 @ r1) / k) / ((r1 @ r1) / d), k, d)


def test_ols_site_test_matches_nested_regression(data):
    res = pg.pangwas_glm_ols(data["pav"], data["y"], sites=data["site"])
    st = res.attrs["site_tests"].set_index("site")
    y = data["y"].to_numpy()
    one = np.ones((len(y), 1))
    for s in st.index[:25]:
        G = data["pav"][st.loc[s, "alleles"].split(";")].to_numpy()
        ref = _nested_f(y, one, np.column_stack([one, G]))
        assert np.log10(st.loc[s, "p_value"]) == pytest.approx(np.log10(ref), abs=1e-8)


def test_lmm_site_test_matches_whitened_gls(data):
    res = pg.pangwas_lmm_emmax(data["pav"], data["y"], sites=data["site"], loco=False)
    st = res.attrs["site_tests"].set_index("site")
    X, yy, C, sid = pg._align_inputs(data["pav"], data["y"], None)
    fixed = pg._prepare_fixed_effects(C, len(yy))
    K = pg._prepare_kinship(None, X, sid, 0.2, 2, 2)
    delta = res.attrs["lmm_null_model"]["delta"]
    Li = np.linalg.inv(np.linalg.cholesky(K + delta * np.eye(len(yy))))
    for s in st.index[:25]:
        G = data["pav"][st.loc[s, "alleles"].split(";")].to_numpy()
        X0 = Li @ fixed
        ref = _nested_f(Li @ yy, X0, np.column_stack([X0, Li @ G]))
        assert np.log10(st.loc[s, "p_value"]) == pytest.approx(np.log10(ref), abs=1e-8)


@pytest.mark.parametrize("model", ["ols", "lmm"])
def test_single_allele_site_equals_marker_test(data, model):
    if model == "ols":
        res = pg.pangwas_glm_ols(data["pav"], data["y"], sites=data["site"])
    else:
        res = pg.pangwas_lmm_emmax(data["pav"], data["y"], sites=data["site"], loco=False)
    st = res.attrs["site_tests"]
    single = st[st["n_alleles_tested"] == 1]
    marker_p = res.set_index("marker").loc[single["alleles"], "p_value"].to_numpy()
    np.testing.assert_allclose(single["p_value"].to_numpy(), marker_p, rtol=1e-8)


def test_allelic_series_detected_and_stronger_than_best_allele(data):
    res = pg.pangwas_lmm_emmax(data["pav"], data["y"], sites=True)  # LOCO + names
    st = res.attrs["site_tests"]
    top = st.iloc[0]
    assert top["site"] == data["causal"]
    assert top["df_num"] == 3
    assert top["p_value"] < top["min_allele_p"]
    assert set(st["method"]) == {"emmax_reml_loco_site_joint"}
    assert {"p_fdr_bh", "p_bonferroni"} <= set(st.columns)


def test_site_tests_calibrated_under_null(data):
    rng = np.random.default_rng(11)
    y = pd.Series(rng.normal(size=len(data["y"])), index=data["y"].index)
    st = pg.pangwas_glm_ols(data["pav"], y, sites=data["site"]).attrs["site_tests"]
    multi = st[st["n_alleles_tested"] > 1]
    assert 0.0 <= (multi["p_value"] < 0.05).mean() <= 0.15
    assert 0.3 < multi["p_value"].median() < 0.7


def test_no_sites_no_site_table(data):
    res = pg.pangwas_glm_ols(data["pav"], data["y"])
    assert "site_tests" not in res.attrs


def test_bad_marker_names_need_mapping(data):
    pav = data["pav"].iloc[:, :6].copy()
    pav.columns = [f"g{i}" for i in range(6)]
    with pytest.raises(ValueError, match="site"):
        pg.pangwas_glm_ols(pav, data["y"], sites=True)