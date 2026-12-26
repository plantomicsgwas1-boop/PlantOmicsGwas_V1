"""Joint SNP + SV + gene-PAV association under population structure."""

import numpy as np
import pandas as pd
import pytest

from plantvarfilter.pangenome_module import pangwas_pipeline as pg


def simulate(seed=0, n=300):
    rng = np.random.default_rng(seed)
    pop = np.repeat([0, 1], n // 2)
    ids = [f"s{i}" for i in range(n)]

    def freqs(m, spread):
        base, d = rng.uniform(.1, .9, m), rng.normal(0, spread, m)
        return np.clip(np.c_[base - d, base + d], .03, .97)

    f = freqs(900, .15)
    snp = np.column_stack([rng.binomial(2, f[j, pop]) for j in range(900)]).astype(float)
    f = freqs(150, .15)
    sv = np.column_stack([rng.binomial(1, f[j, pop]) for j in range(150)]).astype(float)
    f = freqs(200, .15)
    pav = np.column_stack([rng.binomial(1, f[j, pop]) for j in range(200)]).astype(float)

    S = pd.DataFrame(snp, ids, [f"chr{1 + j % 3}:{100 * j + 1}:A:G" for j in range(900)])
    V = pd.DataFrame(sv, ids, [f"chr{1 + j % 3}:{100 * j + 50}:A:{300 + j}bp" for j in range(150)])
    P = pd.DataFrame(pav, ids, [f"OG{j:07d}" for j in range(200)])
    # polygenic background on differentiated SNPs creates the structure
    bg = S.to_numpy()[:, :300] @ rng.normal(0, .15, 300)
    bg = (bg - bg.mean()) / bg.std()
    y = 0.8 * V.iloc[:, 10].to_numpy() + 0.8 * P.iloc[:, 20].to_numpy() + bg + rng.normal(size=n)

    Z = (snp - snp.mean(0)) / snp.std(0)
    U, s, _ = np.linalg.svd(Z, full_matrices=False)
    pcs = pd.DataFrame(U[:, :3] * s[:3], index=ids, columns=["PC1", "PC2", "PC3"])
    return {"layers": {"SNP": S, "SV": V, "PAV": P}, "y": pd.Series(y, ids), "pcs": pcs,
            "pop": pop, "ids": ids, "bg": bg, "causal_sv": V.columns[10], "causal_pav": P.columns[20]}


@pytest.fixture(scope="module")
def sim():
    return simulate()


def _rank(res, marker):
    return int(res.index[res["marker"] == marker][0]) + 1


def test_lmm_controls_structure_that_inflates_ols(sim):
    ols = pg.pangwas_joint(sim["layers"], sim["y"], method="ols")
    lmm = pg.pangwas_joint(sim["layers"], sim["y"], method="lmm")
    lam_ols = ols.attrs["joint_summary"].set_index("marker_type")["lambda_gc"]
    lam_lmm = lmm.attrs["joint_summary"].set_index("marker_type")["lambda_gc"]
    assert lam_ols.mean() > 2
    assert (lam_lmm < 1.3).all()


def test_causal_sv_and_pav_found(sim):
    res = pg.pangwas_joint(sim["layers"], sim["y"], covariates=sim["pcs"], method="lmm")
    assert _rank(res, sim["causal_sv"]) <= 3
    assert _rank(res, sim["causal_pav"]) <= 5
    sig = res[res["significant_fdr_within_type"]]
    assert sim["causal_sv"] in set(sig["marker"])
    assert sim["causal_pav"] in set(sig["marker"])


def test_loco_for_placed_markers_genome_kinship_for_orthogroups(sim):
    res = pg.pangwas_joint(sim["layers"], sim["y"], method="lmm")
    assert res.attrs["joint_model"]["loco"] is True
    by_type = res.groupby("marker_type")["method"].unique()
    assert list(by_type["PAV"]) == ["emmax_reml"]
    assert list(by_type["SNP"]) == ["emmax_reml_loco"]
    assert list(by_type["SV"]) == ["emmax_reml_loco"]
    assert res.loc[res["marker_type"] == "PAV", "chrom"].isna().all()


def test_matches_single_layer_lmm_with_snp_kinship(sim):
    layers, y = sim["layers"], sim["y"]
    res = pg.pangwas_joint(layers, y, method="lmm", loco=False).set_index("marker")
    K = pg.compute_kinship_from_pav(layers["SNP"])
    ref = pg.pangwas_lmm_emmax(layers["PAV"], y, kinship=K, loco=False).set_index("marker")
    np.testing.assert_allclose(res.loc[ref.index, "p_value"], ref["p_value"], rtol=1e-10)


def test_calibrated_under_null_with_structure(sim):
    rng = np.random.default_rng(100)
    y0 = pd.Series(sim["bg"] + rng.normal(size=len(sim["pop"])), index=sim["ids"])
    res = pg.pangwas_joint(sim["layers"], y0, covariates=sim["pcs"], method="lmm")
    # only SNPs carry the polygenic background; SV and gene-PAV markers are null
    null = res[res["marker_type"].isin(["SV", "PAV"])]
    assert 0.02 < (null["p_value"] < 0.05).mean() < 0.09
    assert not null["significant_fdr_within_type"].any()


def test_adjustments_and_summary(sim):
    res = pg.pangwas_joint(sim["layers"], sim["y"], method="ols", covariates=sim["pcs"])
    for col in ("p_bonferroni", "p_fdr_bh", "p_bonferroni_within_type", "p_fdr_bh_within_type"):
        assert col in res.columns
    pav = res[res["marker_type"] == "PAV"]
    np.testing.assert_allclose(pav["p_bonferroni_within_type"],
                               np.minimum(pav["p_value"] * len(pav), 1.0))
    summ = res.attrs["joint_summary"].set_index("marker_type")
    assert summ.loc["SNP", "n_markers_input"] == 900


def test_samples_aligned_and_names_unique(sim):
    layers = dict(sim["layers"])
    layers["PAV"] = layers["PAV"].iloc[5:]  # 5 samples without gene PAV
    res = pg.pangwas_joint(layers, sim["y"], method="ols")
    assert res.attrs["joint_model"]["n_samples"] == 295
    dup = {"SNP": sim["layers"]["SNP"], "SV": sim["layers"]["SNP"].iloc[:, :3]}
    with pytest.raises(ValueError, match="unique"):
        pg.pangwas_joint(dup, sim["y"], method="ols")


def test_split_variant_layers():
    m = pd.DataFrame(np.zeros((3, 4)), columns=["a", "b", "c", "d"])
    ann = pd.DataFrame({"marker": list("abcd"),
                        "variant_class": ["SNP", "MNP", "INDEL", "SV"]})
    layers = pg.split_variant_layers(m, ann)
    assert {k: list(v.columns) for k, v in layers.items()} == {
        "SNP": ["a", "b"], "INDEL": ["c"], "SV": ["d"]}


def test_dosage_markers_accepted_negative_rejected(sim):
    snp = sim["layers"]["SNP"].iloc[:, :50]
    assert snp.max().max() == 2
    res = pg.pangwas_glm_ols(snp, sim["y"])
    assert len(res) > 0
    bad = snp.copy()
    bad.iloc[0, 0] = -1
    with pytest.raises(ValueError, match="negative"):
        pg.pangwas_glm_ols(bad, sim["y"])