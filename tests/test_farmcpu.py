"""FarmCPU multi-locus GWAS: core algorithm, calibration, power and CLI."""

import json

import numpy as np
import pandas as pd
import pytest

from conftest import run_cli
from plantvarfilter.farmcpu import _fem_scan, _qtn_tests, farmcpu


def simulate(seed=1, n=400, m=6000, n_qtn=10, h2=0.6, with_qtn=True):
    """Three subpopulations, LD blocks of 10 SNPs, polygenic QTNs."""
    rng = np.random.default_rng(seed)
    pop = rng.integers(0, 3, n)
    chrom = np.repeat(np.arange(1, 6), m // 5)
    pos = np.tile(np.arange(m // 5) * 20000 + 1, 5)
    base = np.clip(rng.uniform(.1, .9, (m // 10, 3)) + rng.normal(0, .12, (m // 10, 3)), .03, .97)
    G = np.empty((n, m), dtype=np.float32)
    for b in range(m // 10):
        h = rng.binomial(1, base[b, pop]).astype(float)
        for k in range(10):
            flip = rng.random(n) < 0.08
            G[:, b * 10 + k] = 2 * np.where(flip, 1 - h, h)
    qtn = rng.choice(np.arange(5, m, 10), n_qtn, replace=False)
    g = G[:, qtn] @ rng.normal(0, 1, n_qtn)
    g = (g - g.mean()) / g.std()
    y = np.array([0, 0.8, -0.6])[pop] + rng.normal(0, np.sqrt(1 - h2), n)
    if with_qtn:
        y = y + np.sqrt(h2) * g
    Z = (G - G.mean(0)) / np.where(G.std(0) > 0, G.std(0), 1)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    return G, y, chrom, pos, qtn, U[:, :3] * S[:3]


def _detected(p, qtn, chrom, pos, alpha):
    hits, fp = set(), 0
    for i in np.where(p < alpha)[0]:
        near = [q for q in qtn if chrom[q] == chrom[i] and abs(pos[q] - pos[i]) <= 100_000]
        if near:
            hits.update(near)
        else:
            fp += 1
    return len(hits), fp


def test_fem_scan_matches_ols():
    rng = np.random.default_rng(0)
    n, m = 150, 40
    G = rng.binomial(2, .3, (n, m)).astype(float)
    C = np.column_stack([np.ones(n), rng.normal(size=(n, 2))])
    y = rng.normal(size=n) + 0.5 * G[:, 3]
    p, b, se = _fem_scan(y, C, lambda s, e: G[:, s:e], m, block_size=7)
    for j in (0, 3, 17):
        X = np.column_stack([C, G[:, j]])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        r = y - X @ coef
        s2 = r @ r / (n - X.shape[1])
        se_ref = np.sqrt(s2 * np.linalg.inv(X.T @ X)[-1, -1])
        assert b[j] == pytest.approx(coef[-1], rel=1e-10)
        assert se[j] == pytest.approx(se_ref, rel=1e-10)


def test_block_size_does_not_change_results():
    G, y, chrom, pos, _, pcs = simulate(seed=2, n=200, m=1500)
    a = farmcpu(y, lambda s, e: G[:, s:e], G.shape[1], chrom, pos, covariates=pcs, block_size=97)
    b = farmcpu(y, lambda s, e: G[:, s:e], G.shape[1], chrom, pos, covariates=pcs, block_size=5000)
    np.testing.assert_allclose(a.pvalues, b.pvalues, rtol=1e-10)
    assert a.pseudo_qtns == b.pseudo_qtns


def test_pseudo_qtn_pvalues_come_from_joint_model():
    G, y, chrom, pos, _, pcs = simulate(seed=3, n=300, m=3000)
    res = farmcpu(y, lambda s, e: G[:, s:e], G.shape[1], chrom, pos, covariates=pcs)
    assert res.pseudo_qtns
    base = np.column_stack([np.ones(len(y)), pcs])
    p_q, _, _ = _qtn_tests(y, base, G[:, res.pseudo_qtns].astype(float))
    np.testing.assert_allclose(res.pvalues[res.pseudo_qtns], p_q, rtol=1e-10)


def test_more_power_than_pc_regression_and_few_false_positives():
    G, y, chrom, pos, qtn, pcs = simulate(seed=1)
    m = G.shape[1]
    alpha = 0.05 / m
    p_pc = _fem_scan(y, np.column_stack([np.ones(len(y)), pcs]), lambda s, e: G[:, s:e], m, 5000)[0]
    res = farmcpu(y, lambda s, e: G[:, s:e], m, chrom, pos, covariates=pcs)
    tp_pc, _ = _detected(p_pc, qtn, chrom, pos, alpha)
    tp_farm, fp_farm = _detected(res.pvalues, qtn, chrom, pos, alpha)
    assert res.converged
    assert tp_farm > tp_pc
    assert fp_farm <= 2


def test_calibrated_under_structure_without_qtns():
    G, y, chrom, pos, _, pcs = simulate(seed=11, with_qtn=False)
    m = G.shape[1]
    res = farmcpu(y, lambda s, e: G[:, s:e], m, chrom, pos, covariates=pcs)
    assert (res.pvalues < 0.05 / m).sum() == 0
    assert 0.03 < (res.pvalues < 0.05).mean() < 0.07


def test_no_signal_returns_glm():
    rng = np.random.default_rng(5)
    G = rng.binomial(2, .4, (100, 300)).astype(float)
    res = farmcpu(rng.normal(size=100), lambda s, e: G[:, s:e], 300,
                  np.repeat([1, 2, 3], 100), np.tile(np.arange(100) * 1000, 3))
    assert res.pseudo_qtns == [] and res.iterations == 0


def test_cli_farmcpu_finds_causal_snp(dataset, tmp_path, capsys):
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "FarmCPU", "--out", out)
    assert rc == 0
    text = capsys.readouterr().out
    payload = json.JSONDecoder().raw_decode(text[text.index("{"):])[0]
    assert payload["farmcpu"]["converged"] is True
    assert payload["pca"]["n_pcs"] == 3
    res = pd.read_csv(out / "gwas_results.csv")
    assert len(res) == 600
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]
    assert bool(res.iloc[0]["PseudoQTN"]) is True
    assert (out / "manhatten_plot.png").is_file() and (out / "qq_plot.png").is_file()


def test_batch_gwas_farmcpu(dataset, tmp_path):
    out = tmp_path / "out"
    rc = run_cli("batch-gwas", "--bed", dataset["prefix"], "--pheno", dataset["multi"],
                 "--algo", "FarmCPU", "--out", out, "--quiet")
    assert rc == 0
    summary = pd.read_csv(out / "batch_gwas_summary.csv").set_index("Trait")
    assert summary.loc["t1", "Top_hit"] == dataset["causal_snp"]
    assert summary.loc["t1", "ScoreType"] == "PValue"
    assert 0.5 < summary.loc["t2", "LambdaGC"] < 1.5