#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Benchmark step 09: power and false positives on simulated traits.

Phenotypes are simulated on the real Arabidopsis genotypes (one trait folder
of a prepared benchmark directory, e.g. bench100k/FT10), so linkage
disequilibrium and population structure are real and the causal loci are known.

Scenarios (total heritability 0.7, close to flowering time):
  S1  10 QTL explaining 30 % + polygenic background 40 %
  S2  50 QTL explaining 30 % + polygenic background 40 %
  S3  no QTL, polygenic background 70 %  (every significant locus is false)
QTL are drawn at random with at least --min-gap-kb between them; effects are
normal. The polygenic background gives every SNP a small normal effect.

Each replicate is a small benchmark directory (sim/<scenario>_rNN) with a
"SIM" trait, and the same tool scripts as for the real traits are run on it.
Finished tools are skipped, so an interrupted run can simply be restarted.

Evaluation (Bonferroni 0.05/markers): a QTL is detected when a significant
marker lies within +/- --window-kb; significant markers farther than that
from every QTL are grouped into false-positive loci (gap > --window-kb).

Usage:
  python benchmark/09_simulate.py --bench ~/data/arabidopsis/bench100k --trait FT10 \
      --pog ~/miniforge3/envs/plantomicsgwas/bin/plantomicsgwas --reps 20
  python benchmark/09_simulate.py --bench ... --evaluate-only
"""
import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

SCENARIOS = {
    "S1": {"n_qtl": 10, "h2_qtl": 0.3, "h2_bg": 0.4},
    "S2": {"n_qtl": 50, "h2_qtl": 0.3, "h2_bg": 0.4},
    "S3": {"n_qtl": 0, "h2_qtl": 0.0, "h2_bg": 0.7},
}
HERE = Path(__file__).resolve().parent


def read_bed(prefix):
    """Genotypes as int8 SNP x sample matrix of A1 counts (0/1/2, -1 missing)."""
    fam = pd.read_csv(f"{prefix}.fam", sep=r"\s+", header=None, dtype=str)
    bim = pd.read_csv(f"{prefix}.bim", sep=r"\s+", header=None,
                      names=["chr", "id", "cm", "pos", "a1", "a2"], dtype={"chr": int, "pos": int})
    n, m = len(fam), len(bim)
    nb = (n + 3) // 4
    raw = np.fromfile(f"{prefix}.bed", dtype=np.uint8)
    assert raw[:3].tolist() == [0x6C, 0x1B, 0x01], "not a SNP-major PLINK .bed"
    raw = raw[3:].reshape(m, nb)
    lut = np.array([2, -1, 1, 0], dtype=np.int8)
    g = np.empty((m, nb * 4), dtype=np.int8)
    for k in range(4):
        g[:, k::4] = lut[(raw >> (2 * k)) & 3]
    return g[:, :n], fam, bim


def standardized_block(g):
    x = g.astype(np.float32)
    x[x < 0] = np.nan
    mu = np.nanmean(x, axis=1, keepdims=True)
    sd = np.nanstd(x, axis=1, keepdims=True)
    sd[sd == 0] = 1
    z = (x - mu) / sd
    return np.nan_to_num(z)


def pick_qtl(bim, n_qtl, min_gap, rng):
    chosen = []
    order = rng.permutation(len(bim))
    for i in order:
        c, p = bim.chr.iat[i], bim.pos.iat[i]
        if all(not (bim.chr.iat[j] == c and abs(bim.pos.iat[j] - p) < min_gap) for j in chosen):
            chosen.append(i)
        if len(chosen) == n_qtl:
            break
    return np.array(sorted(chosen), dtype=int)


def scale_to(v, var):
    v = v - v.mean()
    s = v.std()
    return v * np.sqrt(var) / s if s > 0 and var > 0 else np.zeros_like(v)


def simulate(g, bim, spec, rng, min_gap):
    n = g.shape[1]
    bg = np.zeros(n)
    if spec["h2_bg"] > 0:
        for a in range(0, g.shape[0], 20000):
            z = standardized_block(g[a:a + 20000])
            bg += rng.normal(size=z.shape[0]).astype(np.float32) @ z
    qtl = pick_qtl(bim, spec["n_qtl"], min_gap, rng) if spec["n_qtl"] else np.array([], int)
    gq = np.zeros(n)
    effects = rng.normal(size=len(qtl))
    if len(qtl):
        gq = effects @ standardized_block(g[qtl])
    e = rng.normal(size=n)
    y = scale_to(gq, spec["h2_qtl"]) + scale_to(bg, spec["h2_bg"]) + scale_to(e, 1 - spec["h2_qtl"] - spec["h2_bg"])
    return 50 + 10 * y, qtl, effects


def run(cmd, env_extra, log):
    env = dict(os.environ, **env_extra)
    with open(log, "a") as fh:
        fh.write("\n$ " + " ".join(map(str, cmd)) + "\n")
        fh.flush()
        rc = subprocess.call(list(map(str, cmd)), stdout=fh, stderr=subprocess.STDOUT, env=env)
    return rc


def run_tools(sim_dir, tools, pog, threads, log):
    res = sim_dir / "results"
    jobs = {
        "plink2": (["bash", HERE / "03_plink2.sh", sim_dir, threads], {}, res / "plink2/SIM/gwas.summary.json"),
        "rmvp": (["bash", HERE / "06_rmvp.sh", sim_dir, threads], {}, res / "rmvp/SIM/gwas_farmcpu.summary.json"),
        "gapit": (["bash", HERE / "07_gapit.sh", sim_dir, threads], {"GAPIT_MODELS": "farmcpu"},
                  res / "gapit/SIM/gwas_farmcpu.summary.json"),
        "ours": (["bash", HERE / "08_plantomicsgwas.sh", sim_dir, pog], {}, res / "plantomicsgwas/SIM/gwas_linear.summary.json"),
    }
    for t in tools:
        cmd, env, done = jobs[t]
        if done.exists():
            continue
        env = dict(env, TRAITS="SIM")
        rc = run(cmd, env, log)
        if rc != 0:
            print(f"    {t}: failed (exit {rc}), see {log}", flush=True)
    for f in res.glob("rmvp/SIM/mvp.geno.*"):  # large rMVP copies of the genotypes
        if f.suffix in (".bin", ".desc"):
            f.unlink()


def prepare_rep(bench, trait, scen, rep, g, fam, bim, args):
    sim_dir = bench / "sim" / f"{scen}_r{rep:02d}"
    d = sim_dir / "SIM"
    if (d / "pheno.txt").exists():
        return sim_dir
    d.mkdir(parents=True, exist_ok=True)
    src = bench / trait
    for name in ("geno.bed", "geno.bim", "geno.fam", "pcs.eigenvec"):
        link = d / name
        if not link.exists():
            os.symlink((src / name).resolve(), link)
    seed = args.seed + 1000 * list(SCENARIOS).index(scen) + rep
    rng = np.random.default_rng(seed)
    y, qtl, eff = simulate(g, bim, SCENARIOS[scen], rng, args.min_gap_kb * 1000)
    pd.DataFrame({"FID": fam[0], "IID": fam[1], "SIM": np.round(y, 4)}).to_csv(d / "pheno.txt", sep="\t", index=False)
    q = bim.iloc[qtl][["chr", "pos", "id"]].assign(effect=eff)
    q.to_csv(sim_dir / "qtl.tsv", sep="\t", index=False)
    with open(sim_dir / "control_genes.tsv", "w") as fh:
        for k, r in enumerate(q.itertuples(), 1):
            fh.write(f"QTL{k}\t{r.id}\tChr{r.chr}\t{r.pos}\t{r.pos}\t+\n")
    (sim_dir / "simulation.json").write_text(json.dumps({"scenario": scen, "replicate": rep, "seed": seed,
                                                          **SCENARIOS[scen], "source": str(src)}, indent=2))
    return sim_dir


def evaluate(bench, window_kb):
    rows = []
    w = window_kb * 1000
    for sim_dir in sorted((bench / "sim").glob("S*_r*")):
        meta = json.loads((sim_dir / "simulation.json").read_text())
        qtl = pd.read_csv(sim_dir / "qtl.tsv", sep="\t")
        for summ in sorted((sim_dir / "results").glob("*/SIM/*.summary.json")):
            s = json.loads(summ.read_text())
            std = pd.read_csv(str(summ).replace(".summary.json", ".std.tsv"), sep="\t")
            sig = std[std.P < s["bonferroni_0.05"]]
            hit = 0
            near = np.zeros(len(sig), dtype=bool)
            for q in qtl.itertuples():
                m = (sig.CHR.values == q.chr) & (np.abs(sig.POS.values - q.pos) <= w)
                hit += bool(m.any())
                near |= m
            far = sig[~near].sort_values(["CHR", "POS"])
            fp_loci = 0
            last = None
            for c, p in zip(far.CHR, far.POS):
                if last is None or c != last[0] or p - last[1] > w:
                    fp_loci += 1
                last = (c, p)
            rows.append({"scenario": meta["scenario"], "replicate": meta["replicate"],
                         "tool": s["tool"], "model": s["model"], "lambda_gc": s["lambda_gc"],
                         "n_qtl": len(qtl), "qtl_detected": hit,
                         "power": hit / len(qtl) if len(qtl) else np.nan,
                         "significant_markers": len(sig), "false_positive_loci": fp_loci})
    per_rep = pd.DataFrame(rows)
    if per_rep.empty:
        print("no results yet")
        return
    per_rep.to_csv(bench / "sim_results.tsv", sep="\t", index=False)
    summary = (per_rep.assign(any_fp=per_rep.false_positive_loci > 0)
               .groupby(["scenario", "tool", "model"])
               .agg(replicates=("replicate", "nunique"), power=("power", "mean"),
                    false_positive_loci=("false_positive_loci", "mean"),
                    reps_with_false_positive=("any_fp", "mean"), lambda_gc=("lambda_gc", "mean"))
               .round(3).reset_index())
    summary.to_csv(bench / "sim_summary.tsv", sep="\t", index=False)
    with pd.option_context("display.width", 200, "display.max_rows", 200):
        print(summary.to_string(index=False))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bench", required=True, help="prepared benchmark directory (e.g. bench100k)")
    ap.add_argument("--trait", default="FT10", help="trait folder whose genotypes and PCs are used")
    ap.add_argument("--pog", default="plantomicsgwas", help="plantomicsgwas executable")
    ap.add_argument("--reps", type=int, default=20)
    ap.add_argument("--scenarios", default="S1,S2,S3")
    ap.add_argument("--tools", default="plink2,rmvp,gapit,ours")
    ap.add_argument("--threads", type=int, default=8)
    ap.add_argument("--seed", type=int, default=20261229)
    ap.add_argument("--min-gap-kb", type=float, default=500)
    ap.add_argument("--window-kb", type=float, default=100)
    ap.add_argument("--evaluate-only", action="store_true")
    a = ap.parse_args()
    bench = Path(a.bench).expanduser().resolve()

    if not a.evaluate_only:
        g, fam, bim = read_bed(bench / a.trait / "geno")
        print(f"genotypes: {g.shape[1]} samples x {g.shape[0]} SNPs", flush=True)
        tools = a.tools.split(",")
        log = bench / "sim_run.log"
        for scen in a.scenarios.split(","):
            for rep in range(1, a.reps + 1):
                sim_dir = prepare_rep(bench, a.trait, scen, rep, g, fam, bim, a)
                print(f"{scen} replicate {rep}/{a.reps}", flush=True)
                run_tools(sim_dir, tools, a.pog, a.threads, log)
    evaluate(bench, a.window_kb)


if __name__ == "__main__":
    sys.exit(main())