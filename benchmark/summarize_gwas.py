#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Summarise one GWAS result in the same way for every tool.

Input: a table with chromosome, position and p-value columns (names given
with --chr/--pos/--p; default CHR, POS, P). Writes:
  <out>.std.tsv     CHR POS P, sorted by position (the common format)
  <out>.summary.json
      markers tested, lambda_GC, Bonferroni threshold (0.05 / markers),
      number of markers below it, the ten strongest markers, and for each
      control gene the strongest marker within the gene +/- --flank-kb
      with its p-value and genome-wide rank.
"""
import argparse
import json

import numpy as np
import pandas as pd
from scipy import stats


def read_controls(path):
    genes = []
    with open(path) as fh:
        for line in fh:
            name, gid, chrom, start, end, strand = line.rstrip("\n").split("\t")
            genes.append({"name": name, "id": gid, "chr": int(chrom.lower().replace("chr", "")),
                          "start": int(start), "end": int(end)})
    return genes


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--out", required=True, help="output prefix")
    ap.add_argument("--chr", default="CHR")
    ap.add_argument("--pos", default="POS")
    ap.add_argument("--p", default="P")
    ap.add_argument("--sep", default=None, help="column separator (default: any whitespace)")
    ap.add_argument("--controls", required=True, help="control_genes.tsv from step 02")
    ap.add_argument("--flank-kb", type=float, default=10.0)
    ap.add_argument("--tool", required=True)
    ap.add_argument("--model", required=True)
    ap.add_argument("--trait", required=True)
    a = ap.parse_args()

    df = pd.read_csv(a.input, sep=a.sep if a.sep else r"\s+", engine="python" if a.sep is None else "c")
    df = df[[a.chr, a.pos, a.p]].rename(columns={a.chr: "CHR", a.pos: "POS", a.p: "P"})
    n_all = len(df)
    df = df.dropna(subset=["CHR", "POS"])  # e.g. TASSEL's marker-free "None" row
    df["CHR"] = df["CHR"].astype(str).str.replace(r"^[Cc]hr", "", regex=True).astype(float).astype(int)
    df["POS"] = df["POS"].astype(float).astype(int)
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df = df.dropna(subset=["P"])
    df = df[(df.P >= 0) & (df.P <= 1)].sort_values(["CHR", "POS"]).reset_index(drop=True)
    df.to_csv(f"{a.out}.std.tsv", sep="\t", index=False)

    p = df.P.clip(lower=1e-300).to_numpy()
    n = len(p)
    lam = float(np.median(stats.chi2.isf(p, 1)) / stats.chi2.ppf(0.5, 1))
    bonf = 0.05 / n
    rank = df.P.rank(method="min").astype(int)
    top = df.assign(rank=rank).nsmallest(10, "P")

    controls = []
    for g in read_controls(a.controls):
        w = a.flank_kb * 1000
        sub = df[(df.CHR == g["chr"]) & (df.POS >= g["start"] - w) & (df.POS <= g["end"] + w)]
        entry = {"gene": g["name"], "id": g["id"], "window": f"Chr{g['chr']}:{int(g['start'] - w)}-{int(g['end'] + w)}",
                 "markers_in_window": int(len(sub))}
        if len(sub):
            i = sub.P.idxmin()
            entry.update({"best_pos": int(df.POS[i]), "best_p": float(df.P[i]),
                          "best_log10p": float(-np.log10(max(df.P[i], 1e-300))),
                          "genome_rank": int(rank[i]), "below_bonferroni": bool(df.P[i] < bonf)})
        controls.append(entry)

    summary = {
        "tool": a.tool, "model": a.model, "trait": a.trait,
        "rows_in_file": int(n_all), "markers_tested": int(n),
        "lambda_gc": round(lam, 4), "bonferroni_0.05": bonf,
        "markers_below_bonferroni": int((df.P < bonf).sum()),
        "top10": [{"chr": int(r.CHR), "pos": int(r.POS), "p": float(r.P)} for r in top.itertuples()],
        "controls": controls,
    }
    with open(f"{a.out}.summary.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    print(f"{a.tool} {a.model} {a.trait}: {n} markers, lambda {lam:.3f}, "
          f"{summary['markers_below_bonferroni']} below Bonferroni")
    for c in controls:
        if "best_p" in c:
            print(f"  {c['gene']}: best p = {c['best_p']:.3g} at {c['best_pos']} (rank {c['genome_rank']})")
        else:
            print(f"  {c['gene']}: no markers in window")


if __name__ == "__main__":
    main()