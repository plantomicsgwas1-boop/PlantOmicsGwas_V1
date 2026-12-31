#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Figure 6 of the manuscript: Vitis stomatal density with and without Muscadinia.

Reads the all-allele scans written by 12_vitis.py for two runs (all phenotyped
accessions, and the same run with the four V. rotundifolia accessions left out)
and draws, for each run, a Manhattan plot coloured by SV type and a QQ plot
with the genomic inflation factor.

Usage:
  python benchmark/13_vitis_figure.py --with ~/Desktop/final_test/results \
      --without ~/Desktop/final_test/results_no_muscadine
Output: fig6_vitis.png / .pdf in the --without folder (or --out).
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from scipy.stats import chi2  # noqa: E402

SV_COLOR = {"DEL": "#f47230", "INS": "#257de0", "other": "#6a4ce2"}
TEXT, TEXT2 = "#191919", "#666666"
plt.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": "#999999",
    "xtick.color": TEXT2, "ytick.color": TEXT, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": "#eeeeee", "axes.axisbelow": True, "pdf.fonttype": 42,
})


def lambda_gc(p):
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    return float(np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1))


def load(folder):
    folder = Path(folder).expanduser()
    df = pd.read_csv(folder / "vitis_joint.csv")
    df = df.dropna(subset=["p_value", "pos"])
    sv = df["sv_type"].fillna("").astype(str)
    df["svkey"] = sv.where(sv.isin(["INS", "DEL"]), "other")
    summ = json.loads((folder / "vitis_summary.json").read_text())
    return df, summ


def manhattan(ax, df, title, ymax):
    chroms = sorted(df.chrom.unique(), key=lambda c: (len(str(c)), str(c)))
    offset, ticks, labels = 0, [], []
    for c in chroms:
        g = df[df.chrom == c]
        x = g.pos.to_numpy() + offset
        lp = -np.log10(np.clip(g.p_value.to_numpy(dtype=float), 1e-300, 1))
        for k, col in SV_COLOR.items():
            m = (g.svkey == k).to_numpy()
            ax.scatter(x[m], lp[m], s=4, lw=0, color=col, alpha=0.75, rasterized=True)
        ticks.append(offset + g.pos.max() / 2)
        labels.append(str(c).replace("chr", "").lstrip("0"))
        offset += g.pos.max() + 3e6
    thr = 0.05 / len(df)
    ax.axhline(-np.log10(thr), color=TEXT2, ls="--", lw=1)
    n_sig = int((df.p_value < thr).sum())
    ax.text(0.995, -np.log10(thr), f" Bonferroni ({n_sig} marker{'' if n_sig == 1 else 's'} above)", transform=ax.get_yaxis_transform(),
            ha="right", va="bottom", fontsize=8.5, color=TEXT2)
    ax.set_xticks(ticks, labels, fontsize=8.5)
    ax.set_xlabel("chromosome")
    ax.set_ylabel("−log$_{10}$ p")
    ax.set_ylim(0, ymax)
    ax.grid(axis="x", visible=False)
    ax.set_title(title, loc="left")


def qq(ax, df, title, ymax):
    p = np.sort(df.p_value.to_numpy(dtype=float))
    n = len(p)
    exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
    ax.scatter(exp, -np.log10(np.clip(p, 1e-300, 1)), s=4, lw=0, color="#6a4ce2", rasterized=True)
    lim = exp.max() * 1.05
    ax.plot([0, lim], [0, lim], color=TEXT2, lw=1)
    ax.set_ylim(0, ymax)
    ax.set_xlabel("expected −log$_{10}$ p")
    ax.set_ylabel("observed −log$_{10}$ p")
    ax.text(0.05, 0.92, f"λ = {lambda_gc(df.p_value):.2f}", transform=ax.transAxes, fontsize=10, color=TEXT)
    ax.set_title(title, loc="left")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--with", dest="with_dir", required=True, help="12_vitis.py output, all accessions")
    ap.add_argument("--without", required=True, help="12_vitis.py output, Muscadinia excluded")
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    d1, s1 = load(a.with_dir)
    d2, s2 = load(a.without)
    out = Path(a.out or a.without).expanduser()
    out.mkdir(parents=True, exist_ok=True)

    top = max(-np.log10(d.p_value.min()) for d in (d1, d2))
    ymax = max(top, -np.log10(0.05 / min(len(d1), len(d2)))) * 1.12
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.8), layout="constrained",
                             gridspec_kw=dict(width_ratios=[3.2, 1]))
    n1, n2 = s1["accessions"], s2["accessions"]
    manhattan(axes[0, 0], d1, f"a  All phenotyped accessions (n = {n1}), including four V. rotundifolia", ymax)
    qq(axes[0, 1], d1, "b  QQ plot", ymax)
    manhattan(axes[1, 0], d2, f"c  V. rotundifolia excluded (n = {n2})", ymax)
    qq(axes[1, 1], d2, "d  QQ plot", ymax)
    fig.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in SV_COLOR.items()],
               loc="upper center", bbox_to_anchor=(0.5, 0), ncol=3, frameon=False,
               title="structural-variant allele (PlantOmicsGWAS allele-level coding)")
    fig.get_layout_engine().set(w_pad=0.15, h_pad=0.15, wspace=0.06, hspace=0.12)
    fig.suptitle("Figure 6. Vitis stomatal density with graph-derived structural variants "
                 "(PlantOmicsGWAS mixed model)", x=0.01, ha="left", fontsize=12, fontweight="bold", color=TEXT)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"fig6_vitis.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    for name, d, s in (("with", d1, s1), ("without", d2, s2)):
        print(f"{name:8s}: n = {s['accessions']}, {len(d):,} alleles tested, lambda {lambda_gc(d.p_value):.3f}, "
              f"{int((d.p_value < 0.05 / len(d)).sum())} above Bonferroni, min p {d.p_value.min():.2e}")
    print(f"figure: {out / 'fig6_vitis.png'} / .pdf")


if __name__ == "__main__":
    main()