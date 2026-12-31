#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Draw the benchmark figures of the manuscript from the result files.

Every figure is its own file (PNG for drafts, PDF for submission), with two
panels (a, b). PlantOmicsGWAS is always blue and labelled by name; every
other tool keeps one colour and is labelled "tool · model".

  fig2_association     a Manhattan plot, PlantOmicsGWAS FaST-LMM (VanRaden)
                       b QQ plot, PlantOmicsGWAS GLM vs FaST-LMM (VanRaden)
  fig3_speed_memory    a wall time, b peak memory (full panel)
  fig4_simulation      a power, b false-positive loci (scenario S1)
  fig5_prediction      genomic prediction accuracy, a FT10, b FT16
  figS1_agreement      -log10 p of PlantOmicsGWAS against GEMMA, rMVP,
                       TASSEL and PLINK 2

Inputs (made by steps 03-10):
  <full>/results/<tool>/<trait>/run*.json and gwas*.std.tsv
  <full>/control_genes.tsv
  <reduced>/sim_summary.tsv
  <reduced>/results/prediction/prediction_summary.tsv

Usage: python benchmark/11_figures.py --full <bench_dir> --reduced <bench100k_dir> [--trait FT10]
Output: <full>/results/figures/
"""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OURS = "PlantOmicsGWAS"
COLOR = {OURS: "#257de0", "GEMMA": "#f47230", "rMVP": "#00b894", "GAPIT": "#f2a600",
         "TASSEL": "#ee7fac", "PLINK 2": "#008a17"}
TOOL_NAME = {"plantomicsgwas": OURS, "gemma": "GEMMA", "rmvp": "rMVP", "gapit": "GAPIT",
             "tassel": "TASSEL", "plink2": "PLINK 2"}
TEXT, TEXT2, LIGHT_BLUE, GREY = "#191919", "#666666", "#8fb8ec", "#9c9c9c"

plt.rcParams.update({
    "font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": "#999999",
    "xtick.color": TEXT2, "ytick.color": TEXT, "axes.labelcolor": TEXT,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": "#eeeeee", "axes.axisbelow": True, "pdf.fonttype": 42,
})

# Benchmark runs per method on the full panel: (tool, label, run files summed, std.tsv prefix)
METHODS = [
    ("plink2", "PLINK 2 · GLM", ["run"], "gwas"),
    ("plantomicsgwas", f"{OURS} · GLM", ["run_linear"], "gwas_linear"),
    ("rmvp", "rMVP · MLM", ["run_import", "run_mlm"], "gwas_mlm"),
    ("plantomicsgwas", f"{OURS} · FaST-LMM", ["run_fastlmm_vanraden"], "gwas_fastlmm_vanraden"),
    ("gemma", "GEMMA · LMM", ["run_kinship", "run"], "gwas"),
    ("tassel", "TASSEL · MLM", ["run_kinship", "run"], "gwas"),
]


def tool_of(label):
    return label.split(" · ")[0]


FIG_W = 12  # every figure has the same width, so they look alike side by side


def new_fig(height, **kw):
    """Figure with constrained layout: panels, labels and titles never overlap."""
    return plt.subplots(figsize=(FIG_W, height), layout="constrained", **kw)


def save(fig, out, name, title, legend_tools=None):
    fig.get_layout_engine().set(w_pad=0.15, h_pad=0.15, wspace=0.08, hspace=0.12)
    if legend_tools:
        fig.legend(handles=[Patch(color=COLOR[t], label=t) for t in legend_tools], loc="upper center",
                   bbox_to_anchor=(0.5, 0), ncol=len(legend_tools), frameon=False)
    fig.suptitle(title, x=0.01, ha="left", fontsize=12, fontweight="bold", color=TEXT)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"  {name}.png / .pdf")


def bold_ours(ax):
    for lab in ax.get_yticklabels():
        if lab.get_text().startswith(OURS):
            lab.set_fontweight("bold")
            lab.set_color(COLOR[OURS])


def hbars(ax, labels, values, fmt, log=False, show_labels=True):
    ax.barh(labels, values, color=[COLOR[tool_of(lab)] for lab in labels], height=0.6)
    top = max(values)
    if log:
        ax.set_xscale("log")
        ax.set_xlim(right=top * 6)
    else:
        ax.set_xlim(right=top * 1.15)
    for i, v in enumerate(values):
        ax.text(v * 1.15 if log else v + top * 0.01, i, fmt(v), va="center", fontsize=9, color=TEXT)
    if show_labels:
        bold_ours(ax)
    else:
        ax.set_yticklabels([])


def read_std(path):
    return pd.read_csv(path, sep="\t")


def neglog(p):
    return -np.log10(np.clip(p, 1e-300, 1))


# ----------------------------------------------------------------------------- figure 2
def fig_association(full, trait, out):
    r = full / "results" / "plantomicsgwas" / trait
    lmm, glm = r / "gwas_fastlmm_vanraden.std.tsv", r / "gwas_linear.std.tsv"
    if not lmm.exists() or not glm.exists():
        print(f"  skipped fig2: {lmm} or {glm} missing")
        return
    df = read_std(lmm)
    summ = json.loads((r / "gwas_fastlmm_vanraden.summary.json").read_text())
    fig, (a, b) = new_fig(4.6, ncols=2, gridspec_kw=dict(width_ratios=[2.4, 1]))

    offset, ticks, starts = 0, [], {}
    for i, (c, g) in enumerate(df.groupby("CHR", sort=True)):
        starts[c] = offset
        x = g.POS.to_numpy() + offset
        a.scatter(x, neglog(g.P.to_numpy()), s=2, lw=0, color=COLOR[OURS] if i % 2 == 0 else LIGHT_BLUE,
                  rasterized=True)
        ticks.append(offset + g.POS.max() / 2)
        offset += g.POS.max() + 2e6
    a.axhline(-np.log10(summ["bonferroni_0.05"]), color=TEXT2, ls="--", lw=1)
    for ctl in summ["controls"]:
        if "best_pos" not in ctl:
            continue
        c = int(ctl["window"].split(":")[0].replace("Chr", ""))
        a.annotate(ctl["gene"], (starts[c] + ctl["best_pos"], ctl["best_log10p"]), xytext=(0, 14),
                   textcoords="offset points", ha="center", style="italic", color=TEXT,
                   arrowprops=dict(arrowstyle="-", color=TEXT2, lw=0.8))
    a.set_xticks(ticks, [f"Chr{c}" for c in starts])
    a.grid(axis="x", visible=False)
    a.set_ylabel("−log$_{10}$ p")
    a.set_ylim(0, max(neglog(df.P.to_numpy()).max(), -np.log10(summ["bonferroni_0.05"])) * 1.12)
    a.set_title(f"a  Manhattan plot · {OURS} FaST-LMM (VanRaden)", loc="left", color=COLOR[OURS],
                fontweight="bold")

    for path, col, lab in [(glm, GREY, "GLM"), (lmm, COLOR[OURS], "FaST-LMM (VanRaden)")]:
        s = json.loads(Path(str(path).replace(".std.tsv", ".summary.json")).read_text())
        p = np.sort(read_std(path).P.to_numpy())
        n = len(p)
        exp = -np.log10((np.arange(1, n + 1) - 0.5) / n)
        keep = np.unique(np.r_[np.arange(min(n, 2000)), np.linspace(0, n - 1, 3000).astype(int)])
        b.plot(exp[keep], neglog(p[keep]), color=col, lw=2, label=f"{lab}  (λ = {s['lambda_gc']:.2f})")
    lim = b.get_xlim()[1]
    b.plot([0, lim], [0, lim], color=TEXT2, lw=1)
    b.set_xlabel("expected −log$_{10}$ p")
    b.set_ylabel("observed −log$_{10}$ p")
    b.legend(title=OURS, title_fontsize=9, frameon=False, fontsize=9, loc="upper left")
    b.set_title("b  QQ plot", loc="left")
    save(fig, out, "fig2_association", f"Figure 2. {OURS} association results for flowering time ({trait})")


# ----------------------------------------------------------------------------- figure 3
def fig_speed(full, trait, out):
    rows = []
    for tool, label, runs, _ in METHODS:
        r = full / "results" / tool / trait
        recs = [json.loads((r / f"{x}.json").read_text()) for x in runs if (r / f"{x}.json").exists()]
        if len(recs) != len(runs):
            print(f"  fig3: {label} skipped (run files missing in {r})")
            continue
        rows.append((label, sum(x["wall_seconds"] for x in recs), max(x["peak_rss_mb"] for x in recs)))
    if not rows:
        print("  skipped fig3: no run files")
        return
    labels, t, m = zip(*rows)
    print("    wall time (s) and peak memory (MB) used:")
    for lab, ti, mi in rows:
        print(f"      {lab:32s} {ti:10.1f} {mi:10.1f}")
    fig, (a, b) = new_fig(4.4, ncols=2)
    hbars(a, labels, t, lambda v: f"{v:,.0f} s" if v >= 10 else f"{v:.1f} s", log=True)
    a.set_xlabel("wall time (s, log scale)")
    a.set_title("a  Wall time", loc="left")
    hbars(b, labels, m, lambda v: f"{v:,.0f} MB", show_labels=False)
    b.set_xlabel("peak memory (MB)")
    b.set_title("b  Peak memory", loc="left")
    legend = [x for x in [OURS, "GEMMA", "rMVP", "TASSEL", "PLINK 2"] if any(tool_of(lab) == x for lab in labels)]
    n_snp = len(read_std(full / "results" / "plantomicsgwas" / trait / "gwas_linear.std.tsv")) \
        if (full / "results" / "plantomicsgwas" / trait / "gwas_linear.std.tsv").exists() else None
    snps = f"{n_snp:,} SNPs, " if n_snp else ""
    save(fig, out, "fig3_speed_memory",
         f"Figure 3. Speed and memory of {OURS} and other GWAS tools ({snps}{trait})", legend)


# ----------------------------------------------------------------------------- figure 4
def model_label(tool, model):
    name = TOOL_NAME.get(tool, tool)
    m = model.replace("+3PC", "")
    m = m.replace("FaST-LMM(VanRaden)", "FaST-LMM (VanRaden)").replace("FaST-LMM(LOCO)", "FaST-LMM (LOCO)")
    return f"{name} · {m}"


def fig_simulation(reduced, out, scenario="S1"):
    path = reduced / "sim_summary.tsv"
    if not path.exists():
        print(f"  skipped fig4: {path} missing")
        return
    s = pd.read_csv(path, sep="\t")
    s = s[(s.scenario == scenario) & ~s.model.str.startswith("GLM")].copy()
    s["label"] = [model_label(t, m) for t, m in zip(s.tool, s.model)]
    s = s.sort_values("power")
    fig, (a, b) = new_fig(0.55 * len(s) + 1.6, ncols=2)
    hbars(a, list(s.label), list(s.power), lambda v: f"{v:.2f}")
    a.set_xlabel("power")
    a.set_title(f"a  Power ({scenario})", loc="left")
    hbars(b, list(s.label), list(s.false_positive_loci), lambda v: f"{v:.2f}", show_labels=False)
    b.set_xlabel("false-positive loci per replicate")
    b.set_title(f"b  False positives ({scenario}) — lower is better", loc="left")
    tools = [OURS] + sorted({tool_of(x) for x in s.label} - {OURS})
    save(fig, out, "fig4_simulation",
         f"Figure 4. Power and false positives of {OURS}, GAPIT and rMVP on simulated traits", tools)


# ----------------------------------------------------------------------------- figure 5
def fig_prediction(reduced, out):
    path = reduced / "results" / "prediction" / "prediction_summary.tsv"
    if not path.exists():
        print(f"  skipped fig5: {path} missing")
        return
    s = pd.read_csv(path, sep="\t")
    order = ["GBLUP (REML)", "Ridge (alpha 1)", "XGBoost", "Random Forest"]
    short = {"GBLUP (REML)": "GBLUP\n(REML)", "Ridge (alpha 1)": "Ridge", "XGBoost": "XGBoost",
             "Random Forest": "Random\nForest"}
    traits = list(dict.fromkeys(s.trait))
    fig, axes = new_fig(4.6, ncols=len(traits), sharey=True, squeeze=False)
    lo = s.r_mean.min() - 0.05
    hi = s.r_mean.max() + 0.03
    for ax, letter, trait in zip(axes[0], "abcdef", traits):
        t = s[s.trait == trait].set_index("model").reindex([m for m in order if m in set(s.model)])
        x = np.arange(len(t))
        ax.bar(x, t.r_mean, 0.55, yerr=t.r_sd.fillna(0), color=COLOR[OURS], capsize=2)
        for xi, v, sd in zip(x, t.r_mean, t.r_sd.fillna(0)):
            ax.text(xi, v + sd + 0.003, f"{v:.3f}", ha="center", va="bottom", fontsize=9, color=TEXT)
        ax.set_xticks(x, [short.get(m, m) for m in t.index])
        ax.set_ylim(lo, hi)
        ax.grid(axis="x", visible=False)
        h2 = t.h2_reml.dropna()
        extra = f"  (REML h² = {h2.iloc[0]:.2f})" if len(h2) else ""
        ax.set_title(f"{letter}  {trait}{extra}", loc="left")
    axes[0][0].set_ylabel("prediction accuracy r")
    n = int(s.markers.iloc[0])
    save(fig, out, "fig5_prediction",
         f"Figure 5. Genomic prediction models in {OURS} "
         f"({int(s.folds.iloc[0])}-fold CV × {int(s.repeats.iloc[0])} repeats, ~{n:,} LD-pruned SNPs)")


# ----------------------------------------------------------------------------- figure S1
def fig_agreement(full, trait, out):
    r = full / "results"
    ours_lmm = r / "plantomicsgwas" / trait / "gwas_fastlmm_vanraden.std.tsv"
    ours_glm = r / "plantomicsgwas" / trait / "gwas_linear.std.tsv"
    pairs = [(ours_lmm, r / "gemma" / trait / "gwas.std.tsv", "GEMMA · LMM", "FaST-LMM (VanRaden)"),
             (ours_lmm, r / "rmvp" / trait / "gwas_mlm.std.tsv", "rMVP · MLM", "FaST-LMM (VanRaden)"),
             (ours_lmm, r / "tassel" / trait / "gwas.std.tsv", "TASSEL · MLM", "FaST-LMM (VanRaden)"),
             (ours_glm, r / "plink2" / trait / "gwas.std.tsv", "PLINK 2 · GLM", "GLM")]
    pairs = [p for p in pairs if p[0].exists() and p[1].exists()]
    if not pairs:
        print("  skipped figS1: result files missing")
        return
    ncols = 2 if len(pairs) > 1 else 1
    nrows = int(np.ceil(len(pairs) / ncols))
    fig, axes = new_fig(5.2 * nrows, nrows=nrows, ncols=ncols, squeeze=False)
    for ax in axes.flat[len(pairs):]:
        ax.set_visible(False)
    for ax, letter, (ours, other, label, our_model) in zip(axes.flat, "abcdef", pairs):
        m = read_std(ours).merge(read_std(other), on=["CHR", "POS"], suffixes=("_o", "_t"))
        x, y = neglog(m.P_o.to_numpy()), neglog(m.P_t.to_numpy())
        rr = np.corrcoef(x, y)[0, 1]
        ax.scatter(x, y, s=3, lw=0, alpha=0.6, color=COLOR[tool_of(label)], rasterized=True)
        top = max(x.max(), y.max()) * 1.05
        ax.plot([0, top], [0, top], color=TEXT2, lw=1)
        ax.set_xlim(0, top)
        ax.set_ylim(0, top)
        ax.set_aspect("equal")
        ax.set_xlabel(f"{OURS} · {our_model}  (−log$_{{10}}$ p)", color=COLOR[OURS])
        ax.set_ylabel(f"{label}  (−log$_{{10}}$ p)")
        ax.set_title(f"{letter}  vs {label}", loc="left")
        ax.text(0.04, 0.95, f"r = {rr:.4f}\n{len(m):,} SNPs", transform=ax.transAxes, va="top", fontsize=9,
                color=TEXT)
        print(f"    {label}: r = {rr:.6f} over {len(m):,} SNPs")
    save(fig, out, "figS1_agreement", f"Figure S1. Agreement of {OURS} with other GWAS tools ({trait})")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--full", required=True, help="full-panel benchmark directory (e.g. ~/data/arabidopsis/bench)")
    ap.add_argument("--reduced", required=True, help="reduced-panel directory with simulation and prediction results")
    ap.add_argument("--trait", default="FT10")
    ap.add_argument("--out", default=None, help="output folder (default <full>/results/figures)")
    a = ap.parse_args()
    full, reduced = Path(a.full).expanduser(), Path(a.reduced).expanduser()
    out = Path(a.out).expanduser() if a.out else full / "results" / "figures"
    out.mkdir(parents=True, exist_ok=True)
    print(f"Writing figures to {out}")
    fig_association(full, a.trait, out)
    fig_speed(full, a.trait, out)
    fig_simulation(reduced, out)
    fig_prediction(reduced, out)
    fig_agreement(full, a.trait, out)


if __name__ == "__main__":
    main()