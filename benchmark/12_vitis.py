#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) Ye-Lab (PKU-IAAS)
"""Vitis case study: association with graph-derived variants (SNPs, indels, SVs).

Input: a graph-derived cohort VCF (vg call, many indels and SVs) and one
phenotype (stomatal density) for the same accessions.

Steps
  1. Genotype-level quality masking with bcftools (+setGT): a genotype with
     FORMAT/DP < --min-dp or FORMAT/GQ < --min-gq is set to missing, the site
     is kept (the same rule as the PlantOmicsGWAS VCF filter).
  2. Allele-level coding (VariantPAVBuilder, encoding "allele"): one marker per
     alternative allele, classified as SNP, INDEL or SV (>= 50 bp).
  3. Three principal components as covariates (from SNP markers when the VCF
     has at least 1,000 SNP alleles, otherwise from all markers).
  4. Baseline scan with the same mixed model (REML, LOCO kinship): SNP markers
     only when there are enough SNPs (what a SNP-based study would see),
     otherwise the alleles of biallelic sites only (what a pipeline that keeps
     biallelic records sees).
  5. Full scan: all alleles of all marker types in one mixed model (same samples,
     covariates and kinship), with joint F-tests of all alleles of each site.
  6. Optional reference: GEMMA (-gk 1, -lmm 1) on the biallelic records of the
     baseline, when plink2 and gemma are on PATH (--gemma auto|yes|no).
  7. Summary (vitis_summary.json, printed) and Figure 6 (PNG + PDF).

Markers carried by fewer than --min-count samples (or missing in more than
--max-missing of samples, default 20 %) are not tested.

Usage:
  python benchmark/12_vitis.py --vcf merged.vgCall.vcf --pheno phenotype_ready.txt \
      --out ~/Desktop/final_test/results
The phenotype file may be "FID IID value" without header (PLINK style) or a
table with a header; --trait names the column in the second case.
"""
import argparse
import json
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import pandas as pd

TRAIT = "stomatal_density"
CLASS_COLOR = {"SNP": "#257de0", "INDEL": "#f47230", "SV": "#6a4ce2"}
SVTYPE_COLOR = {"INS": "#257de0", "DEL": "#f47230", "other": "#6a4ce2"}
MIN_SNPS = 1000
TEXT, TEXT2 = "#191919", "#666666"


def log(msg):
    print(msg, flush=True)


def run(cmd, **kw):
    log("  $ " + " ".join(str(c) for c in cmd))
    subprocess.run([str(c) for c in cmd], check=True, **kw)


# ----------------------------------------------------------------------------- inputs
def read_phenotype(path, trait_col):
    """PLINK-style 'FID IID value' (no header) or a table with a header."""
    first = Path(path).read_text().splitlines()[0].split()
    try:
        float(first[-1])
        df = pd.read_csv(path, sep=r"\s+", header=None)
        df = df.iloc[:, -2:]
        df.columns = ["IID", TRAIT]
    except ValueError:
        df = pd.read_csv(path, sep=None, engine="python")
        col = trait_col or df.columns[-1]
        iid = "IID" if "IID" in df.columns else df.columns[0]
        df = df[[iid, col]].rename(columns={iid: "IID", col: TRAIT})
    df["IID"] = df["IID"].astype(str)
    df[TRAIT] = pd.to_numeric(df[TRAIT], errors="coerce")
    df.loc[df[TRAIT] == -9, TRAIT] = np.nan          # PLINK missing code
    df = df.dropna()
    return pd.Series(df[TRAIT].to_numpy(), index=pd.Index(df["IID"], name="Sample"), name=TRAIT)


def mask_genotypes(vcf, out, min_dp, min_gq, threads):
    masked = out / "vitis.masked.vcf.gz"
    if masked.exists():
        log(f"[1] masked VCF exists: {masked}")
        return masked
    log(f"[1] masking genotypes with DP < {min_dp} or GQ < {min_gq}")
    run(["bcftools", "+setGT", "--threads", threads, "-Oz", "-o", masked, vcf, "--",
         "-t", "q", "-n", ".", "-i", f"FMT/DP<{min_dp} | FMT/GQ<{min_gq}"])
    run(["bcftools", "index", "-f", masked])
    return masked


# ----------------------------------------------------------------------------- GEMMA reference
def gemma_reference(masked, y, pcs, out, threads, snps_only):
    g = out / "gemma"
    g.mkdir(exist_ok=True)
    ph = g / "pheno.txt"
    pd.DataFrame({"#IID": y.index, TRAIT: y.values}).to_csv(ph, sep="\t", index=False)
    cmd = ["plink2", "--vcf", masked, "--max-alleles", "2", "--set-all-var-ids", "@:#",
           "--rm-dup", "force-first", "--pheno", ph, "--maf", "0.05", "--geno", "0.2",
           "--keep", ph, "--threads", threads, "--make-bed", "--out", g / "snps", "--silent"]
    if snps_only:
        cmd[3:3] = ["--snps-only", "just-acgt"]
    run(cmd)
    fam = pd.read_csv(g / "snps.fam", sep=r"\s+", header=None)
    cov = pcs.reindex(fam[1].astype(str))
    pd.concat([pd.Series(1, index=cov.index), cov], axis=1).to_csv(
        g / "covar.txt", sep=" ", header=False, index=False)
    run(["gemma", "-bfile", g / "snps", "-gk", "1", "-outdir", g, "-o", "kin"],
        stdout=subprocess.DEVNULL)
    run(["gemma", "-bfile", g / "snps", "-k", g / "kin.cXX.txt", "-c", g / "covar.txt",
         "-lmm", "1", "-outdir", g, "-o", "lmm"], stdout=subprocess.DEVNULL)
    res = pd.read_csv(g / "lmm.assoc.txt", sep="\t")
    return res.rename(columns={"chr": "chrom", "ps": "pos", "p_wald": "p_value"})


# ----------------------------------------------------------------------------- summary helpers
def lambda_gc(p):
    from scipy.stats import chi2
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    return float(np.median(chi2.isf(p, 1)) / chi2.ppf(0.5, 1)) if p.size else float("nan")


def loci(df, threshold, window):
    """Group markers below threshold into loci (markers within window bp)."""
    sig = df[df.p_value < threshold].sort_values(["chrom", "pos"])
    out, cur = [], None
    for r in sig.itertuples():
        if cur and r.chrom == cur["chrom"] and r.pos - cur["end"] <= window:
            cur["end"] = r.pos
            cur["markers"].append(r)
        else:
            if cur:
                out.append(cur)
            cur = {"chrom": r.chrom, "start": r.pos, "end": r.pos, "markers": [r]}
    if cur:
        out.append(cur)
    cols = ["chrom", "start", "end", "n_markers", "marker_types", "lead_marker", "lead_type",
            "lead_pos", "lead_p", "lead_sv_type", "lead_length_change"]
    rows = []
    for c in out:
        lead = min(c["markers"], key=lambda m: m.p_value)
        types = sorted({m.marker_type for m in c["markers"]})
        rows.append({"chrom": c["chrom"], "start": int(c["start"]), "end": int(c["end"]),
                     "n_markers": len(c["markers"]), "marker_types": "+".join(types),
                     "lead_marker": lead.marker, "lead_type": lead.marker_type,
                     "lead_pos": int(lead.pos), "lead_p": float(lead.p_value),
                     "lead_sv_type": getattr(lead, "sv_type", "") or "",
                     "lead_length_change": getattr(lead, "length_change", np.nan)})
    return pd.DataFrame(rows, columns=cols)


# ----------------------------------------------------------------------------- figure 6
def color_groups(df):
    """Colour key: marker type when several types, SV type when all markers are SVs."""
    if df.marker_type.nunique() > 1:
        return df.marker_type, CLASS_COLOR
    sv = df["sv_type"].fillna("").astype(str)
    return sv.where(sv.isin(["INS", "DEL"]), "other"), SVTYPE_COLOR


def manhattan(ax, df, threshold, title, color_by_class):
    chroms = sorted(df.chrom.unique(), key=lambda c: (len(str(c)), str(c)))
    offset, ticks, labels = 0, [], []
    for i, c in enumerate(chroms):
        g = df[df.chrom == c]
        x = g.pos.to_numpy() + offset
        lp = -np.log10(np.clip(g.p_value.to_numpy(dtype=float), 1e-300, 1))
        if color_by_class:
            key, colors = color_groups(g)
            for k, (cls, col) in enumerate(colors.items()):
                m = (key == cls).to_numpy()
                ax.scatter(x[m], lp[m], s=5, lw=0, color=col, alpha=0.8, rasterized=True, zorder=1 + k)
        else:
            ax.scatter(x, lp, s=4, lw=0, color=CLASS_COLOR["SNP"] if i % 2 == 0 else "#8fb8ec", rasterized=True)
        ticks.append(offset + g.pos.max() / 2)
        labels.append(str(c).replace("chr", "").lstrip("0"))
        offset += g.pos.max() + 1e6
    ax.axhline(-np.log10(threshold), color=TEXT2, ls="--", lw=1)
    ax.set_xticks(ticks, labels)
    ax.set_xlabel("chromosome")
    ax.set_ylabel("−log$_{10}$ p")
    ax.grid(axis="x", visible=False)
    ax.set_title(title, loc="left")


def figure6(snp_res, joint_res, out, n_samples, base_label):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.grid": True, "grid.color": "#eeeeee",
                         "axes.axisbelow": True, "pdf.fonttype": 42, "axes.edgecolor": "#999999"})
    fig, (a, b) = plt.subplots(2, 1, figsize=(12, 7.6), layout="constrained", sharey=True)
    manhattan(a, snp_res, 0.05 / len(snp_res), f"a  {base_label} (PlantOmicsGWAS mixed model)", False)
    types = "+".join(sorted(joint_res.marker_type.unique()))
    manhattan(b, joint_res, 0.05 / len(joint_res),
              f"b  All alleles ({types}), allele-level coding (PlantOmicsGWAS pangenome module)", True)
    _, colors = color_groups(joint_res)
    b.legend(handles=[Line2D([], [], marker="o", ls="", color=c, label=k) for k, c in colors.items()],
             loc="upper right", frameon=False, ncol=3)
    fig.get_layout_engine().set(h_pad=0.15, hspace=0.08)
    fig.suptitle(f"Figure 6. Vitis stomatal density with graph-derived variants ({n_samples} accessions)",
                 x=0.01, ha="left", fontsize=12, fontweight="bold", color=TEXT)
    for ext in ("png", "pdf"):
        fig.savefig(out / f"fig6_vitis.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    log(f"  figure: {out / 'fig6_vitis.png'} / .pdf")


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--vcf", required=True)
    ap.add_argument("--pheno", required=True)
    ap.add_argument("--trait", default=None, help="phenotype column (tables with a header)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--exclude", default="", help="accessions to leave out, comma-separated (sensitivity analysis)")
    ap.add_argument("--masked-vcf", default=None, help="reuse a masked VCF from an earlier run (skips step 1)")
    ap.add_argument("--reuse", action="store_true",
                    help="reuse vitis_snp_only.csv / vitis_joint.csv in --out from an earlier run (skips steps 3-5)")
    ap.add_argument("--min-dp", type=int, default=5)
    ap.add_argument("--min-gq", type=int, default=20)
    ap.add_argument("--min-count", type=int, default=6, help="minimum carriers and non-carriers per allele")
    ap.add_argument("--max-missing", type=float, default=0.20, help="maximum missing rate per marker")
    ap.add_argument("--pcs", type=int, default=3)
    ap.add_argument("--window", type=int, default=50000, help="bp to merge significant markers into loci")
    ap.add_argument("--gemma", choices=["auto", "yes", "no"], default="auto")
    ap.add_argument("--threads", type=int, default=4)
    a = ap.parse_args()

    from plantvarfilter.pangenome_module.vcf_pav_builder import VariantPAVBuilder
    from plantvarfilter.pangenome_module.pangwas_job import genotype_pcs
    from plantvarfilter.pangenome_module.pangwas_pipeline import pangwas_joint, split_variant_layers

    out = Path(a.out).expanduser()
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    y = read_phenotype(a.pheno, a.trait)
    excluded = [x.strip() for x in a.exclude.split(",") if x.strip()]
    if excluded:
        y = y.drop(index=[x for x in excluded if x in y.index])
        log(f"excluded {len(excluded)} accessions: {', '.join(excluded)}")
    log(f"phenotype: {len(y)} accessions, {TRAIT} {y.min():.1f} to {y.max():.1f} "
        f"(median {y.median():.1f}); five largest: {', '.join(f'{i} {v:.1f}' for i, v in y.nlargest(5).items())}")

    if a.masked_vcf:
        masked = Path(a.masked_vcf).expanduser()
        log(f"[1] using masked VCF {masked}")
    else:
        masked = mask_genotypes(Path(a.vcf).expanduser(), out, a.min_dp, a.min_gq, a.threads)

    log("[2] allele-level coding")
    matrix, ann = VariantPAVBuilder(vcf_path=str(masked), encoding="allele").build()
    shared = [s for s in y.index if s in set(matrix.index.astype(str))]
    matrix.index = matrix.index.astype(str)
    matrix, y = matrix.loc[shared], y.loc[shared]
    n_sites = ann.site.nunique()
    multi = int((ann.groupby("site").size() > 1).sum())
    log(f"  {len(shared)} accessions with genotypes and phenotype; {n_sites:,} sites, "
        f"{len(ann):,} alleles ({multi:,} multi-allelic sites)")
    log("  alleles by class: " + ", ".join(f"{k} {v:,}" for k, v in ann.variant_class.value_counts().items()))
    lc = pd.to_numeric(ann.length_change, errors="coerce").abs()
    log(f"  |length change| per allele: median {lc.median():.0f} bp; < 50 bp: {(lc < 50).sum():,}; "
        f"0 bp (same-length alleles): {(lc == 0).sum():,}")
    if "sv_type" in ann.columns:
        log("  SV types: " + ", ".join(f"{k or 'none'} {v:,}" for k, v in ann.sv_type.value_counts().items()))

    miss = matrix.isna().mean()
    log(f"  missing rate per allele after masking: median {miss.median():.2f}; "
        f"{(miss <= a.max_missing).mean():.0%} of alleles at or below --max-missing {a.max_missing}")
    layers = split_variant_layers(matrix, ann)
    site_map = dict(zip(ann.marker.astype(str), ann.site.astype(str)))
    common = dict(method="lmm", min_presence_count=a.min_count, min_absence_count=a.min_count,
                  max_missingness=a.max_missing)

    use_snps = "SNP" in layers and layers["SNP"].shape[1] >= MIN_SNPS
    if use_snps:
        base_label, base_layers = "SNP markers only", {"SNP": layers["SNP"]}
        pc_source = layers["SNP"]
    else:
        bi = set(ann.loc[ann.n_alt_alleles == 1, "marker"].astype(str))
        base_layers = {k: v[[c for c in v.columns if c in bi]] for k, v in layers.items()}
        base_layers = {k: v for k, v in base_layers.items() if v.shape[1]}
        base_label = "Biallelic sites only"
        pc_source = pd.concat(list(layers.values()), axis=1)
        log(f"  fewer than {MIN_SNPS} SNP alleles: baseline = alleles of biallelic sites "
            f"({sum(v.shape[1] for v in base_layers.values()):,})")
    log(f"[3] {a.pcs} PCs from {'SNP markers' if use_snps else 'all markers'}")
    pcs = genotype_pcs(pc_source, a.pcs)

    done = (out / "vitis_snp_only.csv").exists() and (out / "vitis_joint.csv").exists()
    if a.reuse and done:
        log("[4-5] reusing finished scans from --out")
        snp = pd.read_csv(out / "vitis_snp_only.csv")
        joint = pd.read_csv(out / "vitis_joint.csv")
        sp = out / "vitis_joint_sites.csv"
        sites = pd.read_csv(sp) if sp.exists() else None
        summ = pd.DataFrame([{"marker_type": t, "n_tested": len(g), "min_p": g.p_value.min(),
                              "lambda_gc": lambda_gc(g.p_value)} for t, g in joint.groupby("marker_type")])
    else:
        log(f"[4] baseline mixed model: {base_label}")
        snp = pangwas_joint(base_layers, y, covariates=pcs, **common)
        log("[5] full mixed model, all alleles: " + ", ".join(f"{k} {v.shape[1]:,}" for k, v in layers.items()))
        joint = pangwas_joint(layers, y, covariates=pcs, sites=site_map, **common)

        summ = joint.attrs.get("joint_summary")   # attrs are lost by join below
        sites = joint.attrs.get("site_tests")
        info = ann.set_index("marker")[["pos", "sv_type", "length_change", "n_alt_alleles"]]
        snp = snp.join(info, on="marker")
        joint = joint.join(info, on="marker")
        snp.to_csv(out / "vitis_snp_only.csv", index=False)
        joint.to_csv(out / "vitis_joint.csv", index=False)
        if sites is not None and len(sites):
            sites.to_csv(out / "vitis_joint_sites.csv", index=False)

    thr_snp, thr_joint = 0.05 / len(snp), 0.05 / len(joint)
    loci_snp = loci(snp, thr_snp, a.window)
    loci_joint = loci(joint, thr_joint, a.window)
    # loci of the full scan with no baseline signal (p < 1e-4) within the window
    new = []
    for r in loci_joint.itertuples():
        near = snp[(snp.chrom == r.chrom) & (snp.pos >= r.start - a.window) & (snp.pos <= r.end + a.window)]
        if not (near.p_value < 1e-4).any():
            new.append(r.lead_marker)
    loci_joint["no_snp_signal"] = loci_joint.lead_marker.isin(new)
    loci_snp.to_csv(out / "vitis_loci_snp_only.csv", index=False)
    loci_joint.to_csv(out / "vitis_loci_joint.csv", index=False)

    summary = {
        "accessions": len(shared), "sites": int(n_sites), "alleles": int(len(ann)),
        "multi_allelic_sites": multi,
        "alleles_by_class": {k: int(v) for k, v in ann.variant_class.value_counts().items()},
        "excluded": excluded,
        "masking": {"min_dp": a.min_dp, "min_gq": a.min_gq}, "min_count": a.min_count,
        "max_missing": a.max_missing, "pcs": a.pcs,
        "baseline": base_label,
        "snp_only": {"tested": int(len(snp)), "lambda_gc": round(lambda_gc(snp.p_value), 3),
                     "bonferroni": thr_snp, "markers_below": int((snp.p_value < thr_snp).sum()),
                     "loci": int(len(loci_snp)), "min_p": float(snp.p_value.min())},
        "joint": {"tested": int(len(joint)), "lambda_gc": round(lambda_gc(joint.p_value), 3),
                  "bonferroni": thr_joint, "markers_below": int((joint.p_value < thr_joint).sum()),
                  "loci": int(len(loci_joint)), "loci_without_snp_signal": int(len(new)),
                  "min_p": float(joint.p_value.min()),
                  "per_type": summ.round(4).to_dict("records") if summ is not None else None},
        "top10_joint": joint.head(10)[["marker", "marker_type", "chrom", "pos", "p_value", "sv_type",
                                       "length_change"]].to_dict("records"),
    }
    if sites is not None and len(sites):
        ms = sites[sites.n_alleles_tested > 1]
        summary["multi_allelic_site_tests"] = {
            "tested": int(len(ms)),
            "site_p_below_bonferroni_but_no_single_allele": int(
                ((ms.p_value < 0.05 / max(len(sites), 1)) & (ms.min_allele_p >= thr_joint)).sum()),
            "top5": ms.head(5)[["site", "p_value", "n_alleles_tested", "min_allele_p"]].to_dict("records"),
        }

    use_gemma = a.gemma == "yes" or (a.gemma == "auto" and shutil.which("gemma") and shutil.which("plink2"))
    if use_gemma:
        log("[6] GEMMA reference on biallelic records")
        gres = gemma_reference(masked, y, pcs, out, a.threads, use_snps)
        summary["gemma_snps"] = {"tested": int(len(gres)), "lambda_gc": round(lambda_gc(gres.p_value), 3),
                                 "markers_below": int((gres.p_value < 0.05 / len(gres)).sum()),
                                 "min_p": float(gres.p_value.min()),
                                 "top_marker": f"{gres.loc[gres.p_value.idxmin(), 'chrom']}:"
                                               f"{int(gres.loc[gres.p_value.idxmin(), 'pos'])}"}
    summary["seconds"] = round(time.time() - t0, 1)
    (out / "vitis_summary.json").write_text(json.dumps(summary, indent=2, default=str))

    log("[7] figure")
    figure6(snp, joint, out, len(shared), base_label)

    log("\n===== summary =====")
    log(f"accessions {len(shared)}; sites {n_sites:,}; alleles {len(ann):,} "
        f"({', '.join(f'{k} {v:,}' for k, v in summary['alleles_by_class'].items())})")
    for key, name in (("snp_only", "baseline"), ("joint", "all alleles")):
        s = summary[key]
        log(f"{name:11s}: {s['tested']:,} tested, lambda {s['lambda_gc']}, {s['markers_below']} below Bonferroni, "
            f"{s['loci']} loci, min p {s['min_p']:.2e}")
    log(f"baseline = {base_label}; full-scan loci without baseline signal: {len(new)}")
    if summ is not None:
        log(summ.to_string(index=False))
    log("top joint markers:")
    log(joint.head(10)[["marker", "marker_type", "p_value", "sv_type", "length_change"]].to_string(index=False))
    if "multi_allelic_site_tests" in summary:
        log(f"multi-allelic site tests: {json.dumps(summary['multi_allelic_site_tests'], default=str)}")
    if "gemma_snps" in summary:
        log(f"GEMMA biallelic records: {summary['gemma_snps']}")
    log(f"done in {summary['seconds']} s; results in {out}")


if __name__ == "__main__":
    main()