"""From GWAS hits to loci and candidate genes.

1. LD clumping (as PLINK ``--clump``): the most significant marker below
   ``p1`` becomes a lead; every marker within ``window_kb`` on the same
   chromosome with p below ``p2`` and r2 with the lead of at least ``r2``
   joins its locus and cannot lead another one. Without genotypes, clumping
   falls back to distance only.
2. Locus intervals: the span of the clumped markers.
3. Candidate genes: every gene overlapping the locus interval extended by
   ``flank_kb``, the gene that contains the lead marker (if any) and the
   nearest gene to the lead, with distances measured to the gene body.
"""

from __future__ import annotations

import gzip
import os
import re
from typing import Callable, Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

LogFn = Optional[Callable[[str], None]]


def normalize_chrom(value) -> str:
    """'Chr05', 'chr5', '5' -> '5'; other names keep their case-folded form."""
    text = str(value).strip()
    m = re.fullmatch(r"(?i)(?:chr(?:omosome)?)?0*(\d+)(?:\.0+)?", text)
    if m:
        return m.group(1)
    return re.sub(r"(?i)^chr(omosome)?", "", text).lower()


# ----------------------------------------------------------------------
# Genotype access for LD
# ----------------------------------------------------------------------

class BedLD:
    """r2 between markers of a PLINK file, reading only the columns needed."""

    def __init__(self, bed_prefix: str):
        from pysnptools.snpreader import Bed
        self.bed = Bed(bed_prefix, count_A1=False)
        self.index = {str(s): i for i, s in enumerate(self.bed.sid)}

    def has(self, snp: str) -> bool:
        return str(snp) in self.index

    def r2(self, lead: str, others: Sequence[str]) -> np.ndarray:
        cols = [self.index[str(lead)]] + [self.index[str(s)] for s in others]
        G = self.bed[:, cols].read(dtype="float64").val
        mean = np.nanmean(G, axis=0)
        G = np.where(np.isnan(G), mean, G) - mean
        norm = np.sqrt((G * G).sum(axis=0))
        norm[norm == 0] = np.inf
        Z = G / norm
        return (Z[:, 1:].T @ Z[:, 0]) ** 2


# ----------------------------------------------------------------------
# Clumping
# ----------------------------------------------------------------------

def clump(
    results: pd.DataFrame,
    p1: Optional[float] = None,
    p2: float = 0.01,
    r2: float = 0.2,
    window_kb: float = 250.0,
    ld: Optional[BedLD] = None,
    snp_col: str = "SNP",
    chr_col: str = "Chr",
    pos_col: str = "ChrPos",
    p_col: str = "PValue",
    log: LogFn = None,
) -> pd.DataFrame:
    """Clump association results into loci.

    ``p1`` defaults to the Bonferroni threshold 0.05 / number of tested
    markers. Returns one row per locus: ``Locus, LeadSNP, Chr, LeadPos,
    LeadP, NSNPs, Start, End, Members``.
    """
    df = results[[snp_col, chr_col, pos_col, p_col]].copy()
    df.columns = ["SNP", "Chr", "Pos", "P"]
    df["P"] = pd.to_numeric(df["P"], errors="coerce")
    df["Pos"] = pd.to_numeric(df["Pos"], errors="coerce")
    df = df.dropna(subset=["P", "Pos"])
    df["SNP"] = df["SNP"].astype(str)
    df["ChrKey"] = df["Chr"].map(normalize_chrom)
    if p1 is None:
        p1 = 0.05 / max(len(df), 1)
    if not p2 >= p1:
        raise ValueError("p2 must be >= p1.")
    window = float(window_kb) * 1000.0

    cand = df[df["P"] <= p2].sort_values("P", kind="mergesort")
    by_chrom = {c: g.sort_values("Pos") for c, g in cand.groupby("ChrKey")}
    assigned: set = set()
    loci: List[Dict] = []
    use_ld = ld is not None

    for _, lead in cand[cand["P"] <= p1].iterrows():
        if lead["SNP"] in assigned:
            continue
        g = by_chrom[lead["ChrKey"]]
        near = g[(g["Pos"] - lead["Pos"]).abs() <= window]
        near = near[~near["SNP"].isin(assigned) & (near["SNP"] != lead["SNP"])]
        members = list(near["SNP"])
        if use_ld and members and ld.has(lead["SNP"]):
            known = [s for s in members if ld.has(s)]
            keep = set()
            if known:
                r2v = ld.r2(lead["SNP"], known)
                keep = {s for s, v in zip(known, r2v) if v >= r2}
            members = [s for s in members if s in keep]
        group = [lead["SNP"]] + members
        assigned.update(group)
        pos = g.set_index("SNP").loc[group, "Pos"]
        loci.append({
            "LeadSNP": lead["SNP"], "Chr": lead["Chr"], "LeadPos": int(lead["Pos"]),
            "LeadP": float(lead["P"]), "NSNPs": len(group),
            "Start": int(pos.min()), "End": int(pos.max()),
            "Members": ";".join(group),
        })

    out = pd.DataFrame(loci, columns=["LeadSNP", "Chr", "LeadPos", "LeadP", "NSNPs",
                                      "Start", "End", "Members"])
    out.insert(0, "Locus", [f"L{i + 1}" for i in range(len(out))])
    if log:
        log(f"[PEAKS] {len(out)} loci from {int((df['P'] <= p1).sum())} markers with "
            f"p <= {p1:.3g} ({'LD r2 >= ' + str(r2) if use_ld else 'distance only'}, "
            f"window {window_kb:g} kb).")
    return out


# ----------------------------------------------------------------------
# Genes
# ----------------------------------------------------------------------

def _attributes(text: str) -> Dict[str, str]:
    out: Dict[str, str] = {}
    for part in text.strip().split(";"):
        part = part.strip()
        if not part:
            continue
        if "=" in part:
            k, v = part.split("=", 1)
        else:
            seg = part.split(None, 1)
            k, v = seg[0], (seg[1] if len(seg) > 1 else "")
        out[k.strip()] = v.strip().strip('"')
    return out


def load_genes(path: str) -> pd.DataFrame:
    """Gene bodies from a GTF/GFF3 (gz accepted).

    Uses ``gene`` features; for files without them, transcripts/mRNAs are
    merged per gene. Columns: Chr, ChrKey, Start, End, Strand, GeneID, GeneName.
    """
    if not os.path.isfile(path):
        raise FileNotFoundError(f"GTF/GFF not found: {path}")
    opener = gzip.open if str(path).endswith(".gz") else open
    genes, tx = [], []
    with opener(path, "rt") as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feature = f[2]
            if feature not in ("gene", "mRNA", "transcript"):
                continue
            try:
                start, end = int(f[3]), int(f[4])
            except ValueError:
                continue
            a = _attributes(f[8])
            if feature == "gene":
                gid = a.get("gene_id") or a.get("ID") or a.get("Name") or ""
            else:
                gid = a.get("gene_id") or a.get("Parent") or a.get("gene") or a.get("ID") or ""
            gid = gid.split(",")[0].replace("gene:", "")
            name = a.get("gene_name") or a.get("Name") or a.get("symbol") or gid
            row = (f[0], start, end, f[6], gid, name if feature == "gene" else gid)
            (genes if feature == "gene" else tx).append(row)
    cols = ["Chr", "Start", "End", "Strand", "GeneID", "GeneName"]
    df = pd.DataFrame(genes, columns=cols)
    if tx:
        t = pd.DataFrame(tx, columns=cols)
        t = t[~t["GeneID"].isin(set(df["GeneID"]))]
        if not t.empty:
            t = t.groupby(["Chr", "GeneID"], as_index=False).agg(
                Start=("Start", "min"), End=("End", "max"),
                Strand=("Strand", "first"), GeneName=("GeneName", "first"))
            df = pd.concat([df, t[cols]], ignore_index=True)
    if df.empty:
        raise ValueError(f"No gene, mRNA or transcript features found in {path}.")
    df = df.drop_duplicates(["Chr", "GeneID"])
    df["ChrKey"] = df["Chr"].map(normalize_chrom)
    return df.sort_values(["ChrKey", "Start"]).reset_index(drop=True)


def annotate_loci(
    loci: pd.DataFrame,
    genes: pd.DataFrame,
    flank_kb: float = 10.0,
    max_genes_listed: int = 50,
) -> pd.DataFrame:
    """Add candidate genes to each locus.

    Columns added: ``LeadInGene`` (gene containing the lead marker),
    ``NearestGene`` and ``NearestGeneDistance`` (bp from the lead to the gene
    body, 0 inside), ``NGenes`` and ``Genes`` (all genes overlapping
    Start - flank .. End + flank).
    """
    flank = float(flank_kb) * 1000.0
    by_chrom = {c: g for c, g in genes.groupby("ChrKey")}
    out = loci.copy()
    lead_in, nearest, dist, n_genes, listed = [], [], [], [], []
    for _, loc in loci.iterrows():
        g = by_chrom.get(normalize_chrom(loc["Chr"]))
        if g is None or g.empty:
            lead_in.append(""); nearest.append(""); dist.append(np.nan)
            n_genes.append(0); listed.append("")
            continue
        lead = float(loc["LeadPos"])
        d = np.where(lead < g["Start"], g["Start"] - lead,
                     np.where(lead > g["End"], lead - g["End"], 0.0))
        inside = g[d == 0]
        lead_in.append(";".join(inside["GeneName"].astype(str)))
        j = int(np.argmin(d))
        nearest.append(str(g.iloc[j]["GeneName"]))
        dist.append(int(d[j]))
        ov = g[(g["End"] >= loc["Start"] - flank) & (g["Start"] <= loc["End"] + flank)]
        n_genes.append(len(ov))
        names = list(ov["GeneName"].astype(str))
        listed.append(";".join(names[:max_genes_listed]) + (";..." if len(names) > max_genes_listed else ""))
    out["LeadInGene"] = lead_in
    out["NearestGene"] = nearest
    out["NearestGeneDistance"] = dist
    out["NGenes"] = n_genes
    out["Genes"] = listed
    return out


def locus_genes_long(loci: pd.DataFrame, genes: pd.DataFrame, flank_kb: float = 10.0) -> pd.DataFrame:
    """One row per (locus, gene) with the gene coordinates and distance to the lead."""
    flank = float(flank_kb) * 1000.0
    by_chrom = {c: g for c, g in genes.groupby("ChrKey")}
    rows = []
    for _, loc in loci.iterrows():
        g = by_chrom.get(normalize_chrom(loc["Chr"]))
        if g is None:
            continue
        ov = g[(g["End"] >= loc["Start"] - flank) & (g["Start"] <= loc["End"] + flank)]
        lead = float(loc["LeadPos"])
        for _, gene in ov.iterrows():
            d = 0 if gene["Start"] <= lead <= gene["End"] else int(
                min(abs(gene["Start"] - lead), abs(gene["End"] - lead)))
            rows.append({"Locus": loc["Locus"], "LeadSNP": loc["LeadSNP"],
                         "GeneID": gene["GeneID"], "GeneName": gene["GeneName"],
                         "Chr": gene["Chr"], "Start": int(gene["Start"]), "End": int(gene["End"]),
                         "Strand": gene["Strand"], "DistanceToLead": d})
    return pd.DataFrame(rows, columns=["Locus", "LeadSNP", "GeneID", "GeneName", "Chr",
                                       "Start", "End", "Strand", "DistanceToLead"])


def find_peaks(
    results: pd.DataFrame,
    out_prefix: str,
    bed_prefix: Optional[str] = None,
    gtf: Optional[str] = None,
    p1: Optional[float] = None,
    p2: float = 0.01,
    r2: float = 0.2,
    window_kb: float = 250.0,
    flank_kb: float = 10.0,
    log: LogFn = None,
) -> Dict[str, Optional[str]]:
    """Clump, annotate and write ``<prefix>_loci.csv`` (+ ``_locus_genes.csv``)."""
    ld = BedLD(bed_prefix) if bed_prefix else None
    loci = clump(results, p1=p1, p2=p2, r2=r2, window_kb=window_kb, ld=ld, log=log)
    genes_path = None
    if gtf:
        genes = load_genes(gtf)
        loci = annotate_loci(loci, genes, flank_kb=flank_kb)
        long = locus_genes_long(loci, genes, flank_kb=flank_kb)
        genes_path = f"{out_prefix}_locus_genes.csv"
        long.to_csv(genes_path, index=False)
    loci_path = f"{out_prefix}_loci.csv"
    loci.to_csv(loci_path, index=False)
    return {"loci_csv": loci_path, "locus_genes_csv": genes_path, "n_loci": int(len(loci))}