"""Loci from GWAS hits (LD clumping) and candidate genes."""

import json
import shutil
import subprocess

import numpy as np
import pandas as pd
import pytest

from conftest import run_cli
from plantvarfilter.peaks import (
    BedLD, annotate_loci, clump, load_genes, locus_genes_long, normalize_chrom)


@pytest.fixture(scope="module")
def ld_data(tmp_path_factory):
    """Two chromosomes; LD blocks of 10 markers 10 kb apart; two causal blocks."""
    from pysnptools.snpreader import Bed, SnpData
    rng = np.random.default_rng(4)
    n, blocks = 300, 60
    cols, chrom, pos = [], [], []
    for b in range(blocks):
        h = rng.binomial(1, rng.uniform(.2, .8), n)
        for k in range(10):
            flip = rng.random(n) < 0.05
            cols.append(2.0 * np.where(flip, 1 - h, h))
            chrom.append(1 + b // 30)
            pos.append((b % 30) * 500_000 + k * 10_000 + 1)
    G = np.column_stack(cols)
    m = G.shape[1]
    sid = np.array([f"m{j}" for j in range(m)])
    root = tmp_path_factory.mktemp("ld")
    prefix = str(root / "ld")
    Bed.write(prefix, SnpData(iid=np.array([[f"F{i}", f"I{i}"] for i in range(n)]), sid=sid,
                              val=G, pos=np.column_stack([chrom, np.zeros(m), pos]).astype(float)),
              count_A1=False, _require_float32_64=False)
    y = 0.6 * G[:, 55] + 0.6 * G[:, 405] + rng.normal(size=n)
    Gc = G - G.mean(0)
    beta = Gc.T @ (y - y.mean()) / (Gc * Gc).sum(0)
    r = (y - y.mean())[:, None] - Gc * beta
    se = np.sqrt((r * r).sum(0) / (n - 2) / (Gc * Gc).sum(0))
    from scipy.stats import t
    p = 2 * t.sf(np.abs(beta / se), n - 2)
    res = pd.DataFrame({"SNP": sid, "Chr": [f"Chr{c}" for c in chrom], "ChrPos": pos, "PValue": p})
    return {"prefix": prefix, "res": res, "root": root}


def test_normalize_chrom():
    assert normalize_chrom("Chr05") == normalize_chrom("chr5") == normalize_chrom(5) == "5"
    assert normalize_chrom(5.0) == normalize_chrom("1.0".replace("1", "5")) == "5"
    assert normalize_chrom("ChrC") == "c" and normalize_chrom("scaffold_1") == "scaffold_1"


def test_ld_clumping_gives_one_locus_per_causal_block(ld_data):
    loci = clump(ld_data["res"], ld=BedLD(ld_data["prefix"]))
    assert len(loci) == 2
    assert set(loci["LeadSNP"]) <= {f"m{j}" for j in list(range(50, 60)) + list(range(400, 410))}
    for _, loc in loci.iterrows():
        members = loc["Members"].split(";")
        block = int(loc["LeadSNP"][1:]) // 10
        assert {int(s[1:]) // 10 for s in members} == {block}
        assert loc["Start"] <= loc["LeadPos"] <= loc["End"]


def test_distance_only_clumping_and_defaults(ld_data):
    loci = clump(ld_data["res"], window_kb=50)  # no genotypes
    assert len(loci) == 2
    with pytest.raises(ValueError, match="p2"):
        clump(ld_data["res"], p1=0.05, p2=0.01)


def _plink19():
    """Path of PLINK 1.9 on PATH, or None (other programs are also called plink)."""
    exe = shutil.which("plink")
    if exe is None:
        return None
    try:
        out = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=10)
    except Exception:
        return None
    return exe if "PLINK v1.9" in (out.stdout + out.stderr) else None


@pytest.mark.skipif(_plink19() is None, reason="PLINK 1.9 not on PATH")
def test_matches_plink_clump(ld_data):
    root = ld_data["root"]
    res = ld_data["res"]
    p1 = 0.05 / len(res)
    res[["SNP", "PValue"]].rename(columns={"PValue": "P"}).to_csv(root / "a.txt", sep="\t", index=False)
    subprocess.run(["sed", "-i", r"s/\.0\t/\t/", ld_data["prefix"] + ".bim"], check=True)
    subprocess.run([_plink19(), "--bfile", ld_data["prefix"], "--clump", str(root / "a.txt"),
                    "--clump-p1", str(p1), "--clump-p2", "0.01", "--clump-r2", "0.2",
                    "--clump-kb", "250", "--allow-no-sex", "--out", str(root / "pl")],
                   check=True, capture_output=True)
    pl = pd.read_csv(root / "pl.clumped", sep=r"\s+")
    ours = clump(res, p1=p1, ld=BedLD(ld_data["prefix"]))
    assert set(pl["SNP"]) == set(ours["LeadSNP"])
    for r in pl.itertuples():
        mem = {r.SNP} | ({x.replace("(1)", "") for x in r.SP2.split(",")} if r.SP2 != "NONE" else set())
        assert mem == set(ours.set_index("LeadSNP").loc[r.SNP, "Members"].split(";"))


GFF = """##gff-version 3
Chr1\tsrc\tgene\t540000\t560000\t.\t+\t.\tID=AT1G01000;Name=CAUSAL1
Chr1\tsrc\tgene\t600000\t610000\t.\t-\t.\tID=AT1G02000;Name=NEARBY1
Chr1\tsrc\tgene\t2000000\t2001000\t.\t+\t.\tID=AT1G09000;Name=FAR1
Chr2\tsrc\tgene\t5000000\t5003000\t.\t+\t.\tID=AT2G01000;Name=GENE2
"""
GTF_TX_ONLY = (
    'chr2\tsrc\ttranscript\t5000000\t5002000\t.\t+\t.\tgene_id "AT2G01000"; transcript_id "t1";\n'
    'chr2\tsrc\ttranscript\t5001000\t5003000\t.\t+\t.\tgene_id "AT2G01000"; transcript_id "t2";\n'
)


def test_load_genes_gff_and_transcript_only_gtf(tmp_path):
    (tmp_path / "a.gff3").write_text(GFF)
    g = load_genes(str(tmp_path / "a.gff3"))
    assert list(g["GeneName"]) == ["CAUSAL1", "NEARBY1", "FAR1", "GENE2"]
    (tmp_path / "b.gtf").write_text(GTF_TX_ONLY)
    t = load_genes(str(tmp_path / "b.gtf"))
    assert len(t) == 1 and t.iloc[0]["Start"] == 5000000 and t.iloc[0]["End"] == 5003000


def test_annotate_loci(tmp_path):
    (tmp_path / "a.gff3").write_text(GFF)
    genes = load_genes(str(tmp_path / "a.gff3"))
    loci = pd.DataFrame({"Locus": ["L1", "L2"], "LeadSNP": ["a", "b"], "Chr": ["1", "chr2"],
                         "LeadPos": [550001, 4990000], "LeadP": [1e-9, 1e-7], "NSNPs": [5, 1],
                         "Start": [530000, 4990000], "End": [595000, 4990000], "Members": ["a", "b"]})
    ann = annotate_loci(loci, genes, flank_kb=10).set_index("Locus")
    assert ann.loc["L1", "LeadInGene"] == "CAUSAL1"
    assert ann.loc["L1", "NearestGeneDistance"] == 0
    assert ann.loc["L1", "Genes"] == "CAUSAL1;NEARBY1"  # NEARBY1 within the 10-kb flank
    assert ann.loc["L2", "LeadInGene"] == ""
    assert ann.loc["L2", "NearestGene"] == "GENE2"
    assert ann.loc["L2", "NearestGeneDistance"] == 10000
    long = locus_genes_long(loci, genes, flank_kb=10)
    assert set(long.loc[long["Locus"] == "L1", "GeneName"]) == {"CAUSAL1", "NEARBY1"}


def test_gwas_with_gtf_writes_loci(dataset, tmp_path, capsys):
    gff = tmp_path / "toy.gff3"
    # causal SNP chr1:38000 lies inside GENE_C
    gff.write_text("chr1\tsrc\tgene\t37500\t38500\t.\t+\t.\tID=G1;Name=GENE_C\n"
                   "chr1\tsrc\tgene\t60000\t61000\t.\t+\t.\tID=G2;Name=GENE_D\n")
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", dataset["pheno"],
                 "--algo", "Linear regression", "--out", out, "--gtf", gff, "--no-plots")
    assert rc == 0
    text = capsys.readouterr().out
    payload = json.JSONDecoder().raw_decode(text[text.index("{"):])[0]
    assert payload["peaks"]["n_loci"] >= 1
    loci = pd.read_csv(out / "gwas_loci.csv")
    top = loci.iloc[0]
    assert top["LeadSNP"] == dataset["causal_snp"]
    assert top["LeadInGene"] == "GENE_C"
    assert (out / "gwas_locus_genes.csv").is_file()


def test_peaks_subcommand(ld_data, tmp_path):
    csv = tmp_path / "res.csv"
    ld_data["res"].to_csv(csv, index=False)
    rc = run_cli("peaks", "--gwas-csv", csv, "--bed", ld_data["prefix"],
                 "--out", tmp_path / "x", "--quiet")
    assert rc == 0
    assert len(pd.read_csv(tmp_path / "x_loci.csv")) == 2