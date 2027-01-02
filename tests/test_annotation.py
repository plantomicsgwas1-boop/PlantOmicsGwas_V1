"""Nearest-gene annotation of GWAS tables (Annotator and the annotate command).

GWAS tables read back from CSV store numeric chromosomes as floats (1.0),
while annotation files name them chr1, Chr01 or 1. Every form must match.
"""

import json
import subprocess
import sys

import pandas as pd
import pytest

from plantvarfilter.annotation_utils import Annotator

GTF = (
    'chr1\tsim\tgene\t29500\t30800\t.\t+\t.\tgene_id "G_CAUSAL"; gene_name "GENE_CAUSAL";\n'
    'chr1\tsim\tgene\t10000\t11000\t.\t+\t.\tgene_id "G_A"; gene_name "GENE_A";\n'
    'chr2\tsim\tgene\t40000\t41500\t.\t+\t.\tgene_id "G_B"; gene_name "GENE_B";\n'
)
GFF = (
    "##gff-version 3\n"
    "Chr01\tsim\tgene\t29500\t30800\t.\t+\t.\tID=G_CAUSAL;Name=GENE_CAUSAL\n"
    "Chr02\tsim\tgene\t40000\t41500\t.\t+\t.\tID=G_B;Name=GENE_B\n"
)


def _gwas_csv(tmp_path, chroms):
    """A GWAS table written and read back the way the pipeline does it."""
    df = pd.DataFrame({
        "SNP": ["s1", "s2", "s3"],
        "Chr": chroms,
        "ChrPos": [30000, 4021, 90000],
        "PValue": [1e-20, 1e-3, 0.5],
    })
    path = tmp_path / "gwas.csv"
    df.to_csv(path, index=False)
    return path


def _annotate(tmp_path, annot_text, annot_name, chroms, window_kb=50):
    annot = tmp_path / annot_name
    annot.write_text(annot_text)
    ann = Annotator()
    ann.load_gtf_or_gff(str(annot))
    ann.build_index()
    df = pd.read_csv(_gwas_csv(tmp_path, chroms))
    return ann.annotate_gwas(df, window_kb=window_kb).set_index("SNP")


@pytest.mark.parametrize("chroms", [[1.0, 2.0, 1.0], [1, 2, 1], ["chr1", "chr2", "chr1"], ["Chr01", "Chr02", "Chr01"]])
@pytest.mark.parametrize("annot_text,annot_name", [(GTF, "genes.gtf"), (GFF, "genes.gff3")])
def test_chromosome_names_match(tmp_path, chroms, annot_text, annot_name):
    out = _annotate(tmp_path, annot_text, annot_name, chroms)
    assert out.loc["s1", "NearestGene"] == "GENE_CAUSAL"
    assert out.loc["s1", "DistanceToGene"] == 0
    assert bool(out.loc["s1", "InWindow"])
    assert out.loc["s2", "NearestGene"] == "GENE_B"
    assert out.loc["s2", "DistanceToGene"] == 40000 - 4021


def test_window_limits_in_window_flag(tmp_path):
    out = _annotate(tmp_path, GTF, "genes.gtf", [1.0, 2.0, 1.0], window_kb=10)
    assert bool(out.loc["s1", "InWindow"])
    assert not bool(out.loc["s2", "InWindow"])        # 35,979 bp away
    assert out.loc["s3", "NearestGene"] == "GENE_CAUSAL"
    assert not bool(out.loc["s3", "InWindow"])        # 59,200 bp away


def test_pansn_names_are_kept_whole(tmp_path):
    text = 'VHP#1#chr01\tsim\tgene\t29500\t30800\t.\t+\t.\tgene_id "G1"; gene_name "G1";\n'
    out = _annotate(tmp_path, text, "genes.gtf", ["VHP#1#chr01", "VHP#1#chr02", "VHP#1#chr01"])
    assert out.loc["s1", "NearestGene"] == "G1"
    assert out.loc["s2", "NearestGene"] == ""          # no gene on that chromosome


def test_annotate_command(tmp_path):
    gwas = _gwas_csv(tmp_path, [1.0, 2.0, 1.0])
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(GTF)
    proc = subprocess.run(
        [sys.executable, "-m", "plantvarfilter.cli", "annotate", "--gwas-csv", str(gwas),
         "--gtf", str(gtf), "--out", str(tmp_path / "ann.csv")],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, proc.stderr
    written = json.loads(proc.stdout[proc.stdout.index("{"):proc.stdout.rindex("}") + 1])["annotated_csv"]
    out = pd.read_csv(written).set_index("SNP")
    assert out.loc["s1", "NearestGene"] == "GENE_CAUSAL"
