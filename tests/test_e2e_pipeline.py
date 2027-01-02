"""End-to-end test of the Compute Engine workflow, reads to GWAS.

A small simulated population (examples/e2e/make_data.py) goes through every
step: reference indexing, FASTQ QC, alignment, BAM processing, variant
calling, filtering, PLINK conversion, GWAS, genomic prediction and gene
annotation. The test checks the results against the simulated truth.

Skipped when the external tools (bowtie2, samtools, bcftools, PLINK) are
not installed.
"""

import json
import runpy
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest

from plantvarfilter.core.samples import (
    SampleSheetError,
    discover_fastq_samples,
    read_samples_file,
)
from plantvarfilter.core.tools import ToolValidationError, resolve_tool_info

ROOT = Path(__file__).resolve().parents[1]
MAKE_DATA = ROOT / "examples" / "e2e" / "make_data.py"
N_SAMPLES = 30

TOOLS = ("bowtie2", "bowtie2-build", "samtools", "bcftools", "bgzip", "tabix", "plink", "plink2")


def _missing_tools():
    missing = []
    for name in TOOLS:
        try:
            found = resolve_tool_info(name)
        except ToolValidationError:
            found = None
        if found is None:  # resolve_tool_info returns None when a tool is absent
            missing.append(name)
    return missing


# --------------------------------------------------------------------------
# Sample discovery (no external tools needed)
# --------------------------------------------------------------------------

def _touch(path: Path, text: str = "@r\nA\n+\nI\n") -> Path:
    path.write_text(text)
    return path


def test_discover_pairs_by_mate_token(tmp_path):
    for name in ("A_R1.fastq.gz", "A_R2.fastq.gz", "B_1.fq", "B_2.fq",
                 "C_L001_R1_001.fastq.gz", "C_L001_R2_001.fastq.gz", "D.fastq"):
        _touch(tmp_path / name)
    samples = {s.name: s for s in discover_fastq_samples(tmp_path)}
    assert sorted(samples) == ["A", "B", "C_L001", "D"]
    assert samples["A"].reads2.endswith("A_R2.fastq.gz")
    assert samples["B"].reads2.endswith("B_2.fq")
    assert samples["D"].reads2 is None


def test_discover_rejects_mate2_without_mate1(tmp_path):
    _touch(tmp_path / "A_R2.fastq")
    with pytest.raises(SampleSheetError, match="no mate-1"):
        discover_fastq_samples(tmp_path)


def test_discover_long_reads_one_sample_per_file(tmp_path):
    _touch(tmp_path / "plant_1.fastq")
    _touch(tmp_path / "plant_2.fastq")
    samples = discover_fastq_samples(tmp_path, long_reads=True)
    assert [s.name for s in samples] == ["plant_1", "plant_2"]
    assert all(s.reads2 is None for s in samples)


def test_samples_file_relative_paths_and_errors(tmp_path):
    (tmp_path / "reads").mkdir()
    _touch(tmp_path / "reads" / "x1.fq")
    _touch(tmp_path / "reads" / "x2.fq")
    sheet = tmp_path / "samples.tsv"
    sheet.write_text("sample\treads1\treads2\nX\treads/x1.fq\treads/x2.fq\n")
    (sample,) = read_samples_file(sheet)
    assert sample.name == "X" and Path(sample.reads2).name == "x2.fq"

    sheet.write_text("sample,reads1\nX,reads/x1.fq\nX,reads/x2.fq\n")
    with pytest.raises(SampleSheetError, match="Duplicate"):
        read_samples_file(sheet)

    sheet.write_text("sample\treads1\nX\treads/missing.fq\n")
    with pytest.raises(SampleSheetError, match="not found"):
        read_samples_file(sheet)


# --------------------------------------------------------------------------
# Full workflow on simulated reads
# --------------------------------------------------------------------------

CONFIG = """
project: {{name: e2e_test, version: 1.0}}
input:
  reference_fasta: data/reference/genome.fa
  {reads_key}: {reads_value}
  phenotype_file: data/pheno.txt
  gff_file: data/genes.gtf
output: {{dir: results}}
compute: {{threads: 2, memory: 4G}}
steps:
  reference_indexing: true
  fastq_qc: true
  alignment: true
  bam_processing: true
  variant_calling: true
  bcftools_processing: true
  vcf_to_plink: true
  gwas: true
  genomic_prediction: true
  annotation: true
fastq_qc: {{use_fastqc_if_available: false}}
gwas: {{method: FaST-LMM}}
"""


@pytest.fixture(scope="module")
def e2e_run(tmp_path_factory):
    missing = _missing_tools()
    if missing:
        pytest.skip(f"external tools not installed: {', '.join(missing)}")

    work = tmp_path_factory.mktemp("e2e")
    make_data = runpy.run_path(str(MAKE_DATA))
    info = make_data["simulate"](
        work / "data", n_samples=N_SAMPLES, seed=5, chrom_length=20_000, coverage=6,
    )

    # The sample sheet route is used here; fastq_dir discovery is unit-tested above.
    (work / "config.yaml").write_text(
        CONFIG.format(reads_key="samples_file", reads_value="data/samples.tsv")
    )
    proc = subprocess.run(
        [sys.executable, "-m", "plantvarfilter.compute.compute_cli", "run",
         "--config", "config.yaml"],
        cwd=work, capture_output=True, text=True, timeout=1800,
    )
    return work, info, proc


def test_every_step_succeeds(e2e_run):
    _, _, proc = e2e_run
    assert proc.returncode == 0, proc.stdout[-4000:] + proc.stderr[-4000:]
    assert "Failed steps     : 0" in proc.stdout
    assert "Successful steps : 10" in proc.stdout


def test_vcf_has_every_sample_and_every_simulated_snp(e2e_run):
    work, info, proc = e2e_run
    assert proc.returncode == 0
    bcftools = resolve_tool_info("bcftools").path
    vcf = work / "results" / "variants" / "filtered_variants.vcf.gz"
    names = subprocess.run([bcftools, "query", "-l", str(vcf)],
                           capture_output=True, text=True, check=True).stdout.split()
    assert names == info["samples"]

    bim = pd.read_csv(work / "results" / "plink" / "genotypes.bim", sep=r"\s+", header=None)
    called = {(f"chr{int(c)}", int(p)) for c, p in zip(bim[0], bim[3])}
    assert set(info["snps"]) <= called


def test_causal_snp_ranks_first(e2e_run):
    work, info, proc = e2e_run
    assert proc.returncode == 0
    gwas = pd.read_csv(work / "results" / "gwas" / "gwas_results.csv")
    top = gwas.sort_values("PValue").iloc[0]
    chrom, pos = info["causal"].split(":")
    assert (f"chr{int(float(top['Chr']))}", int(top["ChrPos"])) == (chrom, int(pos))
    assert top["PValue"] < 1e-6


def test_prediction_and_annotation_outputs(e2e_run):
    work, _, proc = e2e_run
    assert proc.returncode == 0
    results = work / "results"

    metrics = json.loads((results / "prediction" / "model_metrics.json").read_text())
    assert metrics["algorithm"] == "GBLUP"
    predictions = pd.read_csv(results / "prediction" / "genomic_prediction_results.csv")
    assert len(predictions) == N_SAMPLES
    assert predictions["Mean_Predicted_Value"].notna().all()

    annotated = pd.read_csv(results / "annotation" / "gwas_annotated_annotated.csv")
    assert len(annotated) > 0
    top = annotated.sort_values("PValue").iloc[0]
    assert top["NearestGene"] == "GENE_CAUSAL"
    assert top["DistanceToGene"] == 0

    summary = pd.read_csv(results / "fastq_qc" / "fastq_qc_summary.tsv", sep="\t")
    assert len(summary) == N_SAMPLES