"""FASTQ QC and Alignment pages with many samples, driven headless."""

import runpy
import subprocess
from pathlib import Path

import pytest

try:
    import dearpygui.dearpygui as dpg
except ImportError as exc:  # not installed, or no display libraries (e.g. in a container)
    pytest.skip(f"dearpygui unavailable: {exc}", allow_module_level=True)

from plantvarfilter.core.tools import ToolValidationError, resolve_tool_info

ROOT = Path(__file__).resolve().parents[1]


def _tool(name):
    try:
        found = resolve_tool_info(name)
    except ToolValidationError:
        found = None
    return found.path if found else None


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    work = tmp_path_factory.mktemp("guisamples")
    make = runpy.run_path(str(ROOT / "examples" / "e2e" / "make_data.py"))
    make["simulate"](work / "data", n_samples=4, seed=2, chrom_length=8_000, coverage=3)
    return work / "data"


@pytest.fixture
def app(monkeypatch):
    from plantvarfilter.main_ui import GWASApp

    gui = GWASApp()
    gui.logs = []
    original = gui.add_log

    def add_log(message, *args, **kwargs):
        gui.logs.append(str(message))
        return original(message, *args, **kwargs)

    monkeypatch.setattr(gui, "add_log", add_log)
    dpg.create_context()
    try:
        gui.setup_gui()
        yield gui
    finally:
        dpg.destroy_context()


def test_check_samples_lists_folder(app, data):
    from plantvarfilter.ui.ui_pages import _show_detected_samples

    dpg.set_value("fq_mode", "Folder of samples")
    dpg.set_value("input_fq_dir", str(data / "fastq"))
    _show_detected_samples(app, "fq")
    assert dpg.get_value("fq_samples_status").startswith("Detected 4 samples (4 paired)")


def test_fastq_qc_every_sample(app, data, tmp_path):
    from plantvarfilter.ui.ui_pages import _on_run_fastq_qc

    dpg.set_value("fq_mode", "Samples table")
    dpg.set_value("input_fq_sheet", str(data / "samples.tsv"))
    dpg.set_value("input_fq_out", str(tmp_path))
    dpg.set_value("fq_use_fastqc", False)
    _on_run_fastq_qc(app)

    summary = tmp_path / "fastq_qc" / "fastq_qc_summary.tsv"
    assert summary.is_file(), app.logs[-5:]
    rows = summary.read_text().strip().splitlines()
    assert [r.split("\t")[0] for r in rows[1:]] == ["S01", "S02", "S03", "S04"]


@pytest.mark.skipif(not (_tool("bowtie2") and _tool("bowtie2-build") and _tool("samtools")),
                    reason="bowtie2/samtools not installed")
def test_alignment_every_sample_with_read_groups(app, data, tmp_path):
    from plantvarfilter.ui.ui_pages import _on_run_alignment

    fasta = data / "reference" / "genome.fa"
    subprocess.run([_tool("bowtie2-build"), "-q", str(fasta), str(fasta.with_suffix(""))], check=True)

    dpg.set_value("aln_mode", "Folder of samples")
    dpg.set_value("input_aln_dir", str(data / "fastq"))
    dpg.set_value("input_aln_reference", str(fasta))
    dpg.set_value("input_aln_out", str(tmp_path / "aln"))
    dpg.set_value("aln_threads", 2)
    _on_run_alignment(app)

    assert (tmp_path / "aln" / "bams.list").is_file(), "\n".join(app.logs[-6:])
    bams = (tmp_path / "aln" / "bams.list").read_text().split()
    assert len(bams) == 4, "\n".join(app.logs[-6:])
    header = subprocess.run([_tool("samtools"), "view", "-H", bams[1]],
                            capture_output=True, text=True, check=True).stdout
    assert "SM:S02" in header


def test_fastq_qc_one_sample(app, data, tmp_path):
    from plantvarfilter.ui.ui_pages import _on_run_fastq_qc

    dpg.set_value("fq_mode", "One sample")
    dpg.set_value("input_fq_r1", str(data / "fastq" / "S01_R1.fastq.gz"))
    dpg.set_value("input_fq_r2", str(data / "fastq" / "S01_R2.fastq.gz"))
    dpg.set_value("input_fq_out", str(tmp_path))
    dpg.set_value("fq_use_fastqc", False)
    _on_run_fastq_qc(app)
    assert "[FQ-QC] QC run completed successfully." in app.logs, "\n".join(app.logs[-6:])


@pytest.mark.skipif(not (_tool("bowtie2") and _tool("bowtie2-build") and _tool("samtools")),
                    reason="bowtie2/samtools not installed")
def test_alignment_one_sample(app, data, tmp_path):
    from plantvarfilter.ui.ui_pages import _on_run_alignment

    fasta = data / "reference" / "genome.fa"
    subprocess.run([_tool("bowtie2-build"), "-q", str(fasta), str(fasta.with_suffix(""))], check=True)
    dpg.set_value("aln_mode", "One sample")
    dpg.set_value("input_aln_reference", str(fasta))
    dpg.set_value("input_aln_r1", str(data / "fastq" / "S01_R1.fastq.gz"))
    dpg.set_value("input_aln_r2", str(data / "fastq" / "S01_R2.fastq.gz"))
    dpg.set_value("input_aln_out", str(tmp_path))
    _on_run_alignment(app)
    assert "[ALN] Alignment finished." in app.logs, "\n".join(app.logs[-6:])