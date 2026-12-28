"""GWAS page of the graphical interface, driven headless (no window).

Builds the real pages, selects files the way the file dialogs do, and runs
GWAS through the same handler as the Run GWAS button.
"""


import numpy as np
import pytest

try:
    import dearpygui.dearpygui as dpg
except ImportError as exc:  # not installed, or no display libraries (e.g. libX11 in a container)
    pytest.skip(f"dearpygui unavailable: {exc}", allow_module_level=True)

from pysnptools.snpreader import Bed, SnpData  # noqa: E402


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """150 samples, 900 SNPs on 3 chromosomes, causal SNP chr1:120000, a GTF."""
    work = tmp_path_factory.mktemp("gui")
    rng = np.random.default_rng(3)
    n, m = 150, 900
    G = rng.binomial(2, rng.uniform(0.15, 0.5, m), (n, m)).astype(float)
    chrom = np.repeat([1, 2, 3], m // 3)
    pos = np.tile(np.arange(1, m // 3 + 1) * 1000, 3)
    sid = np.array([f"chr{c}:{p}" for c, p in zip(chrom, pos)])
    iid = np.array([[f"S{i:03d}", f"S{i:03d}"] for i in range(n)])
    Bed.write(str(work / "geno"),
              SnpData(iid=iid, sid=sid, val=G,
                      pos=np.column_stack([chrom, np.zeros(m), pos]).astype(float)),
              count_A1=False, _require_float32_64=False)
    causal = 119  # chr1:120000
    y = 1.2 * (G[:, causal] - G[:, causal].mean()) + rng.normal(size=n)
    (work / "pheno.txt").write_text(
        "".join(f"{a} {b} {v:.6f}\n" for (a, b), v in zip(iid, y)))
    (work / "genes.gtf").write_text(
        '1\tsim\tgene\t119500\t121000\t.\t+\t.\tgene_id "GENE_CAUSAL";\n'
        '2\tsim\tgene\t50000\t51000\t.\t+\t.\tgene_id "GENE_OTHER";\n')
    return work


@pytest.fixture
def app(data, monkeypatch):
    from plantvarfilter.main_ui import GWASApp

    def selection(path):
        return {"current_path": str(path.parent), "selections": {path.name: str(path)}}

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
        gui.bed_app_data = selection(data / "geno.bed")
        gui.pheno_app_data = selection(data / "pheno.txt")
        gui.gtf_app_data = selection(data / "genes.gtf")
        yield gui
    finally:
        dpg.destroy_context()


def _choose(algorithm):
    from plantvarfilter.ui.ui_pages import _on_gwas_algorithm_changed

    dpg.set_value("gwas_algorithm_combo", algorithm)
    _on_gwas_algorithm_changed("gwas_algorithm_combo", algorithm)


def test_algorithm_change_sets_pcs_and_farmcpu_options(app):
    _choose("FarmCPU")
    assert dpg.get_value("gwas_n_pcs") == 3
    assert dpg.get_item_configuration("gwas_farmcpu_iter")["show"] is True

    _choose("FaST-LMM")
    assert dpg.get_value("gwas_n_pcs") == 0
    assert dpg.get_item_configuration("gwas_farmcpu_iter")["show"] is False


@pytest.mark.parametrize("algorithm", ["FaST-LMM", "FarmCPU"])
def test_run_gwas_finds_causal_locus_and_gene(app, data, algorithm):
    _choose(algorithm)
    app.run_gwas()

    assert f"GWAS completed: {algorithm}" in app.logs, app.logs[-5:]
    assert not any(line.startswith("GWAS failed") for line in app.logs)

    import pandas as pd

    loci = pd.read_csv(app._gwas_loci_csv)
    top = loci.sort_values("LeadP").iloc[0]
    assert top["LeadSNP"].startswith("chr1:120000")
    assert top["LeadInGene"] == "GENE_CAUSAL"

    if algorithm == "FarmCPU":
        assert any(line.startswith("[PCA] 3 PCs added") for line in app.logs)


def test_loci_can_be_switched_off(app):
    _choose("FaST-LMM")
    dpg.set_value("gwas_peaks_enable", False)
    app.run_gwas()
    assert "GWAS completed: FaST-LMM" in app.logs
    assert app._gwas_loci_csv is None