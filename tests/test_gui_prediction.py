"""Genomic Prediction page, driven headless: GBLUP is the default and runs."""

import numpy as np
import pytest

try:
    import dearpygui.dearpygui as dpg
except ImportError as exc:  # not installed, or no display libraries (e.g. in a container)
    pytest.skip(f"dearpygui unavailable: {exc}", allow_module_level=True)

from pysnptools.snpreader import Bed, SnpData  # noqa: E402


@pytest.fixture(scope="module")
def data(tmp_path_factory):
    """300 samples, 600 SNPs, polygenic trait (60 QTLs, h2 = 0.7)."""
    work = tmp_path_factory.mktemp("guigp")
    rng = np.random.default_rng(4)
    n, m = 300, 600
    G = rng.binomial(2, rng.uniform(0.15, 0.5, m), (n, m)).astype(float)
    chrom = np.repeat([1, 2], m // 2)
    pos = np.tile(np.arange(1, m // 2 + 1) * 1000, 2)
    iid = np.array([[f"S{i:03d}", f"S{i:03d}"] for i in range(n)])
    Bed.write(str(work / "geno"),
              SnpData(iid=iid, sid=np.array([f"chr{c}:{p}" for c, p in zip(chrom, pos)]),
                      val=G, pos=np.column_stack([chrom, np.zeros(m), pos]).astype(float)),
              count_A1=False, _require_float32_64=False)
    beta = np.zeros(m)
    beta[rng.choice(m, 60, replace=False)] = rng.normal(size=60)
    g = (G - G.mean(0)) @ beta
    y = g / g.std() * np.sqrt(0.7) + rng.normal(size=n) * np.sqrt(0.3)
    (work / "pheno.txt").write_text("".join(f"{a} {b} {v:.6f}\n" for (a, b), v in zip(iid, y)))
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
        yield gui
    finally:
        dpg.destroy_context()


def test_gblup_is_default_and_val_is_gone(app):
    assert dpg.get_value("gp_algorithm_combo") == "GBLUP (REML)"
    items = dpg.get_item_configuration("gp_algorithm_combo")["items"]
    assert "val" not in items
    assert items[0] == "GBLUP (REML)"


def test_gblup_runs_and_predicts(app, data):
    import pandas as pd

    app.run_genomic_prediction()
    assert "Genomic prediction completed." in app.logs, "\n".join(app.logs[-6:])

    results = pd.read_csv(app.genomic_predict_name)
    oof = results.dropna(subset=["Mean_Predicted_Value"])
    r = np.corrcoef(oof["Pheno_Value"], oof["Mean_Predicted_Value"])[0, 1]
    assert r > 0.3  # polygenic trait, h2 = 0.7, 300 samples