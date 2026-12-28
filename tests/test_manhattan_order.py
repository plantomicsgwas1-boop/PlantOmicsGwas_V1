"""Manhattan plot input: rows in genome order, chromosomes in natural order.

geneview offsets each chromosome by the position of its LAST row, so results
sorted by p-value (as FaST-LMM returns them) used to overlap chromosomes and
push the strongest hit off the plot.
"""

import numpy as np
import pandas as pd

from plantvarfilter.gwas_pipeline import GWAS


def test_plot_data_is_sorted_by_chromosome_then_position(tmp_path, monkeypatch):
    import geneview as gv

    captured = {}

    def fake_manhattanplot(data, **kwargs):
        captured["data"] = data.copy()
        return kwargs.get("ax")

    monkeypatch.setattr(gv, "manhattanplot", fake_manhattanplot)

    rng = np.random.default_rng(0)
    chrom = np.repeat([10.0, 2.0, 1.0], 50)          # floats, as FaST-LMM writes them
    pos = rng.permutation(np.tile(np.arange(1, 51) * 1000, 3))
    p = rng.uniform(size=150)
    p[7] = 1e-20
    df = pd.DataFrame({"SNP": [f"s{i}" for i in range(150)], "Chr": chrom,
                       "ChrPos": pos, "PValue": p}).sort_values("PValue")

    GWAS().plot_gwas(df, None, "FaST-LMM", str(tmp_path / "m.png"), str(tmp_path / "q.png"), {})

    data = captured["data"]
    labels = data.groupby("ChrCode", sort=False)["Chr"].first().tolist()
    assert labels == [1.0, 2.0, 10.0]                       # natural order
    assert data["ChrCode"].is_monotonic_increasing
    for _, block in data.groupby("ChrCode"):
        assert block["ChrPos"].is_monotonic_increasing
    assert len(data) == 150 and data["PValue"].min() == 1e-20