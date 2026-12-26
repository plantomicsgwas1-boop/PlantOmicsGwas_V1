"""Unit tests for small, pure helper functions."""

import numpy as np
import pytest

from plantvarfilter.gwas_pipeline import genomic_inflation_lambda
from plantvarfilter.helpers import HELPERS


def _write_bim(path, labels, sep="\t"):
    with open(path, "w") as fh:
        for i, label in enumerate(labels):
            fh.write(sep.join([label, f"s{i}", "0", str(100 + i), "A", "G"]) + "\n")


def test_chrom_mapping_mixed_labels_do_not_collide(tmp_path):
    bim = tmp_path / "mixed.bim"
    _write_bim(bim, ["1", "1", "2", "scaffold_1", "scaffold_1", "chrUn"])
    mapping = HELPERS().replace_with_integers(str(bim))
    assert mapping == {"scaffold_1": 3.0, "chrUn": 4.0}


def test_chrom_mapping_wheat_labels_keep_file_order(tmp_path):
    bim = tmp_path / "wheat.bim"
    _write_bim(bim, ["1A", "1B", "1D", "7D"])
    mapping = HELPERS().replace_with_integers(str(bim))
    assert mapping == {"1A": 1.0, "1B": 2.0, "1D": 3.0, "7D": 4.0}


def test_chrom_mapping_space_delimited_bim(tmp_path):
    bim = tmp_path / "spaces.bim"
    _write_bim(bim, ["2", "chrUn"], sep=" ")
    assert HELPERS().replace_with_integers(str(bim)) == {"chrUn": 3.0}


def test_lambda_is_one_under_the_null():
    p = np.random.default_rng(0).uniform(size=200_000)
    assert genomic_inflation_lambda(p) == pytest.approx(1.0, abs=0.02)


def test_lambda_detects_inflation():
    from scipy.stats import chi2

    stats = 1.5 * chi2.rvs(df=1, size=50_000, random_state=1)
    assert genomic_inflation_lambda(chi2.sf(stats, df=1)) == pytest.approx(1.5, abs=0.05)


def test_lambda_ignores_invalid_values():
    assert genomic_inflation_lambda([np.nan, -1, 2, "x"]) is None