import pandas as pd

import fastlmm.association as assoc
from plantvarfilter import gwas_pipeline
from plantvarfilter.gwas_pipeline import GWAS


def _capture(monkeypatch):
    seen = {}

    def fake(test_snps, pheno, output_file_name=None, covar=None, GB_goal=None):
        seen["GB_goal"] = GB_goal
        return pd.DataFrame({"SNP": ["1:10"], "Chr": [1], "ChrPos": [10], "PValue": [0.5]})

    monkeypatch.setattr(assoc, "single_snp_linreg", fake)
    return seen


def _run(gb_goal, tmp_path):
    try:
        GWAS().run_gwas_lmm(bed_fixed=None, pheno=None, chrom_mapping={}, add_log=lambda *a, **k: None,
                            gwas_result_name=str(tmp_path / "r.csv"), algorithm="Linear regression",
                            bed_file="x.bed", cov_file=None, gb_goal=gb_goal)
    except Exception:
        pass  # only the call into fastlmm matters here


def test_linear_regression_reads_in_blocks_by_default(monkeypatch, tmp_path):
    seen = _capture(monkeypatch)
    _run(0, tmp_path)
    assert seen["GB_goal"] == gwas_pipeline.LINREG_GB_GOAL


def test_linear_regression_keeps_user_goal(monkeypatch, tmp_path):
    seen = _capture(monkeypatch)
    _run(2, tmp_path)
    assert seen["GB_goal"] == 2