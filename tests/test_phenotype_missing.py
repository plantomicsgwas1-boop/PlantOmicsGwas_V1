"""Missing phenotype values: empty cells, NA, nan and -9 are missing for every method."""

import numpy as np
import pandas as pd
import pytest

from conftest import run_cli
from plantvarfilter.gwas_pipeline import GWAS, clean_phenotype_file

N_MISSING = 6
MISSING_CODES = ["NA", "-9", "", "nan"]


def _write_pheno(dataset, path, code, header=True, sep="\t"):
    """Copy the test phenotype, with the first N_MISSING values written as `code`."""
    df = pd.read_csv(dataset["pheno"], sep="\t", header=None, names=["FID", "IID", "y"])
    values = df["y"].map(lambda v: f"{v:.6f}").astype(object)
    values.iloc[:N_MISSING] = code
    df["y"] = values
    df.to_csv(path, sep=sep, index=False, header=header)
    return str(path), df["IID"].iloc[:N_MISSING].tolist()


@pytest.mark.parametrize("code", MISSING_CODES)
def test_normalize_reads_every_missing_code_as_missing(dataset, tmp_path, code):
    path, missing_ids = _write_pheno(dataset, tmp_path / "p.txt", code)
    table = GWAS._normalize_pheno_table(path)
    assert table.shape == (120, 3)
    assert table.loc[table["IID"].isin(missing_ids), "y"].isna().all()
    assert table["y"].notna().sum() == 120 - N_MISSING


def test_headerless_plink_file_keeps_first_row(dataset, tmp_path):
    path, missing_ids = _write_pheno(dataset, tmp_path / "p.txt", "-9", header=False, sep=" ")
    table = GWAS._normalize_pheno_table(path)
    assert len(table) == 120
    assert table.loc[table["IID"].isin(missing_ids), "phenotype"].isna().all()


def test_excel_phenotype(dataset, tmp_path):
    pytest.importorskip("openpyxl")
    df = pd.read_csv(dataset["pheno"], sep="\t", header=None, names=["FID", "IID", "y"])
    df.loc[: N_MISSING - 1, "y"] = np.nan
    path = tmp_path / "p.xlsx"
    df.to_excel(path, index=False)
    table = GWAS._normalize_pheno_table(str(path))
    assert table["y"].notna().sum() == 120 - N_MISSING


def test_clean_copy_writes_nan_readable_by_pysnptools(dataset, tmp_path):
    from pysnptools.snpreader import Pheno

    path, _ = _write_pheno(dataset, tmp_path / "p.txt", "NA")
    clean = clean_phenotype_file(path, str(tmp_path / "clean.tsv"))
    values = Pheno(clean).read().val.ravel()
    assert np.isnan(values).sum() == N_MISSING


@pytest.mark.parametrize("algo", ["FaST-LMM", "Linear regression"])
@pytest.mark.parametrize("code", ["NA", "-9", ""])
def test_gwas_runs_and_finds_causal_snp_with_missing_values(dataset, tmp_path, algo, code):
    path, _ = _write_pheno(dataset, tmp_path / "p.txt", code)
    out = tmp_path / "out"
    rc = run_cli("gwas", "--bed", dataset["prefix"], "--pheno", path,
                 "--algo", algo, "--out", out, "--no-plots", "--quiet")
    assert rc == 0
    res = pd.read_csv(out / "gwas_results.csv").sort_values("PValue")
    assert res.iloc[0]["SNP"] == dataset["causal_snp"]
    used = pd.read_csv(out / "phenotype_used.tsv", sep="\t")
    assert used["y"].isna().sum() == N_MISSING


@pytest.mark.parametrize("code", ["NA", "-9"])
def test_prediction_excludes_missing_values(dataset, tmp_path, code):
    path, _ = _write_pheno(dataset, tmp_path / "p.txt", code)
    out = tmp_path / "gp"
    rc = run_cli("predict", "--bed", dataset["prefix"], "--pheno", path,
                 "--model", "GBLUP", "--out", out, "--no-plots", "--quiet")
    assert rc == 0
    preds = pd.read_csv(out / "gp_predictions.csv")
    assert len(preds) == 120 - N_MISSING