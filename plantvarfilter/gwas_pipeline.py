# gwas_pipeline.py
from __future__ import annotations

import gzip
import logging
import os
import re
import subprocess
import tempfile
import time
from bisect import bisect_left
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold

from plantvarfilter.helpers import HELPERS
from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool

plt.switch_backend("Agg")
LogFn = Optional[Callable[..., None]]


# Memory goal (GB) for the blocks of genotypes read by linear regression.
LINREG_GB_GOAL = 0.1

# FaST-LMM kinship when no matrix is supplied: "vanraden" (one genome-wide
# VanRaden 2008 matrix, default) or "loco" (FaST-LMM's standardised-genotype
# kinship with leave-one-chromosome-out; "fastlmm" is accepted as an alias).
DEFAULT_KINSHIP_METHOD = "vanraden"
KINSHIP_METHODS = ("vanraden", "loco", "fastlmm")


def normalize_kinship_method(method: Optional[str]) -> str:
    m = (method or DEFAULT_KINSHIP_METHOD).strip().lower()
    if m not in KINSHIP_METHODS:
        raise ValueError(f"Unknown kinship method {method!r}; use 'vanraden' or 'loco'.")
    return "loco" if m == "fastlmm" else m



# ----------------------------------------------------------------------
# Phenotype tables
# ----------------------------------------------------------------------

#: PLINK code for a missing phenotype value.
PLINK_MISSING_PHENOTYPE = -9
_MISSING_TOKENS = {"", "na", "nan", "n/a", "null", "none", "."}


def _is_number(text: str) -> bool:
    try:
        float(text)
        return True
    except (TypeError, ValueError):
        return False


def read_phenotype_table(path: str) -> pd.DataFrame:
    """Read a phenotype table as text columns.

    Accepts tab-, comma- or space-separated text with or without a header
    row (a PLINK file has none), or an Excel file with a header row. Missing
    values may be written as an empty cell, NA, nan or -9; they are
    converted later when the trait columns are made numeric.
    """
    ext = Path(path).suffix.lower()
    if ext in (".xlsx", ".xls"):
        df = pd.read_excel(path, dtype=str, keep_default_na=False)
        if df.empty:
            raise ValueError(f"Input table is empty: {path}")
        return df

    try:
        raw = pd.read_csv(path, sep=None, engine="python", comment="#",
                          header=None, dtype=str, keep_default_na=False)
    except Exception:
        raw = pd.read_csv(path, sep=r"\s+", engine="python", comment="#",
                          header=None, dtype=str, keep_default_na=False)
    if raw.empty:
        raise ValueError(f"Input table is empty: {path}")
    raw = raw.apply(lambda c: c.str.strip())

    first = raw.iloc[0].tolist()
    last = first[-1]
    has_header = not (_is_number(last) or last.lower() in _MISSING_TOKENS)
    if has_header:
        df = raw.iloc[1:].reset_index(drop=True)
        df.columns = [str(c) for c in first]
    else:
        df = raw.copy()
        if df.shape[1] == 2:
            df.columns = ["IID", "phenotype"]
        else:
            df.columns = ["FID", "IID"] + [
                "phenotype" if df.shape[1] == 3 else f"phenotype{k + 1}"
                for k in range(df.shape[1] - 2)
            ]
    if df.empty:
        raise ValueError(f"Phenotype table has no data rows: {path}")
    return df


def clean_phenotype_file(path: str, out_path: Optional[str] = None) -> str:
    """Write a clean copy of a phenotype table and return its path.

    The copy has a header (FID, IID, trait columns), is tab-separated, and
    writes every missing value (empty cell, NA, nan or -9) as nan, which all
    engines read as missing (pysnptools, pandas, PLINK 2). Without out_path
    the copy goes to a temporary file.
    """
    table = GWAS._normalize_pheno_table(path)
    if out_path is None:
        handle, out_path = tempfile.mkstemp(suffix=".pheno.tsv")
        os.close(handle)
    else:
        Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    table.to_csv(out_path, sep="\t", index=False, na_rep="nan",
                 float_format="%.10g")
    return str(out_path)


class GWASError(RuntimeError):
    """Raised when a GWAS operation cannot be completed safely."""


def _read_lines_with_fallback(path: str) -> List[str]:
    for enc in ("utf-8", "utf-8-sig", "cp1256", "cp1252", "latin-1"):
        try:
            with open(path, "r", encoding=enc) as handle:
                return handle.readlines()
        except UnicodeDecodeError:
            continue
    with open(path, "r", encoding="utf-8", errors="replace") as handle:
        return handle.readlines()


def _emit(log_fn: LogFn, message: str, warn: bool = False) -> None:
    if log_fn is None:
        (logging.warning if warn else logging.info)(message)
        return
    try:
        log_fn(message, warn=warn)
    except TypeError:
        log_fn(message)


def _run_command(cmd: Sequence[str], log_fn: LogFn = None, label: str = "command") -> subprocess.CompletedProcess:
    command = list(map(str, cmd))
    if not command:
        raise GWASError("Cannot execute an empty command.")
    _emit(log_fn, "$ " + " ".join(command))
    try:
        proc = subprocess.run(
            command,
            text=True,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            env=get_tool_environment(command[0]),
            check=False,
            shell=False,
        )
    except OSError as exc:
        raise GWASError(f"{label} could not be executed: {exc}") from exc
    if proc.stdout:
        for line in proc.stdout.splitlines():
            _emit(log_fn, line)
    if proc.stderr:
        for line in proc.stderr.splitlines():
            _emit(log_fn, line, warn=True)
    if proc.returncode != 0:
        raise GWASError(
            f"{label} failed with exit code {proc.returncode}.\n"
            f"Command: {' '.join(command)}\n"
            f"STDOUT:\n{proc.stdout or ''}\nSTDERR:\n{proc.stderr or ''}"
        )
    return proc


def _validate_fraction(name: str, value: float, allow_one: bool = False) -> float:
    value = float(value)
    if value < 0 or (value > 1 if allow_one else value >= 1):
        bound = "<= 1" if allow_one else "< 1"
        raise ValueError(f"{name} must satisfy 0 <= {name} {bound}.")
    return value


def genomic_inflation_lambda(pvalues) -> Optional[float]:
    """Genomic inflation factor (lambda_GC) from single-marker p-values.

    lambda = median(chi2_1df quantile of P) / median(chi2_1df) = median / 0.4549.
    Returns None when no valid p-values are available.
    """
    from scipy.stats import chi2

    p = pd.to_numeric(pd.Series(pvalues), errors="coerce").to_numpy(dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    if p.size == 0:
        return None
    return float(np.median(chi2.isf(p, df=1)) / chi2.ppf(0.5, df=1))


def _companion_path(path: str, suffix: str, extension: Optional[str] = None) -> str:
    p = Path(path)
    ext = extension if extension is not None else (p.suffix or ".csv")
    return str(p.with_name(f"{p.stem}{suffix}{ext}"))


def _first_column(df: pd.DataFrame, names: Sequence[str]) -> Optional[str]:
    upper = {str(c).upper(): c for c in df.columns}
    for name in names:
        if str(name).upper() in upper:
            return upper[str(name).upper()]
    return None


def _glob_glm_outputs(out_prefix: str) -> List[str]:
    import glob
    return glob.glob(out_prefix + "*.glm*")


class FoldGenotypePreprocessor:
    """Training-fold-only marker QC, mean imputation, and optional scaling."""

    def __init__(self, max_missingness: float = 0.20, scale: bool = False):
        self.max_missingness = _validate_fraction("max_missingness", max_missingness)
        self.scale = bool(scale)

    def fit(self, X: np.ndarray) -> "FoldGenotypePreprocessor":
        X = np.asarray(X, dtype=float)
        if X.ndim != 2 or X.shape[0] == 0 or X.shape[1] == 0:
            raise ValueError("Genotype matrix must be a non-empty 2D array.")
        finite = np.isfinite(X)
        missingness = 1.0 - finite.mean(axis=0)
        self.keep_missing_ = (missingness <= self.max_missingness) & finite.any(axis=0)
        if not np.any(self.keep_missing_):
            raise GWASError("No markers passed the training-fold missingness filter.")
        X1 = X[:, self.keep_missing_]
        with np.errstate(invalid="ignore"):
            self.means_ = np.nanmean(X1, axis=0)
        if np.any(~np.isfinite(self.means_)):
            raise GWASError("Unable to estimate genotype means for retained markers.")
        X1 = np.where(np.isfinite(X1), X1, self.means_)
        variance = np.var(X1, axis=0)
        self.keep_variable_ = np.isfinite(variance) & (variance > 0.0)
        if not np.any(self.keep_variable_):
            raise GWASError("No polymorphic markers remained after marker QC.")
        X2 = X1[:, self.keep_variable_]
        self.center_ = X2.mean(axis=0)
        if self.scale:
            self.sd_ = X2.std(axis=0, ddof=0)
            self.sd_[~np.isfinite(self.sd_) | (self.sd_ == 0.0)] = 1.0
        else:
            self.sd_ = np.ones(X2.shape[1], dtype=float)
        return self

    def transform(self, X: np.ndarray) -> np.ndarray:
        X = np.asarray(X, dtype=float)
        X1 = X[:, self.keep_missing_]
        X1 = np.where(np.isfinite(X1), X1, self.means_)
        X2 = X1[:, self.keep_variable_]
        return (X2 - self.center_) / self.sd_ if self.scale else X2

    def selected_original_indices(self) -> np.ndarray:
        idx = np.flatnonzero(self.keep_missing_)
        return idx[self.keep_variable_]


class GWAS:
    """Conventional GWAS, ML marker ranking, plotting, and annotation."""

    def __init__(
        self,
        random_state: int = 42,
        max_marker_missingness: float = 0.20,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.helper = HELPERS()
        self.random_state = int(random_state)
        self.max_marker_missingness = _validate_fraction("max_marker_missingness", max_marker_missingness)
        self._tools = tools

    def _plink1_path(self) -> str:
        try:
            return require_tool("plink", tools=self._tools)
        except ExternalToolError as exc:
            raise GWASError(f"PLINK 1 executable could not be resolved: {exc}") from exc

    def _plink2_path(self, plink2_bin: str = "plink2") -> str:
        tool_config: Optional[Mapping[str, Any]] = self._tools
        explicit = str(plink2_bin).strip() if plink2_bin is not None else ""
        if explicit and explicit != "plink2":
            tool_config = {"plink2": explicit}
        try:
            return require_tool("plink2", tools=tool_config)
        except ExternalToolError as exc:
            raise GWASError(f"PLINK 2 executable could not be resolved: {exc}") from exc

    def _rscript_path(self) -> str:
        try:
            return require_tool("Rscript", tools=self._tools)
        except ExternalToolError as exc:
            raise GWASError(f"Rscript executable could not be resolved: {exc}") from exc

    @staticmethod
    def _ensure_parent(path: str) -> None:
        Path(path).expanduser().resolve().parent.mkdir(parents=True, exist_ok=True)

    @staticmethod
    def _bfile_prefix(bed_file: str) -> str:
        return str(Path(bed_file).with_suffix("")) if str(bed_file).lower().endswith(".bed") else str(bed_file)

    @staticmethod
    def _validate_bfile(prefix_or_bed: str) -> str:
        prefix = GWAS._bfile_prefix(prefix_or_bed)
        missing = [prefix + ext for ext in (".bed", ".bim", ".fam") if not os.path.isfile(prefix + ext)]
        if missing:
            raise FileNotFoundError("Missing PLINK binary files: " + ", ".join(missing))
        return prefix

    # ---------------------------
    # VCF -> PLINK BED
    # ---------------------------
    @staticmethod
    def _count_multiallelic_variants(vcf_file: str) -> int:
        opener = gzip.open if str(vcf_file).endswith(".gz") else open
        mode = "rt" if str(vcf_file).endswith(".gz") else "r"
        count = 0
        try:
            with opener(vcf_file, mode) as handle:
                for line in handle:
                    if not line or line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    if len(fields) >= 5 and "," in fields[4]:
                        count += 1
            return count
        except Exception as exc:
            raise GWASError(f"Could not scan VCF for multiallelic records: {exc}") from exc

    @staticmethod
    def _write_bim_mapping_and_sanitize(bim_path: str) -> Optional[str]:
        if not os.path.isfile(bim_path):
            return None
        rows = []
        with open(bim_path, "r", encoding="utf-8") as handle:
            for line_no, line in enumerate(handle, start=1):
                parts = line.rstrip("\n").split()
                if len(parts) != 6:
                    raise GWASError(f"Malformed BIM line {line_no}: expected 6 fields.")
                rows.append(parts)

        used_ids: Dict[str, int] = {}
        mapping_rows, rewritten = [], []
        for chrom, old_id, cm, pos, a1, a2 in rows:
            safe_chrom = chrom.replace("#", "_")
            base_id = old_id if old_id not in ("", ".") else f"{chrom}:{pos}:{a1}:{a2}"
            safe_id = re.sub(r"\s+", "_", base_id).replace("#", "_")
            if safe_id in used_ids:
                used_ids[safe_id] += 1
                safe_id = f"{safe_id}__dup{used_ids[safe_id]}"
            else:
                used_ids[safe_id] = 0
            mapping_rows.append({
                "Original_CHROM": chrom, "PLINK_CHROM": safe_chrom, "Position": pos,
                "Original_ID": old_id, "PLINK_ID": safe_id, "Allele1": a1, "Allele2": a2,
            })
            rewritten.append("\t".join([safe_chrom, safe_id, cm, pos, a1, a2]) + "\n")

        with open(bim_path, "w", encoding="utf-8") as handle:
            handle.writelines(rewritten)
        mapping_path = str(Path(bim_path).with_suffix(".variant_map.tsv"))
        pd.DataFrame(mapping_rows).to_csv(mapping_path, sep="\t", index=False)
        return mapping_path

    def vcf_to_bed(self, vcf_file, id_file, file_out, maf, geno, threads: int = 4,
                   memory_mb: Optional[int] = None, fail_on_multiallelic: bool = True):
        if not vcf_file or not os.path.isfile(vcf_file):
            raise FileNotFoundError(f"VCF not found: {vcf_file}")
        if id_file and not os.path.isfile(id_file):
            raise FileNotFoundError(f"PLINK keep file not found: {id_file}")
        maf = _validate_fraction("maf", maf, allow_one=True)
        geno = _validate_fraction("geno", geno, allow_one=True)
        threads = int(threads)
        if threads < 1:
            raise ValueError("threads must be >= 1.")
        if memory_mb is not None and int(memory_mb) < 256:
            raise ValueError("memory_mb must be >= 256 when specified.")

        n_multi = self._count_multiallelic_variants(vcf_file)
        if n_multi > 0 and fail_on_multiallelic:
            raise GWASError(
                f"{n_multi} multiallelic VCF record(s) detected. The PLINK1 BED route only accepts "
                "explicitly biallelic records. Decompose the conventional-GWAS VCF upstream or use "
                "an appropriate PLINK2 route."
            )
        if n_multi > 0:
            logging.warning("Proceeding with %d multiallelic records because fail_on_multiallelic=False.", n_multi)

        plink = self._plink1_path()
        self._ensure_parent(file_out)
        cmd = [plink, "--vcf", str(vcf_file), "--make-bed", "--out", str(file_out),
               "--allow-extra-chr", "--set-missing-var-ids", "@:#:$1:$2", "--maf", str(maf),
               "--geno", str(geno), "--double-id", "--vcf-half-call", "missing", "--threads", str(threads)]
        if memory_mb is not None:
            cmd += ["--memory", str(int(memory_mb))]
        if id_file:
            cmd += ["--keep", str(id_file)]

        try:
            proc = subprocess.run(
                cmd,
                text=True,
                capture_output=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(plink),
                check=False,
                shell=False,
            )
        except OSError as exc:
            raise GWASError(f"[PLINK] conversion could not be executed: {exc}") from exc
        bed, bim, fam = f"{file_out}.bed", f"{file_out}.bim", f"{file_out}.fam"
        outputs_ok = all(os.path.isfile(p) and os.path.getsize(p) > 0 for p in (bed, bim, fam))
        if proc.returncode != 0 or not outputs_ok:
            raise GWASError(
                "[PLINK] conversion failed.\n"
                f"Command: {' '.join(cmd)}\nExitCode: {proc.returncode}\n"
                f"STDOUT:\n{proc.stdout}\nSTDERR:\n{proc.stderr}"
            )
        mapping_path = self._write_bim_mapping_and_sanitize(bim)
        logging.info("[PLINK] conversion completed. Variant mapping: %s", mapping_path)
        return proc.stdout or "PLINK conversion completed."

    # ---------------------------
    # Input/QC helpers
    # ---------------------------
    def filter_out_missing(self, bed):
        """Backward-compatible helper: removes only markers missing in every sample."""
        from pysnptools.util import log_in_place
        all_nan = []
        with log_in_place("read snp #", logging.INFO) as updater:
            for start in range(0, bed.sid_count, 1000):
                updater(f"sid {start:,} of {bed.sid_count:,}")
                values = bed[:, start:start + 1000].read().val
                all_nan.append(np.isnan(values).all(axis=0))
        if not all_nan:
            return bed
        mask = np.concatenate(all_nan)
        logging.info("Removing %d markers missing in all samples.", int(mask.sum()))
        return bed[:, ~mask]

    @staticmethod
    def _read_fam_pairs(fam_path: str) -> List[Tuple[str, str]]:
        pairs = []
        for line_no, line in enumerate(_read_lines_with_fallback(fam_path), start=1):
            if not line.strip():
                continue
            parts = line.split()
            if len(parts) < 2:
                raise ValueError(f"Malformed FAM line {line_no}.")
            pairs.append((parts[0].strip(), parts[1].strip()))
        if len(pairs) != len(set(pairs)):
            raise ValueError("Duplicate (FID, IID) pairs found in FAM.")
        return pairs

    @staticmethod
    def _read_table_auto(path: str) -> pd.DataFrame:
        ext = Path(path).suffix.lower()
        if ext in (".xlsx", ".xls"):
            df = pd.read_excel(path)
        else:
            try:
                df = pd.read_csv(path, sep=None, engine="python", comment="#")
            except Exception:
                df = pd.read_csv(path, sep=r"\s+", engine="python", comment="#")
        if df.empty:
            raise ValueError(f"Input table is empty: {path}")
        return df

    @staticmethod
    def _normalize_pheno_table(path: str) -> pd.DataFrame:
        df = read_phenotype_table(path)
        upper = {str(c).strip().upper(): c for c in df.columns}
        if "FID" in upper and "IID" in upper:
            fid_col, iid_col = upper["FID"], upper["IID"]
            traits = [c for c in df.columns if c not in (fid_col, iid_col)]
        elif "IID" in upper:
            iid_col, fid_col = upper["IID"], None
            traits = [c for c in df.columns if c != iid_col]
        elif df.shape[1] >= 3:
            fid_col, iid_col, traits = df.columns[0], df.columns[1], list(df.columns[2:])
        elif df.shape[1] == 2:
            fid_col, iid_col, traits = None, df.columns[0], [df.columns[1]]
        else:
            raise ValueError("Phenotype file needs IID + phenotype, or FID + IID + phenotype.")
        if not traits:
            raise ValueError("No phenotype column found.")
        out = pd.DataFrame()
        out["IID"] = df[iid_col].astype(str).str.strip()
        out["FID"] = df[fid_col].astype(str).str.strip() if fid_col is not None else out["IID"]
        for col in traits:
            values = pd.to_numeric(df[col], errors="coerce")
            # -9 is the PLINK code for a missing phenotype.
            out[str(col)] = values.mask(values == PLINK_MISSING_PHENOTYPE)
        if (out["IID"] == "").any() or (out["FID"] == "").any():
            raise ValueError("Empty FID/IID detected in phenotype file.")
        if out[["FID", "IID"]].duplicated().any():
            raise ValueError("Duplicate (FID, IID) pairs found in phenotype file.")
        return out[["FID", "IID"] + [c for c in out.columns if c not in ("FID", "IID")]]

    @staticmethod
    def _normalize_covar_table(path: str) -> pd.DataFrame:
        df = GWAS._read_table_auto(path).copy()
        upper = {str(c).strip().upper(): c for c in df.columns}
        if "FID" in upper and "IID" in upper:
            fid_col, iid_col = upper["FID"], upper["IID"]
            covars = [c for c in df.columns if c not in (fid_col, iid_col)]
        elif "IID" in upper:
            iid_col, fid_col = upper["IID"], None
            covars = [c for c in df.columns if c != iid_col]
        elif df.shape[1] >= 3:
            fid_col, iid_col, covars = df.columns[0], df.columns[1], list(df.columns[2:])
        else:
            raise ValueError("Covariate file needs FID + IID + >=1 covariate.")
        if not covars:
            raise ValueError("No covariate columns found.")
        out = pd.DataFrame({
            "FID": df[fid_col].astype(str).str.strip() if fid_col is not None else df[iid_col].astype(str).str.strip(),
            "IID": df[iid_col].astype(str).str.strip(),
        })
        for col in covars:
            out[str(col)] = pd.to_numeric(df[col], errors="coerce")
        if out[["FID", "IID"]].duplicated().any():
            raise ValueError("Duplicate (FID, IID) pairs found in covariate file.")
        return out

    def validate_gwas_input_files(self, bed_file: str, pheno_file: str):
        try:
            prefix = self._validate_bfile(bed_file)
            if not pheno_file or not os.path.isfile(pheno_file):
                raise FileNotFoundError(f"Phenotype file not found: {pheno_file}")
            fam_pairs = self._read_fam_pairs(prefix + ".fam")
            pheno = self._normalize_pheno_table(pheno_file)
            pheno_pairs = list(zip(pheno["FID"], pheno["IID"]))
            overlap = set(fam_pairs).intersection(pheno_pairs)
            if not overlap:
                return False, "[VALIDATE-REPORT]\nstatus: MISMATCH\nreason: no overlapping (FID, IID) pairs"
            traits = [c for c in pheno.columns if c not in ("FID", "IID")]
            usable = [c for c in traits if pheno[c].notna().sum() > 1 and pheno[c].dropna().var() > 0]
            if not usable:
                return False, "[VALIDATE-REPORT]\nstatus: ERROR\nreason: no usable numeric phenotype column"
            msg = ("[VALIDATE-REPORT]\nstatus: OK\n"
                   f"fam_rows: {len(fam_pairs)}\npheno_rows: {len(pheno)}\n"
                   f"overlap_count: {len(overlap)}\nphenotype_columns: {','.join(map(str, usable))}")
            return True, msg
        except Exception as exc:
            return False, f"[VALIDATE-REPORT]\nstatus: ERROR\nreason: {exc}"

    # ---------------------------
    # FaST-LMM / Linear
    # ---------------------------
    @staticmethod
    def _validate_kinship_array(K: np.ndarray, n: int) -> np.ndarray:
        K = np.asarray(K, dtype=float)
        if K.shape != (n, n):
            raise ValueError(f"Kinship matrix must have shape {(n, n)}, got {K.shape}.")
        if not np.all(np.isfinite(K)):
            raise ValueError("Kinship matrix contains non-finite values.")
        if not np.allclose(K, K.T, atol=1e-8, rtol=1e-8):
            raise ValueError("Kinship matrix is not symmetric.")
        K = (K + K.T) / 2.0
        eig = np.linalg.eigvalsh(K)
        tol = max(1e-8, 1e-8 * float(np.max(np.abs(eig))))
        if float(eig.min()) < -tol:
            raise ValueError(f"Kinship matrix is not PSD (minimum eigenvalue={eig.min():.6g}).")
        return K

    @staticmethod
    def _load_kinship_with_iids(kinship_path: str, expected_iids: np.ndarray) -> np.ndarray:
        if not kinship_path.lower().endswith(".npy"):
            raise ValueError("External FaST-LMM kinship requires .npy plus a companion .iid.tsv file.")
        iid_path = kinship_path[:-4] + ".iid.tsv"
        if not os.path.isfile(iid_path):
            raise ValueError(f"Kinship IID mapping is required: {iid_path}")
        iid_df = pd.read_csv(iid_path, sep=None, engine="python")
        if not {"FID", "IID"}.issubset(iid_df.columns):
            raise ValueError("Kinship IID mapping must contain FID and IID columns.")
        source_keys = list(zip(iid_df["FID"].astype(str), iid_df["IID"].astype(str)))
        expected_keys = [(str(x[0]), str(x[1])) for x in np.asarray(expected_iids)]
        if len(source_keys) != len(set(source_keys)):
            raise ValueError("Duplicate IDs in kinship IID mapping.")
        K = GWAS._validate_kinship_array(np.load(kinship_path), len(source_keys))
        pos = {key: i for i, key in enumerate(source_keys)}
        missing = [key for key in expected_keys if key not in pos]
        if missing:
            raise ValueError(f"Kinship matrix is missing expected samples: {missing[:10]}")
        idx = np.asarray([pos[key] for key in expected_keys], dtype=int)
        return K[np.ix_(idx, idx)]

    def run_gwas_lmm(self, bed_fixed, pheno, chrom_mapping, add_log, gwas_result_name,
                     algorithm, bed_file, cov_file, gb_goal, kinship_path: Optional[str] = None,
                     kinship_method: str = DEFAULT_KINSHIP_METHOD):
        from fastlmm.association import single_snp, single_snp_linreg
        start = time.time()
        gb_goal = None if gb_goal == 0 else gb_goal

        if algorithm == "FaST-LMM":
            kwargs: Dict[str, Any] = {}
            method = normalize_kinship_method(kinship_method)
            if not kinship_path and method == "vanraden":
                # Default: one genome-wide VanRaden matrix. In the benchmark it matched
                # GEMMA, rMVP and GAPIT and kept false positives at the nominal level,
                # whereas leave-one-chromosome-out kinship tripled them.
                from plantvarfilter.population_structure import vanraden_grm
                kinship_path = os.path.join(os.path.dirname(os.path.abspath(gwas_result_name)),
                                            "kinship_vanraden.npy")
                prefix = bed_file[:-4] if str(bed_file).endswith(".bed") else str(bed_file)
                _emit(add_log, "[LMM] Computing VanRaden kinship (genome-wide).")
                vanraden_grm(prefix, kinship_path, chrom_mapping=chrom_mapping,
                             log=lambda msg: _emit(add_log, msg))
            elif not kinship_path:
                _emit(add_log, "[LMM] Kinship: FaST-LMM standardised genotypes, "
                               "leave-one-chromosome-out.")
            if kinship_path:
                if not os.path.isfile(kinship_path):
                    raise FileNotFoundError(f"Kinship file not found: {kinship_path}")
                from pysnptools.kernelreader import KernelData
                # FaST-LMM needs a KernelData (matrix + sample IDs), not a bare array.
                kwargs["K0"] = KernelData(
                    iid=bed_fixed.iid,
                    val=self._load_kinship_with_iids(kinship_path, bed_fixed.iid))
                kwargs["leave_out_one_chrom"] = False
                _emit(add_log, "[LMM] Using validated external kinship matrix "
                               "(one genome-wide matrix, no leave-one-chromosome-out).")
            df = single_snp(bed_fixed, pheno, output_file_name=gwas_result_name,
                            covar=cov_file if cov_file else None, GB_goal=gb_goal, **kwargs)
        elif algorithm == "Linear regression":
            if kinship_path:
                _emit(add_log, "[Linear] kinship_path ignored: ordinary linear regression has no kinship random effect.", warn=True)
            # Read the genotypes in blocks: without a goal, fastlmm loads the whole
            # matrix as float64 (about 8 GB for 1,000 samples x 360,000 SNPs).
            # Blocks of ~0.1 GB give identical p-values at the same speed.
            df = single_snp_linreg(test_snps=bed_fixed, pheno=pheno, output_file_name=gwas_result_name,
                                   covar=cov_file if cov_file else None,
                                   GB_goal=gb_goal if gb_goal else LINREG_GB_GOAL)
        else:
            raise ValueError(f"Unknown algorithm: {algorithm}")

        if "PValue" not in df.columns:
            raise GWASError("Association output does not contain PValue.")
        df = df.copy()
        df["PValue"] = pd.to_numeric(df["PValue"], errors="coerce")
        df = df.dropna(subset=["PValue"])
        df_plot = df.copy(deep=True)
        if chrom_mapping and "Chr" in df.columns:
            reverse = {v: k for k, v in chrom_mapping.items()}
            df["Chr"] = df["Chr"].map(lambda x: reverse.get(x, x))
        self._ensure_parent(gwas_result_name)
        df.to_csv(gwas_result_name, index=False)
        top_path = _companion_path(gwas_result_name, "_top50")
        df.nsmallest(min(50, len(df)), "PValue").to_csv(top_path, index=False)
        _emit(add_log, f"Top association results saved: {top_path}")
        _emit(add_log, f"Final run time (minutes): {round((time.time() - start) / 60.0, 2)}")
        return df, df_plot

    # ---------------------------
    # ML marker ranking (not p-values)
    # ---------------------------
    @staticmethod
    def _bim_table(bed_file: str) -> pd.DataFrame:
        bim = GWAS._bfile_prefix(bed_file) + ".bim"
        df = pd.read_csv(bim, sep=r"\s+", header=None, engine="python")
        if df.shape[1] != 6:
            raise ValueError("BIM must contain exactly 6 columns.")
        df.columns = ["Chr", "SNP", "CM", "ChrPos", "A1", "A2"]
        if df["SNP"].duplicated().any():
            raise ValueError("Duplicate SNP IDs in BIM.")
        return df

    @staticmethod
    def _align_bed_pheno_arrays(bed_fixed, pheno) -> Tuple[np.ndarray, np.ndarray]:
        bed_keys = [(str(a), str(b)) for a, b in np.asarray(bed_fixed.iid)]
        pheno_keys = [(str(a), str(b)) for a, b in np.asarray(pheno.iid)]
        if len(bed_keys) != len(set(bed_keys)) or len(pheno_keys) != len(set(pheno_keys)):
            raise ValueError("Duplicate sample IDs detected.")
        y_raw = np.asarray(pheno.read().val, dtype=float)
        if y_raw.ndim == 2 and y_raw.shape[1] != 1:
            raise ValueError("Exactly one phenotype column is required.")
        y_raw = y_raw.ravel()
        pmap = {key: i for i, key in enumerate(pheno_keys)}
        bidx, pidx = [], []
        for i, key in enumerate(bed_keys):
            if key in pmap and np.isfinite(y_raw[pmap[key]]):
                bidx.append(i)
                pidx.append(pmap[key])
        if len(bidx) < 5:
            raise ValueError("At least five overlapping non-missing phenotype samples are required.")
        X = np.asarray(bed_fixed[np.asarray(bidx), :].read().val, dtype=float)
        y = y_raw[np.asarray(pidx)]
        if np.var(y) <= 0:
            raise ValueError("Phenotype has zero variance.")
        return X, y

    def _run_ml_marker_ranking(self, bed_fixed, pheno, bed_file, test_size, model_nr, method_name,
                               model_factory, scale, gwas_result_name, chrom_mapping, add_log,
                               aggregate_abs: bool = True):
        start = time.time()
        X, y = self._align_bed_pheno_arrays(bed_fixed, pheno)
        bim = self._bim_table(bed_file)
        if X.shape[1] != len(bim):
            raise GWASError("Genotype marker count does not match BIM row count.")
        test_size = float(test_size)
        if not 0 < test_size < 1:
            raise ValueError("test_size must be between 0 and 1.")
        folds = max(2, min(10, int(round(1.0 / test_size)), len(y)))
        repeats = max(1, int(model_nr))

        score_sum = np.zeros(X.shape[1], dtype=float)
        score_sq = np.zeros(X.shape[1], dtype=float)
        score_count = np.zeros(X.shape[1], dtype=int)
        nonzero_count = np.zeros(X.shape[1], dtype=int)

        for repeat in range(repeats):
            splitter = KFold(n_splits=folds, shuffle=True, random_state=self.random_state + repeat)
            for fold, (train_idx, _) in enumerate(splitter.split(X), start=1):
                _emit(add_log, f"{method_name}: repeat {repeat + 1}/{repeats}, fold {fold}/{folds}")
                prep = FoldGenotypePreprocessor(self.max_marker_missingness, scale=scale).fit(X[train_idx])
                X_train = prep.transform(X[train_idx])
                model = model_factory(self.random_state + repeat * 1000 + fold)
                model.fit(X_train, y[train_idx])
                original_idx = prep.selected_original_indices()
                if hasattr(model, "feature_importances_"):
                    local = np.asarray(model.feature_importances_, dtype=float)
                elif hasattr(model, "coef_"):
                    local = np.asarray(model.coef_, dtype=float).ravel()
                    if aggregate_abs:
                        local = np.abs(local)
                else:
                    raise GWASError(f"{method_name} model exposes no supported marker score.")
                if len(local) != len(original_idx):
                    raise GWASError("Model marker-score count does not match selected feature count.")
                score_sum[original_idx] += local
                score_sq[original_idx] += local ** 2
                score_count[original_idx] += 1
                nonzero_count[original_idx] += (np.abs(local) > 0).astype(int)

        mean = np.divide(score_sum, score_count, out=np.full_like(score_sum, np.nan), where=score_count > 0)
        second = np.divide(score_sq, score_count, out=np.full_like(score_sum, np.nan), where=score_count > 0)
        sd = np.sqrt(np.maximum(second - mean ** 2, 0.0))
        out = bim[["Chr", "SNP", "ChrPos", "A1", "A2"]].copy()
        out["MarkerScore"] = mean
        out["MarkerScore_SD"] = sd
        out["ModelCount"] = score_count
        out["SelectionFrequency"] = nonzero_count / max(1, repeats * folds)
        out["Method"] = method_name
        out = out.dropna(subset=["MarkerScore"]).sort_values("MarkerScore", ascending=False).reset_index(drop=True)
        df_plot = out.copy(deep=True)
        if chrom_mapping:
            reverse = {v: k for k, v in chrom_mapping.items()}
            out["Chr"] = out["Chr"].map(lambda x: reverse.get(x, x))
        self._ensure_parent(gwas_result_name)
        out.to_csv(gwas_result_name, index=False)
        _emit(add_log, f"{method_name} marker ranking saved: {gwas_result_name}")
        _emit(add_log, f"Final run time (minutes): {round((time.time() - start) / 60.0, 2)}")
        return out, df_plot

    def run_gwas_xg(self, bed_fixed, pheno, bed_file, test_size, estimators, gwas_result_name,
                    chrom_mapping, add_log, model_nr, max_dep_set, nr_jobs, method):
        import xgboost as xgb
        def factory(seed):
            return xgb.XGBRegressor(objective="reg:squarederror", n_estimators=int(estimators),
                                    learning_rate=0.1, max_depth=int(max_dep_set), n_jobs=int(nr_jobs),
                                    random_state=int(seed), eval_metric="rmse")
        return self._run_ml_marker_ranking(bed_fixed, pheno, bed_file, test_size, model_nr,
                                           "XGBoost marker importance", factory, False,
                                           gwas_result_name, chrom_mapping, add_log)

    def run_gwas_rf(self, bed_fixed, pheno, bed_file, test_size, estimators, gwas_result_name,
                    chrom_mapping, add_log, model_nr, nr_jobs, method):
        def factory(seed):
            return RandomForestRegressor(n_estimators=int(estimators), n_jobs=int(nr_jobs), random_state=int(seed))
        return self._run_ml_marker_ranking(bed_fixed, pheno, bed_file, test_size, model_nr,
                                           "Random Forest marker importance", factory, False,
                                           gwas_result_name, chrom_mapping, add_log)

    def run_gwas_ridge(self, bed_fixed, pheno, bed_file, test_size, alpha, gwas_result_name,
                       chrom_mapping, add_log, model_nr, method):
        def factory(seed):
            return Ridge(alpha=float(alpha))
        return self._run_ml_marker_ranking(bed_fixed, pheno, bed_file, test_size, model_nr,
                                           "Ridge standardized coefficient magnitude", factory, True,
                                           gwas_result_name, chrom_mapping, add_log)

    # ---------------------------
    # PLINK2 GLM
    # ---------------------------
    def run_gwas_glm_plink2(self, bed_file: str, pheno_file: str, cov_file: Optional[str], out_csv: str,
                            chrom_mapping: dict, add_log, plink2_bin: str = "plink2",
                            glm_model: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        prefix = self._validate_bfile(bed_file)
        if not os.path.isfile(pheno_file):
            raise FileNotFoundError(f"Phenotype file not found: {pheno_file}")
        if cov_file and not os.path.isfile(cov_file):
            raise FileNotFoundError(f"Covariate file not found: {cov_file}")
        if glm_model is not None and str(glm_model).lower() not in ("linear", "logistic", "firth", "auto"):
            raise ValueError("glm_model must be one of: auto, linear, logistic, firth.")
        _emit(add_log, f"[PLINK2-GLM] Requested trait model: {glm_model or 'auto'}")

        plink2 = self._plink2_path(plink2_bin)
        out_prefix = os.path.splitext(out_csv)[0] + ".plink2"
        self._ensure_parent(out_prefix)
        glm_modifiers = ["hide-covar", "omit-ref", "no-x-sex"]
        if not cov_file:
            # PLINK 2 refuses --glm without covariates unless this is explicit.
            glm_modifiers.append("allow-no-covars")
        cmd = [plink2, "--bfile", prefix, "--pheno", pheno_file, "--allow-extra-chr",
               "--glm", *glm_modifiers, "--out", out_prefix]
        if cov_file:
            cmd += ["--covar", cov_file]
        _run_command(cmd, add_log, "PLINK2 --glm")

        candidates = _glob_glm_outputs(out_prefix)
        if not candidates:
            raise GWASError("PLINK2 produced no .glm association output.")
        preferred = sorted(candidates, key=lambda p: 0 if p.endswith(".glm.linear") else
                           1 if p.endswith(".glm.logistic.hybrid") else
                           2 if p.endswith(".glm.logistic") else 3)
        use_file = preferred[0]
        raw = pd.read_csv(use_file, sep=r"\s+", engine="python")
        chr_col = _first_column(raw, ("#CHROM", "CHROM", "CHR"))
        pos_col = _first_column(raw, ("POS", "BP"))
        id_col = _first_column(raw, ("ID", "SNP", "RSID", "VARIANT_ID"))
        p_col = _first_column(raw, ("P", "PVAL", "PVALUE"))
        if not all((chr_col, pos_col, id_col, p_col)):
            raise GWASError(f"Unexpected PLINK2 GLM columns in {use_file}")
        if "TEST" in raw.columns:
            add_rows = raw[raw["TEST"].astype(str).str.upper() == "ADD"].copy()
            if not add_rows.empty:
                raw = add_rows

        result = pd.DataFrame({"Chr": raw[chr_col], "ChrPos": pd.to_numeric(raw[pos_col], errors="coerce"),
                               "SNP": raw[id_col].astype(str), "PValue": pd.to_numeric(raw[p_col], errors="coerce")})
        for src, dst in (("REF", "REF"), ("ALT1", "ALT"), ("A1", "A1"), ("OMITTED", "OMITTED"),
                         ("BETA", "BETA"), ("OR", "OR"), ("SE", "SE"), ("OBS_CT", "N"), ("TEST", "TEST")):
            if src in raw.columns:
                result[dst] = raw[src].values
        result = result.dropna(subset=["ChrPos", "PValue"])
        result = result[(result["PValue"] >= 0) & (result["PValue"] <= 1)]
        df_plot = result.copy(deep=True)
        if chrom_mapping:
            reverse = {v: k for k, v in chrom_mapping.items()}
            result["Chr"] = result["Chr"].map(lambda x: reverse.get(x, x))
        self._ensure_parent(out_csv)
        result.to_csv(out_csv, index=False)
        _emit(add_log, f"[PLINK2-GLM] Saved results: {out_csv}")
        return result, df_plot

    # ---------------------------
    # SAIGE
    # ---------------------------
    def _script_help_contains(self, script: str, option: str) -> bool:
        try:
            rscript = self._rscript_path()
            proc = subprocess.run(
                [rscript, script, "--help"],
                text=True,
                capture_output=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(rscript),
                check=False,
                shell=False,
            )
            return option in ((proc.stdout or "") + "\n" + (proc.stderr or ""))
        except (GWASError, OSError):
            return False

    def run_gwas_saige(self, bed_file: str, pheno_file: str, out_csv: str, chrom_mapping: dict,
                       add_log, cov_file: Optional[str] = None, kinship_path: Optional[str] = None,
                       trait_type: str = "quantitative", saige_step1: str = "step1_fitNULLGLMM.R",
                       saige_step2: str = "step2_SPAtests.R", saige_create_grm: str = "createSparseGRM.R",
                       threads: int = 4, vcf_file: Optional[str] = None,
                       vcf_index: Optional[str] = None) -> Tuple[pd.DataFrame, pd.DataFrame]:
        prefix = self._validate_bfile(bed_file)
        if not os.path.isfile(pheno_file):
            raise FileNotFoundError(f"Phenotype file not found: {pheno_file}")
        if cov_file and not os.path.isfile(cov_file):
            raise FileNotFoundError(f"Covariate file not found: {cov_file}")
        if int(threads) < 1:
            raise ValueError("threads must be >= 1.")
        trait_type = str(trait_type).lower()
        if trait_type not in ("quantitative", "binary"):
            raise ValueError("trait_type must be 'quantitative' or 'binary'.")

        rscript = self._rscript_path()

        out_prefix = os.path.splitext(out_csv)[0] + ".saige"
        work_dir = os.path.dirname(out_prefix) or "."
        os.makedirs(work_dir, exist_ok=True)
        pheno_df = self._normalize_pheno_table(pheno_file)
        trait_cols = [c for c in pheno_df.columns if c not in ("FID", "IID")]
        if len(trait_cols) != 1:
            raise ValueError("SAIGE requires exactly one phenotype column per run.")
        pheno_col = trait_cols[0]
        pheno_out = os.path.join(work_dir, "saige.pheno.tsv")
        pheno_df.to_csv(pheno_out, sep="\t", index=False)

        cov_names: List[str] = []
        if cov_file:
            cov_df = self._normalize_covar_table(cov_file)
            cov_names = [c for c in cov_df.columns if c not in ("FID", "IID")]
            merged = pheno_df.merge(cov_df, on=["FID", "IID"], how="inner", validate="one_to_one")
            if merged.empty:
                raise ValueError("No samples overlap between phenotype and covariate files.")
            pheno_out = os.path.join(work_dir, "saige.pheno_cov.tsv")
            merged.to_csv(pheno_out, sep="\t", index=False)

        if kinship_path:
            if not os.path.isfile(kinship_path):
                raise FileNotFoundError(f"Sparse GRM file not found: {kinship_path}")
            sparse_grm_file = kinship_path
            candidates = [kinship_path + ".sampleIDs.txt", os.path.splitext(kinship_path)[0] + ".sampleIDs.txt"]
            sparse_grm_ids = next((p for p in candidates if os.path.isfile(p)), None)
            if sparse_grm_ids is None:
                raise FileNotFoundError("SAIGE sparse-GRM sample ID file is required with kinship_path.")
        else:
            grm_prefix = os.path.join(work_dir, "saige.sparseGRM")
            _run_command([rscript, saige_create_grm, "--bfile", prefix, "--outputPrefix", grm_prefix,
                          "--relatednessCutoff", "0.05", "--numRandomMarkerforSparseKin", "2000"],
                         add_log, "SAIGE createSparseGRM")
            mtx_candidates = list(Path(work_dir).glob(Path(grm_prefix).name + "*.sparseGRM.mtx"))
            id_candidates = list(Path(work_dir).glob(Path(grm_prefix).name + "*.sampleIDs.txt"))
            if not mtx_candidates or not id_candidates:
                raise GWASError("SAIGE sparse GRM output files were not found.")
            sparse_grm_file, sparse_grm_ids = str(mtx_candidates[0]), str(id_candidates[0])

        null_prefix = out_prefix + ".null"
        cmd_step1 = [rscript, saige_step1, "--plinkFile", prefix, "--phenoFile", pheno_out,
                     "--phenoCol", str(pheno_col), "--sampleIDColinphenoFile", "IID",
                     "--traitType", trait_type, "--outputPrefix", null_prefix, "--nThreads", str(int(threads)),
                     "--useSparseGRMtoFitNULL", "TRUE", "--sparseGRMFile", sparse_grm_file,
                     "--sparseGRMSampleIDFile", sparse_grm_ids]
        if cov_names:
            cmd_step1 += ["--covarColList", ",".join(cov_names)]
        _run_command(cmd_step1, add_log, "SAIGE step1_fitNULLGLMM")

        model_file = null_prefix + ".rda"
        variance_file = null_prefix + ".varianceRatio.txt"
        if not os.path.isfile(model_file):
            raise GWASError(f"SAIGE null model not found: {model_file}")
        if not os.path.isfile(variance_file):
            matches = list(Path(work_dir).glob(Path(null_prefix).name + "*varianceRatio*"))
            if not matches:
                raise GWASError("SAIGE variance-ratio output was not found.")
            variance_file = str(matches[0])

        assoc_out = out_prefix + ".assoc.txt"
        cmd_step2 = [rscript, saige_step2, "--GMMATmodelFile", model_file,
                     "--varianceRatioFile", variance_file, "--SAIGEOutputFile", assoc_out,
                     "--minMAF", "0", "--minMAC", "1"]
        if vcf_file:
            if not os.path.isfile(vcf_file):
                raise FileNotFoundError(f"SAIGE step2 VCF not found: {vcf_file}")
            if not self._script_help_contains(saige_step2, "--vcfFile"):
                raise GWASError("Installed SAIGE step2 script does not advertise --vcfFile.")
            cmd_step2 += ["--vcfFile", vcf_file]
            if vcf_index:
                if not os.path.isfile(vcf_index):
                    raise FileNotFoundError(f"VCF index not found: {vcf_index}")
                cmd_step2 += ["--vcfFileIndex", vcf_index]
        elif self._script_help_contains(saige_step2, "--plinkFile"):
            cmd_step2 += ["--plinkFile", prefix]
        else:
            raise GWASError("Installed SAIGE step2 does not advertise --plinkFile; provide vcf_file instead.")
        _run_command(cmd_step2, add_log, "SAIGE step2_SPAtests")
        if not os.path.isfile(assoc_out):
            raise GWASError("SAIGE association output not found.")

        raw = pd.read_csv(assoc_out, sep=r"\s+", engine="python")
        chr_col = _first_column(raw, ("CHR", "CHROM", "#CHROM"))
        pos_col = _first_column(raw, ("POS", "BP"))
        id_col = _first_column(raw, ("SNPID", "MARKERID", "SNP", "ID"))
        p_col = _first_column(raw, ("PVAL", "PVALUE", "P", "SPA.PVAL", "P.VALUE"))
        if not all((chr_col, pos_col, id_col, p_col)):
            raise GWASError("Unexpected SAIGE association output columns.")
        result = pd.DataFrame({"Chr": raw[chr_col], "ChrPos": pd.to_numeric(raw[pos_col], errors="coerce"),
                               "SNP": raw[id_col].astype(str), "PValue": pd.to_numeric(raw[p_col], errors="coerce")})
        for src in ("BETA", "SE", "AF_Allele2", "AC_Allele2", "N"):
            if src in raw.columns:
                result[src] = raw[src].values
        result = result.dropna(subset=["ChrPos", "PValue"])
        result = result[(result["PValue"] >= 0) & (result["PValue"] <= 1)]
        df_plot = result.copy(deep=True)
        if chrom_mapping:
            reverse = {v: k for k, v in chrom_mapping.items()}
            result["Chr"] = result["Chr"].map(lambda x: reverse.get(x, x))
        self._ensure_parent(out_csv)
        result.to_csv(out_csv, index=False)
        _emit(add_log, f"[SAIGE] Saved results: {out_csv}")
        return result, df_plot

    # ---------------------------
    # Plotting
    # ---------------------------
    @staticmethod
    def _parse_region(region: str) -> Tuple[Optional[str], Optional[int], Optional[int]]:
        if not region or not str(region).strip():
            return None, None, None
        text = str(region).strip().replace(" ", "")
        if ":" not in text:
            return text, None, None
        chrom, coord = text.rsplit(":", 1)
        if "-" not in coord:
            return text, None, None
        start_s, end_s = coord.split("-", 1)
        try:
            start, end = int(float(start_s)), int(float(end_s))
        except ValueError:
            return None, None, None
        if end < start:
            start, end = end, start
        return chrom, start, end

    @staticmethod
    def _region_filter(df: pd.DataFrame, region: str) -> Tuple[pd.DataFrame, Optional[str]]:
        chrom, start, end = GWAS._parse_region(region)
        if chrom is None:
            raise ValueError(f"Invalid region: {region}")
        if "Chr" not in df.columns or "ChrPos" not in df.columns:
            raise ValueError("Region filtering requires Chr and ChrPos columns.")
        chrom_norm = str(chrom).lower()
        chr_norm = df["Chr"].astype(str).str.lower()
        target = re.sub("^chr", "", chrom_norm)
        mask = (chr_norm == chrom_norm) | (chr_norm.str.replace("^chr", "", regex=True) == target)
        pos = pd.to_numeric(df["ChrPos"], errors="coerce")
        mask &= pos.notna()
        if start is not None:
            mask &= pos >= start
        if end is not None:
            mask &= pos <= end
        desc = chrom if start is None else f"{chrom}:{start}-{end}"
        return df.loc[mask].copy(), desc

    @staticmethod
    def _chromosome_plot_codes(values: pd.Series) -> pd.Series:
        """Integer plot codes in natural chromosome order (1, 2, ..., 10, then names)."""
        labels = list(dict.fromkeys(values.astype(str).tolist()))

        def natural(label):
            try:
                return (0, float(label), "")
            except ValueError:
                digits = re.sub(r"^\D*", "", label)
                try:
                    return (1, float(digits), label)
                except ValueError:
                    return (2, 0.0, label)

        mapping = {label: i + 1 for i, label in enumerate(sorted(labels, key=natural))}
        return values.astype(str).map(mapping).astype(int)

    def plot_gwas(self, df, limit, algorithm, manhatten_plot_name, qq_plot_name, chrom_mapping,
                  region: str = None, region_only_csv: str = None, title_suffix: str = None):
        import geneview as gv
        if not isinstance(df, pd.DataFrame) or df.empty:
            raise ValueError("GWAS plot input is empty.")
        df_all = df.copy()
        total_tested = int(df_all["PValue"].notna().sum()) if "PValue" in df_all.columns else len(df_all)
        df_work = df_all.copy()
        region_desc = None
        if region:
            df_work, region_desc = self._region_filter(df_work, region)
        if limit not in ("", None):
            lim = int(limit)
            if lim > 0:
                df_work = df_work.head(lim)
        if region and region_only_csv is None:
            base = os.path.splitext(manhatten_plot_name)[0]
            suffix = re.sub(r"[^A-Za-z0-9_.-]+", "_", region_desc or "region")
            region_only_csv = f"{base}.{suffix}.csv"
        if region_only_csv:
            self._ensure_parent(region_only_csv)
            df_work.to_csv(region_only_csv, index=False)

        is_statistical = "PValue" in df_work.columns and algorithm in (
            "FaST-LMM", "Linear regression", "PLINK2 GLM", "GLM-PLINK2", "SAIGE", "FarmCPU")

        # Genome-wide inflation and the QQ plot always use every tested marker,
        # independent of --region or the plot row limit.
        lambda_gc = genomic_inflation_lambda(df_all["PValue"]) if is_statistical else None
        plot_df = df_work.copy()
        plot_df["ChrPos"] = pd.to_numeric(plot_df["ChrPos"], errors="coerce")
        plot_df = plot_df.dropna(subset=["ChrPos"])
        plot_df["ChrCode"] = self._chromosome_plot_codes(plot_df["Chr"])
        plot_df["ChrPos"] = plot_df["ChrPos"].astype(int)
        # geneview lays chromosomes out in row order and offsets each one by
        # the position of its last row, so rows must be in genome order (the
        # association results are sorted by p-value).
        plot_df = plot_df.sort_values(["ChrCode", "ChrPos"], kind="stable")
        title = f"Manhattan Plot ({str(algorithm).replace(' (AI)', '')})"
        if title_suffix:
            title += f" — {title_suffix}"
        if region_desc:
            title += f" [{region_desc}]"

        fig, ax = plt.subplots(figsize=(12, 6))
        if is_statistical:
            p_original = pd.to_numeric(plot_df["PValue"], errors="coerce")
            valid = p_original.notna() & (p_original >= 0) & (p_original <= 1)
            plot_df = plot_df.loc[valid].copy()
            p = p_original.loc[valid].to_numpy(dtype=float)
            positive = p[p > 0]
            floor = max(np.nextafter(0.0, 1.0), float(positive.min()) * 0.1 if len(positive) else 1e-300)
            plot_df["PValuePlot"] = np.clip(p, floor, 1.0)
            gv.manhattanplot(data=plot_df, chrom="ChrCode", pos="ChrPos", pv="PValuePlot", snp="SNP",
                             marker=".", title=title, xlabel="Chromosome", ylabel=r"$-log_{10}(P)$",
                             logp=True, ax=ax, xticklabel_kws={"rotation": "vertical"},
                             suggestiveline=1.0 / max(1, total_tested), genomewideline=0.05 / max(1, total_tested))
        else:
            if "MarkerScore" not in plot_df.columns:
                raise ValueError("ML marker-ranking plot requires MarkerScore.")
            gv.manhattanplot(data=plot_df, chrom="ChrCode", pos="ChrPos", pv="MarkerScore", snp="SNP",
                             logp=False, title=title, xlabel="Chromosome", ylabel="Marker importance / effect score",
                             ax=ax, xticklabel_kws={"rotation": "vertical"})
        fig.tight_layout()
        manh_out = manhatten_plot_name
        if region_desc:
            suffix = re.sub(r"[^A-Za-z0-9_.-]+", "_", region_desc)
            pth = Path(manhatten_plot_name)
            manh_out = str(pth.with_name(f"{pth.stem}.{suffix}{pth.suffix}"))
        self._ensure_parent(manh_out)
        fig.savefig(manh_out)
        fig.savefig(_companion_path(manh_out, "_high", Path(manh_out).suffix), dpi=300)
        plt.close(fig)

        qq_out = None
        qq_p = pd.to_numeric(df_all["PValue"], errors="coerce") if is_statistical else pd.Series(dtype=float)
        qq_p = qq_p[(qq_p >= 0) & (qq_p <= 1)].to_numpy(dtype=float)
        if is_statistical and qq_p.size:
            positive = qq_p[qq_p > 0]
            floor = max(np.nextafter(0.0, 1.0), float(positive.min()) * 0.1 if len(positive) else 1e-300)
            qq_p = np.clip(qq_p, floor, 1.0)
            fig, ax = plt.subplots(figsize=(6, 6))
            # geneview appends lambda_GC to the title itself.
            qq_title = f"QQ Plot ({algorithm})" + (f" — {title_suffix}" if title_suffix else "")
            gv.qqplot(data=qq_p, marker="o", title=qq_title,
                      xlabel=r"Expected $-log_{10}(P)$", ylabel=r"Observed $-log_{10}(P)$", ax=ax)
            fig.tight_layout()
            qq_out = qq_plot_name
            if region_desc:
                suffix = re.sub(r"[^A-Za-z0-9_.-]+", "_", region_desc)
                pth = Path(qq_plot_name)
                qq_out = str(pth.with_name(f"{pth.stem}.{suffix}{pth.suffix}"))
            self._ensure_parent(qq_out)
            fig.savefig(qq_out)
            fig.savefig(_companion_path(qq_out, "_high", Path(qq_out).suffix), dpi=300)
            plt.close(fig)
        return {"manhattan_png": manh_out, "qq_png": qq_out,
                "region_csv": region_only_csv if region else None,
                "filtered_count": int(len(df_work)), "region_desc": region_desc,
                "total_tested_markers": total_tested,
                "lambda_gc": lambda_gc}

    # ---------------------------
    # Annotation
    # ---------------------------
    @staticmethod
    def _smart_open(path):
        return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "r")

    @staticmethod
    def _parse_gtf_attributes(attr_str: str) -> Dict[str, str]:
        out: Dict[str, str] = {}
        for part in attr_str.strip().split(";"):
            part = part.strip()
            if not part:
                continue
            if "=" in part:
                key, value = part.split("=", 1)
            else:
                seg = part.split(None, 1)
                key, value = seg[0], seg[1] if len(seg) > 1 else ""
            out[key] = value.strip().strip('"').strip("'")
        return out

    def build_gtf_index(self, gtf_path: str, log_fn=None):
        if not os.path.isfile(gtf_path):
            raise FileNotFoundError(f"GTF/GFF not found: {gtf_path}")
        _emit(log_fn, f"[ANNOT] Building GTF/GFF index: {gtf_path}")
        idx: Dict[str, List[Tuple[int, str, str, str]]] = {}
        gene_seen = set()
        deferred = []
        with self._smart_open(gtf_path) as handle:
            for line in handle:
                if not line or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom, _, feature, start, end, _, strand, _, attrs = parts
                if feature not in ("gene", "transcript", "mRNA"):
                    continue
                try:
                    start_i, end_i = int(start), int(end)
                except ValueError:
                    continue
                a = self._parse_gtf_attributes(attrs)
                gene_id = a.get("gene_id") or a.get("gene") or a.get("Parent") or a.get("ID") or ""
                gene_name = a.get("gene_name") or a.get("Name") or gene_id
                if not gene_id and not gene_name:
                    continue
                tss = start_i if strand == "+" else end_i
                if feature == "gene":
                    key = (chrom, gene_id or gene_name)
                    if key not in gene_seen:
                        gene_seen.add(key)
                        idx.setdefault(chrom, []).append((tss, gene_id, gene_name, feature))
                else:
                    deferred.append((chrom, tss, gene_id, gene_name, feature))
        for chrom, tss, gene_id, gene_name, feature in deferred:
            key = (chrom, gene_id or gene_name)
            if key not in gene_seen:
                gene_seen.add(key)
                idx.setdefault(chrom, []).append((tss, gene_id, gene_name, feature))
        for chrom in idx:
            idx[chrom].sort(key=lambda x: x[0])
        _emit(log_fn, f"[ANNOT] Indexed {sum(map(len, idx.values())):,} unique gene anchors across {len(idx)} sequences.")
        return idx

    @staticmethod
    def _nearest_within_kb(sorted_list, pos, window_bp):
        if not sorted_list:
            return None, None
        tss = [row[0] for row in sorted_list]
        i = bisect_left(tss, pos)
        candidates = []
        if i < len(sorted_list):
            candidates.append(sorted_list[i])
        if i > 0:
            candidates.append(sorted_list[i - 1])
        if not candidates:
            return None, None
        best = min(candidates, key=lambda row: abs(row[0] - pos))
        distance = abs(best[0] - pos)
        return (best, distance) if distance <= window_bp else (None, None)

    def annotate_gwas_results(self, gwas_csv: str, gtf_path: str, out_csv: str,
                              window_kb: int = 50, log_fn=None, variant_map_path: Optional[str] = None):
        if int(window_kb) < 0:
            raise ValueError("window_kb must be >= 0.")
        df = pd.read_csv(gwas_csv)
        if "Chr" not in df.columns:
            raise ValueError("GWAS table must contain Chr.")
        if "ChrPos" not in df.columns:
            if "BP" in df.columns:
                df["ChrPos"] = df["BP"]
            elif "Position" in df.columns:
                df["ChrPos"] = df["Position"]
            else:
                raise ValueError("GWAS table must contain ChrPos, BP, or Position.")
        if variant_map_path and os.path.isfile(variant_map_path):
            vm = pd.read_csv(variant_map_path, sep="\t")
            if {"PLINK_ID", "Original_CHROM", "Original_ID"}.issubset(vm.columns) and "SNP" in df.columns:
                df = df.merge(vm[["PLINK_ID", "Original_CHROM", "Original_ID"]].drop_duplicates("PLINK_ID"),
                              left_on="SNP", right_on="PLINK_ID", how="left")
                df["Chr"] = df["Original_CHROM"].fillna(df["Chr"])
                df["OriginalVariantID"] = df["Original_ID"]
                df.drop(columns=["PLINK_ID", "Original_CHROM", "Original_ID"], inplace=True)

        idx = self.build_gtf_index(gtf_path, log_fn=log_fn)
        window_bp = int(window_kb) * 1000
        genes, features, distances, within = [], [], [], []
        for _, row in df.iterrows():
            chrom = str(row["Chr"])
            try:
                pos = int(float(row["ChrPos"]))
            except Exception:
                pos = None
            if pos is None or chrom not in idx:
                genes.append(""); features.append(""); distances.append(np.nan); within.append(False); continue
            best, dist = self._nearest_within_kb(idx[chrom], pos, window_bp)
            if best is None:
                genes.append(""); features.append(""); distances.append(np.nan); within.append(False)
            else:
                _, gene_id, gene_name, feature = best
                genes.append(gene_name or gene_id); features.append(feature); distances.append(int(dist)); within.append(True)
        df["NearestGene"] = genes
        df["NearestFeature"] = features
        df["DistanceToTSS"] = distances
        df["WithinWindow"] = within
        self._ensure_parent(out_csv)
        df.to_csv(out_csv, index=False)
        _emit(log_fn, f"[ANNOT] Saved: {out_csv}")
        return out_csv

    # Backward-compatible SAIGE helpers
    def _load_pheno_3col(self, pheno_file: str) -> pd.DataFrame:
        df = self._normalize_pheno_table(pheno_file)
        traits = [c for c in df.columns if c not in ("FID", "IID")]
        if len(traits) != 1:
            raise ValueError("Expected exactly one phenotype column.")
        return df.rename(columns={traits[0]: "y"})[["FID", "IID", "y"]]

    def _load_covariates(self, cov_file: str) -> pd.DataFrame:
        return self._normalize_covar_table(cov_file)


__all__ = [
    "GWAS",
    "GWASError",
    "FoldGenotypePreprocessor",
]