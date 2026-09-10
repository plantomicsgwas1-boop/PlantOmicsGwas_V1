from __future__ import annotations

import os
from typing import Any, Callable, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import f as f_dist
from scipy.stats import fisher_exact, mannwhitneyu, norm, t as t_dist, ttest_ind


LogFn = Optional[Callable[[str], None]]


PANGWAS_ALGORITHMS: Dict[str, Dict[str, Dict[str, str]]] = {
    "baseline": {
        "ttest": {
            "label": "Baseline • T-test (Welch)",
            "desc": "Two-sample Welch t-test between PAV=1 and PAV=0.",
        },
        "wilcoxon": {
            "label": "Baseline • Mann–Whitney U",
            "desc": "Two-sided non-parametric rank test between PAV=1 and PAV=0.",
        },
        "fisher": {
            "label": "Baseline • Fisher Exact (Binary Trait)",
            "desc": "Two-sided Fisher exact test on PAV versus binary phenotype.",
        },
    },
    "glm": {
        "ols": {
            "label": "GLM • Linear Regression (OLS) + covariates",
            "desc": "Continuous-trait association using y ~ PAV + covariates.",
        },
        "logistic": {
            "label": "GLM • Logistic Regression + covariates",
            "desc": "Binary-trait association using logit(y) ~ PAV + covariates.",
        },
    },
    "lmm": {
        "emmax": {
            "label": "LMM • Kinship Mixed Model (EMMAX-style REML)",
            "desc": "Mixed-model association using REML-estimated variance components and kinship correction.",
        }
    },
}


class PanGWASError(RuntimeError):
    """Raised when a panGWAS analysis cannot be performed reliably."""


def _emit(log: LogFn, message: str) -> None:
    if log is not None:
        log(message)


def list_pangwas_algorithms() -> List[Tuple[str, str, str]]:
    out: List[Tuple[str, str, str]] = []
    for category, methods in PANGWAS_ALGORITHMS.items():
        for method, meta in methods.items():
            out.append((category, method, meta["label"]))
    return out


def _read_table_auto(path: str) -> pd.DataFrame:
    if not path or not os.path.isfile(path):
        raise FileNotFoundError(f"Table not found: {path}")

    try:
        df = pd.read_csv(path, sep=None, engine="python")
    except Exception as exc:
        raise PanGWASError(f"Failed to read table '{path}': {exc}") from exc

    if df.empty or len(df.columns) < 2:
        raise PanGWASError(
            f"Could not detect a valid delimited table in '{path}'. "
            "Expected at least a sample-ID column and one data column."
        )

    return df


def _validate_unique_ids(ids: pd.Index, source: str) -> None:
    values = ids.astype(str)
    duplicated = values[values.duplicated()].unique().tolist()

    if duplicated:
        preview = ", ".join(duplicated[:10])
        raise ValueError(f"Duplicate sample IDs in {source}: {preview}")


def load_phenotype(pheno_path: str, trait: str) -> pd.Series:
    df = _read_table_auto(pheno_path)

    if trait not in df.columns:
        raise ValueError(f"Trait '{trait}' not found. Available: {list(df.columns)}")

    sid = df["IID"].astype(str) if "IID" in df.columns else df.iloc[:, 0].astype(str)
    _validate_unique_ids(pd.Index(sid), "phenotype file")

    y = pd.to_numeric(df[trait], errors="coerce")
    result = pd.Series(y.values, index=pd.Index(sid.values, name="Sample"), name=trait)
    return result.dropna()


def load_covariates(covar_path: str) -> pd.DataFrame:
    df = _read_table_auto(covar_path)

    if "IID" in df.columns:
        sid = df["IID"].astype(str)
        cov = df.drop(columns=["IID"]).copy()
    else:
        sid = df.iloc[:, 0].astype(str)
        cov = df.iloc[:, 1:].copy()

    _validate_unique_ids(pd.Index(sid), "covariate file")

    if cov.shape[1] == 0:
        raise ValueError("Covariate file contains no covariate columns.")

    cov = cov.apply(pd.to_numeric, errors="coerce")
    cov.index = pd.Index(sid.values, name="Sample")
    return cov.dropna(axis=0, how="any")


def _align_inputs(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
) -> Tuple[pd.DataFrame, np.ndarray, Optional[np.ndarray], List[str]]:
    if not isinstance(pav, pd.DataFrame):
        raise TypeError("pav must be a pandas DataFrame.")

    if not isinstance(y, pd.Series):
        raise TypeError("y must be a pandas Series.")

    if pav.empty:
        raise ValueError("PAV matrix is empty.")

    pav = pav.copy()
    y = y.copy()

    pav.index = pav.index.astype(str)
    y.index = y.index.astype(str)

    _validate_unique_ids(pav.index, "PAV matrix")
    _validate_unique_ids(y.index, "phenotype")

    if pav.columns.duplicated().any():
        duplicated = pav.columns[pav.columns.duplicated()].astype(str).unique().tolist()
        raise ValueError(f"Duplicate marker IDs in PAV matrix: {', '.join(duplicated[:10])}")

    pav = pav.apply(pd.to_numeric, errors="coerce")
    y = pd.to_numeric(y, errors="coerce").dropna()

    common = pav.index.intersection(y.index)

    cov = None
    if covariates is not None:
        if not isinstance(covariates, pd.DataFrame):
            raise TypeError("covariates must be a pandas DataFrame.")

        covariates = covariates.copy()
        covariates.index = covariates.index.astype(str)
        _validate_unique_ids(covariates.index, "covariates")

        covariates = covariates.apply(pd.to_numeric, errors="coerce").dropna(axis=0, how="any")
        common = common.intersection(covariates.index)

    common = list(common)

    if len(common) < 5:
        raise ValueError(f"Not enough overlapping samples. Overlap={len(common)}")

    Xpav = pav.loc[common].copy()
    yy = y.loc[common].astype(float).to_numpy()
    sample_ids = list(map(str, common))

    if covariates is not None:
        cov = covariates.loc[common].astype(float).to_numpy()

    if not np.all(np.isfinite(yy)):
        raise ValueError("Phenotype contains non-finite values after alignment.")

    if cov is not None and not np.all(np.isfinite(cov)):
        raise ValueError("Covariates contain non-finite values after alignment.")

    return Xpav, yy, cov, sample_ids


def _prepare_fixed_effects(covariates: Optional[np.ndarray], n: int) -> np.ndarray:
    if covariates is None:
        D = np.ones((n, 1), dtype=float)
    else:
        C = np.asarray(covariates, dtype=float)

        if C.ndim == 1:
            C = C.reshape(-1, 1)

        if C.shape[0] != n:
            raise ValueError("Covariate row count does not match sample count.")

        if not np.all(np.isfinite(C)):
            raise ValueError("Covariates contain non-finite values.")

        D = np.column_stack([np.ones(n, dtype=float), C])

    if np.linalg.matrix_rank(D) < D.shape[1]:
        raise ValueError("Fixed-effect design matrix is rank deficient.")

    if n <= D.shape[1] + 1:
        raise ValueError(
            f"Insufficient samples for the requested fixed effects: "
            f"n={n}, fixed_effects={D.shape[1]}."
        )

    return D


def _binary_case_vector(values: np.ndarray, case_value: Any = None) -> Tuple[np.ndarray, Any]:
    values = np.asarray(values)
    uniq = list(pd.unique(values))

    if len(uniq) != 2:
        raise ValueError(f"Binary-trait analysis requires exactly two phenotype values; found {uniq}.")

    if case_value is None:
        numeric = set(float(v) for v in uniq)

        if numeric == {0.0, 1.0}:
            case_value = next(v for v in uniq if float(v) == 1.0)
        else:
            raise ValueError(
                "Binary phenotype is not encoded as 0/1. Specify case_value explicitly "
                "to avoid reversing case/control interpretation."
            )

    if case_value not in uniq:
        raise ValueError(f"case_value={case_value!r} is not present in phenotype values {uniq}.")

    return (values == case_value).astype(float), case_value


def _marker_mask_and_counts(
    marker: pd.Series,
    max_missingness: float,
    min_presence_count: int,
    min_absence_count: int,
) -> Tuple[np.ndarray, int, int, float]:
    g = pd.to_numeric(marker, errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(g)

    if np.any(valid & ~np.isin(g, [0.0, 1.0])):
        raise ValueError(f"Marker '{marker.name}' contains values other than 0, 1 or missing.")

    missing_rate = float(1.0 - np.mean(valid))
    present = int(np.sum(g[valid] == 1.0))
    absent = int(np.sum(g[valid] == 0.0))

    if missing_rate > max_missingness:
        return valid, present, absent, missing_rate

    if present < min_presence_count or absent < min_absence_count:
        return valid, present, absent, missing_rate

    return valid, present, absent, missing_rate


def _passes_marker_qc(
    present: int,
    absent: int,
    missing_rate: float,
    max_missingness: float,
    min_presence_count: int,
    min_absence_count: int,
) -> bool:
    return (
        missing_rate <= max_missingness
        and present >= min_presence_count
        and absent >= min_absence_count
    )


def _adjust_pvalues(df: pd.DataFrame, alpha: float = 0.05) -> pd.DataFrame:
    result = df.copy()

    result["p_bonferroni"] = np.nan
    result["p_fdr_bh"] = np.nan
    result["significant_bonferroni"] = False
    result["significant_fdr"] = False

    if "p_value" not in result.columns or result.empty:
        return result

    p = pd.to_numeric(result["p_value"], errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(p) & (p >= 0.0) & (p <= 1.0)
    indices = np.where(valid)[0]

    if len(indices) == 0:
        return result

    pv = p[indices]
    m = len(pv)

    bonf = np.minimum(pv * m, 1.0)

    order = np.argsort(pv)
    ranked = pv[order]
    adjusted = ranked * m / np.arange(1, m + 1, dtype=float)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)

    bh = np.empty(m, dtype=float)
    bh[order] = adjusted

    result.loc[result.index[indices], "p_bonferroni"] = bonf
    result.loc[result.index[indices], "p_fdr_bh"] = bh
    result.loc[result.index[indices], "significant_bonferroni"] = bonf <= alpha
    result.loc[result.index[indices], "significant_fdr"] = bh <= alpha

    return result


def _finalize_results(rows: List[Dict[str, Any]], alpha: float) -> pd.DataFrame:
    if not rows:
        return _adjust_pvalues(pd.DataFrame(columns=["marker", "p_value"]), alpha)

    df = pd.DataFrame(rows)
    df = _adjust_pvalues(df, alpha)

    if "p_value" in df.columns:
        df = df.sort_values("p_value", na_position="last").reset_index(drop=True)

    return df


def pangwas_ttest(
    pav: pd.DataFrame,
    y: pd.Series,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
) -> pd.DataFrame:
    X, yy, _, _ = _align_inputs(pav, y)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g = X[marker].to_numpy(dtype=float)[valid]
        yv = yy[valid]

        grp1 = yv[g == 1.0]
        grp0 = yv[g == 0.0]

        stat, p = ttest_ind(grp1, grp0, equal_var=False, nan_policy="raise")

        if not np.isfinite(p):
            continue

        rows.append({
            "marker": str(marker),
            "method": "welch_ttest",
            "p_value": float(p),
            "effect": float(np.mean(grp1) - np.mean(grp0)),
            "effect_type": "mean_difference",
            "statistic": float(stat),
            "n": int(len(yv)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
        })

    return _finalize_results(rows, alpha)


def pangwas_wilcoxon(
    pav: pd.DataFrame,
    y: pd.Series,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
) -> pd.DataFrame:
    X, yy, _, _ = _align_inputs(pav, y)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g = X[marker].to_numpy(dtype=float)[valid]
        yv = yy[valid]

        grp1 = yv[g == 1.0]
        grp0 = yv[g == 0.0]

        stat, p = mannwhitneyu(grp1, grp0, alternative="two-sided", method="auto")

        if not np.isfinite(p):
            continue

        rows.append({
            "marker": str(marker),
            "method": "mannwhitney",
            "p_value": float(p),
            "effect": float(np.median(grp1) - np.median(grp0)),
            "effect_type": "median_difference",
            "statistic": float(stat),
            "n": int(len(yv)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
        })

    return _finalize_results(rows, alpha)


def pangwas_fisher_exact(
    pav: pd.DataFrame,
    y: pd.Series,
    case_value: Any = None,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
) -> pd.DataFrame:
    X, yy_raw, _, _ = _align_inputs(pav, y)
    yy, resolved_case = _binary_case_vector(yy_raw, case_value)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g = X[marker].to_numpy(dtype=float)[valid]
        yv = yy[valid]

        a = int(np.sum((g == 1.0) & (yv == 1.0)))
        b = int(np.sum((g == 1.0) & (yv == 0.0)))
        c = int(np.sum((g == 0.0) & (yv == 1.0)))
        d = int(np.sum((g == 0.0) & (yv == 0.0)))

        odds_ratio, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")

        rows.append({
            "marker": str(marker),
            "method": "fisher_exact",
            "p_value": float(p),
            "effect": float(odds_ratio),
            "effect_type": "odds_ratio",
            "odds_ratio": float(odds_ratio),
            "n": int(len(g)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
            "case_value": resolved_case,
            "present_cases": a,
            "present_controls": b,
            "absent_cases": c,
            "absent_controls": d,
        })

    return _finalize_results(rows, alpha)


def pangwas_glm_ols(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
) -> pd.DataFrame:
    X, yy, C, _ = _align_inputs(pav, y, covariates)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g = X[marker].to_numpy(dtype=float)[valid]
        yv = yy[valid]
        Cv = C[valid] if C is not None else None
        fixed = _prepare_fixed_effects(Cv, len(yv))
        D = np.column_stack([fixed, g])

        rank = np.linalg.matrix_rank(D)
        df_resid = len(yv) - rank

        if rank < D.shape[1] or df_resid <= 0:
            continue

        beta, _, _, _ = np.linalg.lstsq(D, yv, rcond=None)
        resid = yv - D @ beta
        rss = float(resid @ resid)
        s2 = rss / df_resid

        XtX_inv = np.linalg.inv(D.T @ D)
        marker_index = D.shape[1] - 1
        variance = s2 * XtX_inv[marker_index, marker_index]

        if not np.isfinite(variance) or variance <= 0:
            continue

        se = float(np.sqrt(variance))
        effect = float(beta[marker_index])
        statistic = effect / se
        p = float(2.0 * t_dist.sf(abs(statistic), df=df_resid))

        rows.append({
            "marker": str(marker),
            "method": "ols",
            "p_value": p,
            "effect": effect,
            "effect_type": "beta",
            "beta": effect,
            "se": se,
            "statistic": float(statistic),
            "df": int(df_resid),
            "n": int(len(yv)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
        })

    return _finalize_results(rows, alpha)


def _fit_logistic_irls(
    D: np.ndarray,
    y: np.ndarray,
    max_iter: int = 100,
    tolerance: float = 1e-8,
) -> Tuple[np.ndarray, np.ndarray, bool]:
    beta = np.zeros(D.shape[1], dtype=float)
    converged = False

    for _ in range(max_iter):
        eta = np.clip(D @ beta, -35.0, 35.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        W = mu * (1.0 - mu)

        if np.any(W < 1e-12):
            break

        score = D.T @ (y - mu)
        hessian = D.T @ (D * W[:, None])

        if np.linalg.matrix_rank(hessian) < hessian.shape[0]:
            break

        step = np.linalg.solve(hessian, score)
        beta_new = beta + step

        if not np.all(np.isfinite(beta_new)):
            break

        if np.max(np.abs(step)) < tolerance:
            beta = beta_new
            converged = True
            break

        beta = beta_new

        if np.max(np.abs(beta)) > 25.0:
            break

    eta = np.clip(D @ beta, -35.0, 35.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    W = mu * (1.0 - mu)
    hessian = D.T @ (D * W[:, None])

    return beta, hessian, converged


def pangwas_glm_logistic(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    case_value: Any = None,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
    max_iter: int = 100,
    tolerance: float = 1e-8,
) -> pd.DataFrame:
    X, yy_raw, C, _ = _align_inputs(pav, y, covariates)
    yy, resolved_case = _binary_case_vector(yy_raw, case_value)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g = X[marker].to_numpy(dtype=float)[valid]
        yv = yy[valid]
        Cv = C[valid] if C is not None else None

        if len(np.unique(yv)) != 2:
            continue

        fixed = _prepare_fixed_effects(Cv, len(yv))
        D = np.column_stack([fixed, g])

        if np.linalg.matrix_rank(D) < D.shape[1]:
            continue

        beta, hessian, converged = _fit_logistic_irls(
            D, yv, max_iter=max_iter, tolerance=tolerance
        )

        marker_index = D.shape[1] - 1

        if not converged:
            continue

        if np.max(np.abs(beta)) > 20.0:
            continue

        if np.linalg.matrix_rank(hessian) < hessian.shape[0]:
            continue

        covb = np.linalg.inv(hessian)
        variance = covb[marker_index, marker_index]

        if not np.isfinite(variance) or variance <= 0:
            continue

        se = float(np.sqrt(variance))
        effect = float(beta[marker_index])
        statistic = effect / se
        p = float(2.0 * norm.sf(abs(statistic)))

        odds_ratio = float(np.exp(np.clip(effect, -700.0, 700.0)))

        rows.append({
            "marker": str(marker),
            "method": "logistic",
            "p_value": p,
            "effect": effect,
            "effect_type": "log_odds_beta",
            "beta": effect,
            "odds_ratio": odds_ratio,
            "se": se,
            "statistic": float(statistic),
            "n": int(len(yv)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
            "case_value": resolved_case,
            "converged": True,
        })

    return _finalize_results(rows, alpha)


def compute_kinship_from_pav(
    pav: pd.DataFrame,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
) -> pd.DataFrame:
    if not isinstance(pav, pd.DataFrame) or pav.empty:
        raise ValueError("A non-empty PAV DataFrame is required to compute kinship.")

    X = pav.copy()
    X.index = X.index.astype(str)
    _validate_unique_ids(X.index, "PAV matrix")

    X = X.apply(pd.to_numeric, errors="coerce")
    retained: List[np.ndarray] = []

    for marker in X.columns:
        g = X[marker].to_numpy(dtype=float)
        valid = np.isfinite(g)

        if np.any(valid & ~np.isin(g, [0.0, 1.0])):
            raise ValueError(f"Marker '{marker}' contains values other than 0, 1 or missing.")

        missing_rate = float(1.0 - np.mean(valid))
        present = int(np.sum(g[valid] == 1.0))
        absent = int(np.sum(g[valid] == 0.0))

        if not _passes_marker_qc(
            present, absent, missing_rate,
            max_missingness, min_presence_count, min_absence_count
        ):
            continue

        p = float(np.mean(g[valid]))

        if p <= 0.0 or p >= 1.0:
            continue

        g = g.copy()
        g[~valid] = p

        scale = np.sqrt(p * (1.0 - p))

        if not np.isfinite(scale) or scale <= 0:
            continue

        retained.append((g - p) / scale)

    if not retained:
        raise PanGWASError("No PAV markers passed QC for kinship construction.")

    Z = np.column_stack(retained)
    K = (Z @ Z.T) / Z.shape[1]
    K = 0.5 * (K + K.T)

    trace_mean = float(np.trace(K) / K.shape[0])

    if not np.isfinite(trace_mean) or trace_mean <= 0:
        raise PanGWASError("Computed PAV kinship matrix has invalid scale.")

    K /= trace_mean

    return pd.DataFrame(K, index=X.index.copy(), columns=X.index.copy())


def _prepare_kinship(
    kinship: Optional[Union[pd.DataFrame, np.ndarray]],
    pav: pd.DataFrame,
    sample_ids: Sequence[str],
    max_missingness: float,
    min_presence_count: int,
    min_absence_count: int,
) -> np.ndarray:
    sample_ids = list(map(str, sample_ids))

    if kinship is None:
        Kdf = compute_kinship_from_pav(
            pav,
            max_missingness=max_missingness,
            min_presence_count=min_presence_count,
            min_absence_count=min_absence_count,
        )
        K = Kdf.loc[sample_ids, sample_ids].to_numpy(dtype=float)

    elif isinstance(kinship, pd.DataFrame):
        Kdf = kinship.copy()
        Kdf.index = Kdf.index.astype(str)
        Kdf.columns = Kdf.columns.astype(str)

        _validate_unique_ids(Kdf.index, "kinship rows")
        _validate_unique_ids(pd.Index(Kdf.columns), "kinship columns")

        missing_rows = [sid for sid in sample_ids if sid not in Kdf.index]
        missing_cols = [sid for sid in sample_ids if sid not in Kdf.columns]

        if missing_rows or missing_cols:
            missing = sorted(set(missing_rows + missing_cols))
            raise ValueError(f"Kinship matrix is missing samples: {', '.join(missing[:10])}")

        K = Kdf.loc[sample_ids, sample_ids].to_numpy(dtype=float)

    else:
        K = np.asarray(kinship, dtype=float)

        if K.shape != (len(sample_ids), len(sample_ids)):
            raise ValueError(
                f"Kinship ndarray must have shape {(len(sample_ids), len(sample_ids))}; "
                f"received {K.shape}."
            )

    if K.ndim != 2 or K.shape[0] != K.shape[1]:
        raise ValueError("Kinship matrix must be square.")

    if not np.all(np.isfinite(K)):
        raise ValueError("Kinship matrix contains NaN or infinite values.")

    scale = max(float(np.max(np.abs(K))), 1.0)

    if not np.allclose(K, K.T, atol=1e-8 * scale, rtol=1e-8):
        raise ValueError("Kinship matrix is not symmetric.")

    K = 0.5 * (K + K.T)

    eigvals = np.linalg.eigvalsh(K)
    tolerance = max(1e-8, 1e-8 * float(np.max(np.abs(eigvals))))

    if float(np.min(eigvals)) < -tolerance:
        raise ValueError(
            f"Kinship matrix is not positive semi-definite; "
            f"minimum eigenvalue={float(np.min(eigvals)):.6g}."
        )

    if np.min(eigvals) < 0:
        w, U = np.linalg.eigh(K)
        w = np.clip(w, 0.0, None)
        K = (U * w) @ U.T
        K = 0.5 * (K + K.T)

    trace_mean = float(np.trace(K) / K.shape[0])

    if not np.isfinite(trace_mean) or trace_mean <= 0:
        raise ValueError("Kinship matrix has zero or invalid average diagonal.")

    return K / trace_mean


def _reml_profile_objective(
    log_delta: float,
    eigenvalues: np.ndarray,
    Uy: np.ndarray,
    UX: np.ndarray,
) -> float:
    delta = float(np.exp(log_delta))
    d = eigenvalues + delta

    if np.any(d <= 0) or not np.all(np.isfinite(d)):
        return np.inf

    Vinv_X = UX / d[:, None]
    XtVinvX = UX.T @ Vinv_X

    sign, logdet_fixed = np.linalg.slogdet(XtVinvX)

    if sign <= 0 or np.linalg.matrix_rank(XtVinvX) < XtVinvX.shape[0]:
        return np.inf

    beta = np.linalg.solve(XtVinvX, UX.T @ (Uy / d))
    residual = Uy - UX @ beta
    rss = float(np.sum((residual * residual) / d))
    df = len(Uy) - UX.shape[1]

    if df <= 0 or rss <= 0 or not np.isfinite(rss):
        return np.inf

    logdet_v = float(np.sum(np.log(d)))

    return 0.5 * (
        logdet_v
        + logdet_fixed
        + df * np.log(rss / df)
    )


def _estimate_reml_delta(
    K: np.ndarray,
    y: np.ndarray,
    fixed: np.ndarray,
    log_delta_bounds: Tuple[float, float] = (-12.0, 12.0),
) -> Dict[str, Any]:
    eigenvalues, U = np.linalg.eigh(K)
    eigenvalues = np.clip(eigenvalues, 0.0, None)

    Uy = U.T @ y
    UX = U.T @ fixed

    lower, upper = map(float, log_delta_bounds)

    if lower >= upper:
        raise ValueError("Invalid REML log-delta bounds.")

    result = minimize_scalar(
        _reml_profile_objective,
        bounds=(lower, upper),
        args=(eigenvalues, Uy, UX),
        method="bounded",
        options={"xatol": 1e-6, "maxiter": 500},
    )

    if not result.success or not np.isfinite(result.fun):
        raise PanGWASError(f"REML variance-component optimization failed: {result.message}")

    delta = float(np.exp(result.x))
    d = eigenvalues + delta
    Vinv_X = UX / d[:, None]
    XtVinvX = UX.T @ Vinv_X

    if np.linalg.matrix_rank(XtVinvX) < XtVinvX.shape[0]:
        raise PanGWASError("Null mixed-model fixed-effect matrix is singular.")

    beta = np.linalg.solve(XtVinvX, UX.T @ (Uy / d))
    residual = Uy - UX @ beta
    rss = float(np.sum((residual * residual) / d))
    df = len(y) - fixed.shape[1]

    if df <= 0 or rss <= 0:
        raise PanGWASError("Invalid residual degrees of freedom in REML model.")

    sigma_g2 = rss / df
    sigma_e2 = delta * sigma_g2

    return {
        "delta": delta,
        "sigma_g2": float(sigma_g2),
        "sigma_e2": float(sigma_e2),
        "eigenvalues": eigenvalues,
        "eigenvectors": U,
        "objective": float(result.fun),
    }


def _gls_marker_test(
    y: np.ndarray,
    fixed: np.ndarray,
    marker: np.ndarray,
    K: np.ndarray,
    delta: float,
) -> Optional[Dict[str, float]]:
    n = len(y)
    D0 = fixed
    D1 = np.column_stack([fixed, marker])

    if np.linalg.matrix_rank(D1) < D1.shape[1]:
        return None

    df1 = n - D1.shape[1]

    if df1 <= 0:
        return None

    w, U = np.linalg.eigh(K)
    w = np.clip(w, 0.0, None)
    d = w + delta

    if np.any(d <= 0):
        return None

    Uy = U.T @ y
    UX0 = U.T @ D0
    UX1 = U.T @ D1

    def fit(UX: np.ndarray) -> Tuple[np.ndarray, float, np.ndarray]:
        XtVinvX = UX.T @ (UX / d[:, None])

        if np.linalg.matrix_rank(XtVinvX) < XtVinvX.shape[0]:
            raise np.linalg.LinAlgError("Singular GLS design.")

        cov_unscaled = np.linalg.inv(XtVinvX)
        beta = cov_unscaled @ (UX.T @ (Uy / d))
        residual = Uy - UX @ beta
        rss = float(np.sum((residual * residual) / d))
        return beta, rss, cov_unscaled

    try:
        _, rss0, _ = fit(UX0)
        beta1, rss1, cov1 = fit(UX1)
    except np.linalg.LinAlgError:
        return None

    if not np.isfinite(rss0) or not np.isfinite(rss1) or rss1 <= 0:
        return None

    numerator = max(rss0 - rss1, 0.0)
    f_stat = numerator / (rss1 / df1)
    p = float(f_dist.sf(f_stat, 1, df1))

    marker_index = D1.shape[1] - 1
    residual_scale = rss1 / df1
    variance = residual_scale * cov1[marker_index, marker_index]

    if not np.isfinite(variance) or variance <= 0:
        return None

    se = float(np.sqrt(variance))
    effect = float(beta1[marker_index])

    return {
        "effect": effect,
        "se": se,
        "f_statistic": float(f_stat),
        "p_value": p,
        "df_den": int(df1),
    }


def pangwas_lmm_emmax(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    kinship: Optional[Union[pd.DataFrame, np.ndarray]] = None,
    max_missingness: float = 0.20,
    min_presence_count: int = 2,
    min_absence_count: int = 2,
    alpha: float = 0.05,
    log_delta_bounds: Tuple[float, float] = (-12.0, 12.0),
    log: LogFn = None,
) -> pd.DataFrame:
    X, yy, C, sample_ids = _align_inputs(pav, y, covariates)
    fixed = _prepare_fixed_effects(C, len(yy))

    K = _prepare_kinship(
        kinship,
        X,
        sample_ids,
        max_missingness=max_missingness,
        min_presence_count=min_presence_count,
        min_absence_count=min_absence_count,
    )

    null_model = _estimate_reml_delta(
        K,
        yy,
        fixed,
        log_delta_bounds=log_delta_bounds,
    )

    delta = null_model["delta"]

    _emit(
        log,
        "[panGWAS] EMMAX-style null model fitted: "
        f"delta={delta:.6g}, sigma_g2={null_model['sigma_g2']:.6g}, "
        f"sigma_e2={null_model['sigma_e2']:.6g}",
    )

    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count
        )

        if not _passes_marker_qc(
            n1, n0, missing_rate, max_missingness, min_presence_count, min_absence_count
        ):
            continue

        g_full = X[marker].to_numpy(dtype=float)

        if np.all(valid):
            yv = yy
            Cv = fixed
            Kv = K
            gv = g_full
        else:
            yv = yy[valid]
            Cv = fixed[valid]
            Kv = K[np.ix_(valid, valid)]
            gv = g_full[valid]

            if len(yv) <= Cv.shape[1] + 1:
                continue

        test = _gls_marker_test(yv, Cv, gv, Kv, delta)

        if test is None or not np.isfinite(test["p_value"]):
            continue

        rows.append({
            "marker": str(marker),
            "method": "emmax_reml",
            "p_value": test["p_value"],
            "effect": test["effect"],
            "effect_type": "beta",
            "beta": test["effect"],
            "se": test["se"],
            "statistic": test["f_statistic"],
            "df": test["df_den"],
            "n": int(np.sum(valid)),
            "n_present": int(n1),
            "n_absent": int(n0),
            "missing_rate": missing_rate,
            "delta": float(delta),
            "sigma_g2": float(null_model["sigma_g2"]),
            "sigma_e2": float(null_model["sigma_e2"]),
        })

    results = _finalize_results(rows, alpha)

    results.attrs["lmm_null_model"] = {
        "delta": float(delta),
        "sigma_g2": float(null_model["sigma_g2"]),
        "sigma_e2": float(null_model["sigma_e2"]),
        "reml_objective": float(null_model["objective"]),
        "kinship_source": "external" if kinship is not None else "standardized_pav",
    }

    return results


def run_pangwas(
    pav: pd.DataFrame,
    y: pd.Series,
    category: str,
    method: str,
    covariates: Optional[pd.DataFrame] = None,
    kinship: Optional[Union[pd.DataFrame, np.ndarray]] = None,
    extra: Optional[Dict[str, Any]] = None,
) -> pd.DataFrame:
    category = str(category).lower().strip()
    method = str(method).lower().strip()
    extra = dict(extra or {})

    max_missingness = float(extra.get("max_marker_missingness", 0.20))
    min_presence_count = int(extra.get("min_presence_count", 2))
    min_absence_count = int(extra.get("min_absence_count", 2))
    alpha = float(extra.get("alpha", 0.05))
    case_value = extra.get("case_value", None)
    log = extra.get("log", None)

    if not 0.0 <= max_missingness < 1.0:
        raise ValueError("max_marker_missingness must be >= 0 and < 1.")

    if min_presence_count < 1 or min_absence_count < 1:
        raise ValueError("min_presence_count and min_absence_count must be >= 1.")

    if not 0.0 < alpha < 1.0:
        raise ValueError("alpha must be between 0 and 1.")

    common = {
        "max_missingness": max_missingness,
        "min_presence_count": min_presence_count,
        "min_absence_count": min_absence_count,
        "alpha": alpha,
    }

    if category == "baseline":
        if method == "ttest":
            return pangwas_ttest(pav, y, **common)

        if method == "wilcoxon":
            return pangwas_wilcoxon(pav, y, **common)

        if method == "fisher":
            return pangwas_fisher_exact(
                pav,
                y,
                case_value=case_value,
                **common,
            )

    if category == "glm":
        if method == "ols":
            return pangwas_glm_ols(
                pav,
                y,
                covariates=covariates,
                **common,
            )

        if method == "logistic":
            return pangwas_glm_logistic(
                pav,
                y,
                covariates=covariates,
                case_value=case_value,
                max_iter=int(extra.get("logistic_max_iter", 100)),
                tolerance=float(extra.get("logistic_tolerance", 1e-8)),
                **common,
            )

    if category == "lmm" and method == "emmax":
        bounds = extra.get("log_delta_bounds", (-12.0, 12.0))

        if not isinstance(bounds, (list, tuple)) or len(bounds) != 2:
            raise ValueError("log_delta_bounds must contain exactly two values.")

        return pangwas_lmm_emmax(
            pav,
            y,
            covariates=covariates,
            kinship=kinship,
            log_delta_bounds=(float(bounds[0]), float(bounds[1])),
            log=log,
            **common,
        )

    raise ValueError(f"Unknown panGWAS configuration: {category}/{method}")