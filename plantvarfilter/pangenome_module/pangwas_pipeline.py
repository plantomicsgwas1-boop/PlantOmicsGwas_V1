from __future__ import annotations

import os
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from scipy.stats import f as f_dist
from scipy.stats import chi2, fisher_exact, mannwhitneyu, norm, t as t_dist, ttest_ind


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


# Minimum number of samples that carry (and that lack) a marker for it to be
# tested or used in the kinship. Markers seen in only two or three samples give
# unstable tests and spurious hits, so five is the default.
DEFAULT_MIN_COUNT = 5

# PLINK convention for a missing phenotype.
PLINK_MISSING_PHENOTYPE = -9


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
    y = y.mask(y == PLINK_MISSING_PHENOTYPE)  # -9 means missing, as in PLINK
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
    binary: bool = True,
) -> Tuple[np.ndarray, int, int, float]:
    """Observed mask, carrier/non-carrier counts and missing rate of a marker.

    With ``binary=False`` (regression models) non-negative allele dosages
    are accepted; samples with a value above 0 count as carriers.
    """
    g = pd.to_numeric(marker, errors="coerce").to_numpy(dtype=float)
    valid = np.isfinite(g)

    if binary:
        if np.any(valid & ~np.isin(g, [0.0, 1.0])):
            raise ValueError(f"Marker '{marker.name}' contains values other than 0, 1 or missing.")
    elif np.any(valid & (g < 0.0)):
        raise ValueError(f"Marker '{marker.name}' contains negative values.")

    missing_rate = float(1.0 - np.mean(valid))
    present = int(np.sum(g[valid] > 0.0))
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
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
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
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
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
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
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
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
    alpha: float = 0.05,
    sites: Union[None, bool, str, Mapping[str, str]] = None,
) -> pd.DataFrame:
    """Linear regression per marker for a continuous trait.

    With ``sites`` (see :func:`_resolve_sites`) the alleles of each site are
    also tested jointly by an F-test, so a multi-allelic locus is tested as
    one allelic series; the site table is in ``result.attrs["site_tests"]``.
    """
    X, yy, C, _ = _align_inputs(pav, y, covariates)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count,
            binary=False,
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

    results = _finalize_results(rows, alpha)

    site_of = _resolve_sites([str(m) for m in X.columns], sites)
    if site_of is not None:
        tested = {r["marker"]: r["p_value"] for r in rows}
        site_alleles: Dict[str, List[str]] = {}
        for m in X.columns:
            if str(m) in tested and str(m) in site_of:
                site_alleles.setdefault(site_of[str(m)], []).append(str(m))

        def ols_site(alleles: List[str]) -> Optional[Dict[str, float]]:
            G = X[alleles].to_numpy(dtype=float)
            valid = np.all(np.isfinite(G), axis=1)
            Cv = C[valid] if C is not None else None
            fixed_v = _prepare_fixed_effects(Cv, int(valid.sum()))
            return _joint_f_test(yy[valid], fixed_v, np.ones(int(valid.sum())), G[valid])

        results.attrs["site_tests"] = _finalize_sites(
            _site_rows(site_alleles, tested, ols_site, "ols_site_joint"), alpha)

    return results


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


def _firth_penalized_loglik(D: np.ndarray, y: np.ndarray, beta: np.ndarray) -> float:
    eta = np.clip(D @ beta, -35.0, 35.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    W = mu * (1.0 - mu)
    sign, logdet = np.linalg.slogdet(D.T @ (D * W[:, None]))
    if sign <= 0:
        return -np.inf
    ll = float(np.sum(y * eta - np.logaddexp(0.0, eta)))
    return ll + 0.5 * float(logdet)


def _fit_firth(
    D: np.ndarray,
    y: np.ndarray,
    fixed_zero: Optional[int] = None,
    max_iter: int = 100,
    tolerance: float = 1e-8,
) -> Tuple[np.ndarray, float, np.ndarray, bool]:
    """Firth (1993) bias-reduced logistic regression.

    Maximises l(b) + 0.5 log|I(b)| by Newton steps on the modified score
    X'(y - mu + h(0.5 - mu)) with step halving. With ``fixed_zero`` the
    coefficient at that index is held at 0 while the penalty still uses the
    full design, which is the restricted fit of the penalized likelihood-ratio
    test (Heinze & Schemper 2002, as in R logistf).
    Returns (beta, penalized loglik, covariance, converged).
    """
    p = D.shape[1]
    free = np.array([j for j in range(p) if j != fixed_zero])
    beta = np.zeros(p, dtype=float)
    pll = _firth_penalized_loglik(D, y, beta)
    converged = False

    for _ in range(max_iter):
        eta = np.clip(D @ beta, -35.0, 35.0)
        mu = 1.0 / (1.0 + np.exp(-eta))
        W = mu * (1.0 - mu)
        info = D.T @ (D * W[:, None])
        try:
            info_inv = np.linalg.inv(info)
        except np.linalg.LinAlgError:
            break
        h = np.einsum("ij,jk,ik->i", D, info_inv, D) * W
        score = D.T @ (y - mu + h * (0.5 - mu))
        try:
            step_free = np.linalg.solve(info[np.ix_(free, free)], score[free])
        except np.linalg.LinAlgError:
            break
        step_free = np.clip(step_free, -5.0, 5.0)

        t = 1.0
        while True:
            cand = beta.copy()
            cand[free] += t * step_free
            pll_new = _firth_penalized_loglik(D, y, cand)
            if pll_new >= pll - 1e-12 or t < 1e-4:
                break
            t *= 0.5

        beta, pll_old, pll = cand, pll, pll_new
        if np.max(np.abs(t * step_free)) < tolerance or abs(pll - pll_old) < tolerance * 1e-2:
            converged = np.all(np.isfinite(beta))
            break

    eta = np.clip(D @ beta, -35.0, 35.0)
    mu = 1.0 / (1.0 + np.exp(-eta))
    info = D.T @ (D * (mu * (1.0 - mu))[:, None])
    try:
        cov = np.linalg.inv(info)
    except np.linalg.LinAlgError:
        cov = np.full((p, p), np.nan)
    return beta, float(pll), cov, bool(converged)


def pangwas_glm_logistic(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    case_value: Any = None,
    max_missingness: float = 0.20,
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
    alpha: float = 0.05,
    max_iter: int = 100,
    tolerance: float = 1e-8,
    firth: str = "fallback",
) -> pd.DataFrame:
    """Logistic regression per PAV marker for a binary trait.

    ``firth="fallback"`` (default, as PLINK2 ``firth-fallback``): markers whose
    ordinary maximum-likelihood fit fails (no convergence, quasi-/complete
    separation, |beta| > 20) are refitted with Firth's penalized likelihood
    and tested by the penalized likelihood-ratio test instead of being
    dropped. ``"always"`` uses Firth for every marker; ``"never"`` keeps the
    old behaviour and drops failed markers. The ``firth`` column records
    which fit was used.
    """
    if firth not in ("fallback", "always", "never"):
        raise ValueError("firth must be 'fallback', 'always' or 'never'.")

    X, yy_raw, C, _ = _align_inputs(pav, y, covariates)
    yy, resolved_case = _binary_case_vector(yy_raw, case_value)
    rows: List[Dict[str, Any]] = []

    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count,
            binary=False,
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

        marker_index = D.shape[1] - 1
        use_firth = firth == "always"
        result = None

        if not use_firth:
            beta, hessian, converged = _fit_logistic_irls(
                D, yv, max_iter=max_iter, tolerance=tolerance
            )
            ok = (
                converged
                and np.max(np.abs(beta)) <= 20.0
                and np.linalg.matrix_rank(hessian) == hessian.shape[0]
            )
            if ok:
                variance = np.linalg.inv(hessian)[marker_index, marker_index]
                ok = bool(np.isfinite(variance) and variance > 0)
            if ok:
                se = float(np.sqrt(variance))
                effect = float(beta[marker_index])
                statistic = effect / se
                p = float(2.0 * norm.sf(abs(statistic)))
                result = (effect, se, float(statistic), p)
            elif firth == "fallback":
                use_firth = True

        if use_firth:
            beta, pll_full, cov, conv_full = _fit_firth(
                D, yv, max_iter=max_iter, tolerance=tolerance
            )
            _, pll_null, _, conv_null = _fit_firth(
                D, yv, fixed_zero=marker_index, max_iter=max_iter, tolerance=tolerance
            )
            variance = cov[marker_index, marker_index]
            if conv_full and conv_null and np.isfinite(variance) and variance > 0:
                effect = float(beta[marker_index])
                se = float(np.sqrt(variance))
                lrt = max(0.0, 2.0 * (pll_full - pll_null))
                p = float(chi2.sf(lrt, 1))
                statistic = float(np.sign(effect) * np.sqrt(lrt))
                result = (effect, se, statistic, p)

        if result is None:
            continue

        effect, se, statistic, p = result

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
            "firth": bool(use_firth),
        })

    return _finalize_results(rows, alpha)


def compute_kinship_from_pav(
    pav: pd.DataFrame,
    max_missingness: float = 0.20,
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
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

        if np.any(valid & (g < 0.0)):
            raise ValueError(f"Marker '{marker}' contains negative values.")

        missing_rate = float(1.0 - np.mean(valid))
        present = int(np.sum(g[valid] > 0.0))
        absent = int(np.sum(g[valid] == 0.0))

        if not _passes_marker_qc(
            present, absent, missing_rate,
            max_missingness, min_presence_count, min_absence_count
        ):
            continue

        # Centre and scale by the observed mean and SD. For 0/1 PAV markers
        # the SD equals sqrt(p(1-p)); dosage markers (0..ploidy) are allowed.
        p = float(np.mean(g[valid]))
        scale = float(np.std(g[valid]))

        if not np.isfinite(scale) or scale <= 1e-12:
            continue

        g = g.copy()
        g[~valid] = p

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
    eig: Optional[Tuple[np.ndarray, np.ndarray]] = None,
) -> Optional[Dict[str, float]]:
    n = len(y)
    D0 = fixed
    D1 = np.column_stack([fixed, marker])

    if np.linalg.matrix_rank(D1) < D1.shape[1]:
        return None

    df1 = n - D1.shape[1]

    if df1 <= 0:
        return None

    if eig is None:
        w, U = np.linalg.eigh(K)
    else:
        w, U = eig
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


def _fast_gls_tests(
    null_model: Dict[str, Any],
    y: np.ndarray,
    fixed: np.ndarray,
    G: np.ndarray,
) -> List[Optional[Dict[str, float]]]:
    """GLS F-tests for many complete markers that share one null model.

    Reuses the null-model eigendecomposition (K = U diag(s) U') instead of
    decomposing K once per marker. By the Frisch-Waugh-Lovell theorem, with
    weights W = diag(1 / (s + delta)) in the rotated space and the marker
    residualised on the fixed effects under W, the effect, standard error,
    residual sum of squares and F statistic equal those of the full GLS fit
    done by _gls_marker_test.
    """
    U = null_model["eigenvectors"]
    d = null_model["eigenvalues"] + null_model["delta"]
    w = 1.0 / d

    Uy = U.T @ y
    UX = U.T @ fixed
    UG = U.T @ G

    XtWX_inv = np.linalg.inv(UX.T @ (UX * w[:, None]))
    beta0 = XtWX_inv @ (UX.T @ (Uy * w))
    r_y = Uy - UX @ beta0
    rss0 = float(np.sum(w * r_y * r_y))

    # residualise every marker on the fixed effects (GLS)
    R = UG - UX @ (XtWX_inv @ (UX.T @ (UG * w[:, None])))
    gwg = np.sum(R * R * w[:, None], axis=0)
    gwy = R.T @ (r_y * w)

    n, k = fixed.shape
    df1 = n - k - 1
    scale = max(float(np.max(gwg)), 1.0)
    out: List[Optional[Dict[str, float]]] = []
    for j in range(G.shape[1]):
        if df1 <= 0 or gwg[j] <= 1e-10 * scale:  # marker collinear with fixed effects
            out.append(None)
            continue
        effect = gwy[j] / gwg[j]
        rss1 = rss0 - gwy[j] * effect
        if not np.isfinite(rss1) or rss1 <= 0:
            out.append(None)
            continue
        f_stat = max(rss0 - rss1, 0.0) / (rss1 / df1)
        out.append({
            "effect": float(effect),
            "se": float(np.sqrt((rss1 / df1) / gwg[j])),
            "f_statistic": float(f_stat),
            "p_value": float(f_dist.sf(f_stat, 1, df1)),
            "df_den": int(df1),
        })
    return out


def _resolve_sites(
    markers: Sequence[str],
    sites: Union[None, bool, str, Mapping[str, str]],
) -> Optional[Dict[str, str]]:
    """Site of each allele marker.

    ``sites`` may be a mapping marker -> site (the ``site`` column of the
    VariantPAVBuilder annotation), ``True``/``"auto"`` to take 'CHROM:POS'
    from marker names, or ``None``/``False`` for no site-level tests.
    """
    if sites is None or sites is False:
        return None
    if isinstance(sites, Mapping):
        return {str(m): str(sites[m]) for m in markers if m in sites}
    if sites is True or str(sites).lower() == "auto":
        out = {}
        for m in markers:
            parts = str(m).split(":")
            if len(parts) < 2:
                raise ValueError(f"Cannot derive a site from marker name {m!r}; "
                                 "pass the marker-to-site mapping instead.")
            out[str(m)] = ":".join(parts[:2])
        return out
    raise ValueError("sites must be a marker-to-site mapping, True/'auto', or None.")


def _joint_f_test(
    y_r: np.ndarray,
    X_r: np.ndarray,
    w: np.ndarray,
    G_r: np.ndarray,
) -> Optional[Dict[str, float]]:
    """Joint F-test that all columns of G have zero effect.

    Inputs are already rotated (identity for OLS, the null-model
    eigenvectors for the mixed model) and ``w`` are the observation weights.
    Collinear allele columns are handled by testing the column space of G
    after removing the fixed effects, so df_num is its rank. With a single
    allele the F statistic equals the square of the per-marker t statistic.
    """
    sw = np.sqrt(w)
    A = X_r * sw[:, None]
    b = y_r * sw
    B = G_r * sw[:, None]

    Qx, Rx = np.linalg.qr(A)
    rank_x = int(np.sum(np.abs(np.diag(Rx)) > 1e-10 * max(1.0, np.abs(Rx).max())))
    rb = b - Qx @ (Qx.T @ b)
    RB = B - Qx @ (Qx.T @ B)

    if not np.any(RB):
        return None
    Ub, sv, _ = np.linalg.svd(RB, full_matrices=False)
    keep = sv > 1e-8 * max(float(sv[0]), 1e-300)
    df_num = int(keep.sum())
    df_den = len(b) - rank_x - df_num
    if df_num == 0 or df_den <= 0:
        return None

    proj = Ub[:, keep].T @ rb
    ss_model = float(proj @ proj)
    rss1 = float(rb @ rb) - ss_model
    if not np.isfinite(rss1) or rss1 <= 0:
        return None

    f_stat = (ss_model / df_num) / (rss1 / df_den)
    return {
        "f_statistic": float(f_stat),
        "df_num": df_num,
        "df_den": int(df_den),
        "p_value": float(f_dist.sf(f_stat, df_num, df_den)),
    }


def _site_rows(
    site_alleles: Dict[str, List[str]],
    marker_p: Mapping[str, float],
    test_fn,
    method: str,
    chrom_label: Optional[str] = None,
) -> List[Dict[str, Any]]:
    rows = []
    for site, alleles in site_alleles.items():
        res = test_fn(alleles)
        if res is None:
            continue
        p_alleles = [marker_p[a] for a in alleles if a in marker_p]
        rows.append({
            "site": site,
            "method": method,
            "p_value": res["p_value"],
            "f_statistic": res["f_statistic"],
            "df_num": res["df_num"],
            "df_den": res["df_den"],
            "n_alleles_tested": len(alleles),
            "alleles": ";".join(alleles),
            "min_allele_p": float(min(p_alleles)) if p_alleles else np.nan,
            **({"loco_chromosome": chrom_label} if chrom_label else {}),
        })
    return rows


def _finalize_sites(rows: List[Dict[str, Any]], alpha: float) -> pd.DataFrame:
    if not rows:
        return _adjust_pvalues(pd.DataFrame(columns=["site", "p_value"]), alpha)
    df = _adjust_pvalues(pd.DataFrame(rows), alpha)
    return df.sort_values("p_value", na_position="last").reset_index(drop=True)


def _marker_chromosomes(
    markers: Sequence[str],
    marker_chromosomes: Optional[Mapping[str, str]],
) -> Optional[Dict[str, str]]:
    """Chromosome of each marker, from a mapping or from 'CHROM:POS...' IDs."""
    if marker_chromosomes is not None:
        return {str(m): str(marker_chromosomes[m]) for m in markers if m in marker_chromosomes}
    ids = [str(m) for m in markers]
    if ids and all(":" in m and m.split(":", 1)[0] for m in ids):
        return {m: m.split(":", 1)[0] for m in ids}
    return None


def pangwas_lmm_emmax(
    pav: pd.DataFrame,
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    kinship: Optional[Union[pd.DataFrame, np.ndarray]] = None,
    max_missingness: float = 0.20,
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
    alpha: float = 0.05,
    log_delta_bounds: Tuple[float, float] = (-12.0, 12.0),
    log: LogFn = None,
    loco: Optional[bool] = None,
    marker_chromosomes: Optional[Mapping[str, str]] = None,
    missing: str = "mean_impute",
    sites: Union[None, bool, str, Mapping[str, str]] = None,
) -> pd.DataFrame:
    """EMMAX-style mixed-model association for PAV markers.

    With ``sites`` (see :func:`_resolve_sites`) the alleles of each site are
    also tested jointly by a GLS F-test under the same null model (and the
    same LOCO kinship), so a multi-allelic locus is tested as one allelic
    series; the site table is in ``result.attrs["site_tests"]``.

    Missing marker values: with ``missing="mean_impute"`` (default, as in
    GEMMA) they are replaced by the marker's mean among observed samples and
    every marker is tested on the same samples, so all tests reuse one
    eigendecomposition. ``missing="exact"`` drops the samples missing for each
    marker and refits on the matching sub-kinship (slower; one
    eigendecomposition per distinct missingness pattern).

    Kinship is computed from the PAV markers unless supplied. With LOCO
    (leave one chromosome out) the markers of each chromosome are tested
    against a kinship matrix built from the other chromosomes, so a marker
    never contributes to the relationship matrix it is tested against.
    LOCO needs marker chromosomes (``marker_chromosomes`` or IDs of the form
    'CHROM:POS...') and is on by default when they are available and kinship
    is computed internally. It is not used with an external kinship matrix.
    """
    if missing not in ("mean_impute", "exact"):
        raise ValueError("missing must be 'mean_impute' or 'exact'.")

    X, yy, C, sample_ids = _align_inputs(pav, y, covariates)
    fixed = _prepare_fixed_effects(C, len(yy))

    chrom_of = None if kinship is not None else _marker_chromosomes(X.columns, marker_chromosomes)
    if loco is None:
        loco = chrom_of is not None
    elif loco and kinship is not None:
        _emit(log, "[panGWAS] LOCO ignored: an external kinship matrix was supplied.")
        loco = False
    elif loco and chrom_of is None:
        raise ValueError("LOCO requires marker chromosomes (mapping or 'CHROM:POS' marker IDs).")

    # Marker QC once.
    passing: List[Tuple[str, np.ndarray, int, int, float]] = []
    for marker in X.columns:
        valid, n1, n0, missing_rate = _marker_mask_and_counts(
            X[marker], max_missingness, min_presence_count, min_absence_count,
            binary=False,
        )
        if _passes_marker_qc(n1, n0, missing_rate, max_missingness,
                             min_presence_count, min_absence_count):
            passing.append((str(marker), valid, n1, n0, missing_rate))

    if loco:
        groups: Dict[str, List[Tuple[str, np.ndarray, int, int, float]]] = {}
        for item in passing:
            groups.setdefault(chrom_of[item[0]], []).append(item)
        if len(groups) < 2:
            _emit(log, "[panGWAS] LOCO needs markers on at least two chromosomes; using one kinship.")
            loco = False

    if not loco:
        groups = {"__all__": passing}

    rows: List[Dict[str, Any]] = []
    site_rows: List[Dict[str, Any]] = []
    null_summaries: Dict[str, Dict[str, float]] = {}
    site_of = _resolve_sites([str(m) for m in X.columns], sites)

    for chrom, items in groups.items():
        if loco:
            other = [m for m in X.columns if chrom_of.get(str(m)) != chrom]
            K = _prepare_kinship(None, X[other], sample_ids, max_missingness,
                                 min_presence_count, min_absence_count)
        else:
            K = _prepare_kinship(kinship, X, sample_ids, max_missingness,
                                 min_presence_count, min_absence_count)

        null_model = _estimate_reml_delta(K, yy, fixed, log_delta_bounds=log_delta_bounds)
        delta = null_model["delta"]
        null_summaries[chrom] = {
            "delta": float(delta),
            "sigma_g2": float(null_model["sigma_g2"]),
            "sigma_e2": float(null_model["sigma_e2"]),
            "reml_objective": float(null_model["objective"]),
        }
        _emit(log, "[panGWAS] EMMAX-style null model fitted"
                   + (f" (LOCO, chromosome {chrom})" if loco else "")
                   + f": delta={delta:.6g}, sigma_g2={null_model['sigma_g2']:.6g}, "
                   f"sigma_e2={null_model['sigma_e2']:.6g}")

        tests: Dict[str, Optional[Dict[str, float]]] = {}

        # One vectorised pass on the null-model rotation for complete markers
        # (and, with mean imputation, for markers with missing values too).
        fast = [it for it in items if missing == "mean_impute" or np.all(it[1])]
        if fast:
            G = X[[it[0] for it in fast]].to_numpy(dtype=float)
            if np.isnan(G).any():
                col_mean = np.nanmean(G, axis=0)
                G = np.where(np.isnan(G), col_mean, G)
            for it, res in zip(fast, _fast_gls_tests(null_model, yy, fixed, G)):
                tests[it[0]] = res

        # missing="exact": decompose the sub-kinship once per distinct
        # missingness pattern.
        eig_cache: Dict[bytes, Tuple[np.ndarray, np.ndarray]] = {}
        slow = [] if missing == "mean_impute" else [it for it in items if not np.all(it[1])]
        for name, valid, _, _, _ in slow:
            if int(valid.sum()) <= fixed.shape[1] + 1:
                continue
            key = np.packbits(valid).tobytes()
            if key not in eig_cache:
                eig_cache[key] = np.linalg.eigh(K[np.ix_(valid, valid)])
            tests[name] = _gls_marker_test(
                yy[valid], fixed[valid], X[name].to_numpy(dtype=float)[valid],
                None, delta, eig=eig_cache[key])

        if site_of is not None:
            U = null_model["eigenvectors"]
            w_full = 1.0 / (null_model["eigenvalues"] + delta)
            Uy, UX = U.T @ yy, U.T @ fixed
            tested = {n: t["p_value"] for n, t in tests.items()
                      if t is not None and np.isfinite(t["p_value"])}
            site_alleles: Dict[str, List[str]] = {}
            for name, *_ in items:
                if name in tested and name in site_of:
                    site_alleles.setdefault(site_of[name], []).append(name)

            def lmm_site(alleles: List[str]) -> Optional[Dict[str, float]]:
                G = X[alleles].to_numpy(dtype=float)
                if missing == "mean_impute" or np.all(np.isfinite(G)):
                    if np.isnan(G).any():
                        G = np.where(np.isnan(G), np.nanmean(G, axis=0), G)
                    return _joint_f_test(Uy, UX, w_full, U.T @ G)
                valid = np.all(np.isfinite(G), axis=1)
                key = np.packbits(valid).tobytes()
                if key not in eig_cache:
                    eig_cache[key] = np.linalg.eigh(K[np.ix_(valid, valid)])
                s_v, U_v = eig_cache[key]
                w_v = 1.0 / (np.clip(s_v, 0.0, None) + delta)
                return _joint_f_test(U_v.T @ yy[valid], U_v.T @ fixed[valid], w_v,
                                     U_v.T @ G[valid])

            site_rows.extend(_site_rows(
                site_alleles, tested, lmm_site,
                "emmax_reml_loco_site_joint" if loco else "emmax_reml_site_joint",
                chrom if loco else None))

        for name, valid, n1, n0, missing_rate in items:
            test = tests.get(name)
            if test is None or not np.isfinite(test["p_value"]):
                continue
            rows.append({
                "marker": name,
                "method": "emmax_reml_loco" if loco else "emmax_reml",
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

    # Keep the input marker order.
    order = {str(m): i for i, m in enumerate(X.columns)}
    rows.sort(key=lambda r: order[r["marker"]])
    results = _finalize_results(rows, alpha)

    first = next(iter(null_summaries.values()))
    results.attrs["lmm_null_model"] = {
        **first,
        "kinship_source": "external" if kinship is not None else "standardized_pav",
        "loco": bool(loco),
        "per_chromosome": null_summaries if loco else None,
    }
    if site_of is not None:
        results.attrs["site_tests"] = _finalize_sites(site_rows, alpha)

    return results


# ======================================================================
# Joint SNP + SV + gene-PAV association
# ======================================================================

LAYER_OF_CLASS = {"SNP": "SNP", "MNP": "SNP", "INDEL": "INDEL", "SV": "SV",
                  "MULTI": "SNP", "PAV": "PAV"}


def split_variant_layers(
    matrix: pd.DataFrame,
    annotation: pd.DataFrame,
) -> Dict[str, pd.DataFrame]:
    """Split a VariantPAVBuilder matrix into SNP, INDEL and SV layers.

    Uses the ``variant_class`` column of the builder annotation (MNPs are
    counted with SNPs). Layers without markers are omitted.
    """
    if "marker" not in annotation.columns or "variant_class" not in annotation.columns:
        raise ValueError("annotation needs 'marker' and 'variant_class' columns.")
    layer = annotation.set_index("marker")["variant_class"].map(
        lambda c: LAYER_OF_CLASS.get(str(c), str(c)))
    out: Dict[str, pd.DataFrame] = {}
    for name in ("SNP", "INDEL", "SV"):
        cols = [c for c in matrix.columns if layer.get(c) == name]
        if cols:
            out[name] = matrix[cols]
    return out


def _lambda_gc(p: np.ndarray) -> float:
    from scipy.stats import chi2 as _chi2
    p = np.asarray(p, dtype=float)
    p = p[np.isfinite(p) & (p > 0) & (p <= 1)]
    if p.size == 0:
        return float("nan")
    return float(np.median(_chi2.isf(p, 1)) / _chi2.ppf(0.5, 1))


def pangwas_joint(
    layers: Mapping[str, pd.DataFrame],
    y: pd.Series,
    covariates: Optional[pd.DataFrame] = None,
    method: str = "lmm",
    kinship: Optional[Union[pd.DataFrame, np.ndarray]] = None,
    kinship_layer: Optional[str] = None,
    loco: Optional[bool] = None,
    marker_chromosomes: Optional[Mapping[str, str]] = None,
    sites: Union[None, bool, str, Mapping[str, str]] = None,
    max_missingness: float = 0.20,
    min_presence_count: int = DEFAULT_MIN_COUNT,
    min_absence_count: int = DEFAULT_MIN_COUNT,
    alpha: float = 0.05,
    missing: str = "mean_impute",
    log: LogFn = None,
    **method_kwargs: Any,
) -> pd.DataFrame:
    """Association scan over several marker types in one model framework.

    ``layers`` maps a marker type to a samples x markers matrix, for example
    ``{"SNP": snps, "SV": sv_alleles, "PAV": orthogroup_pav}`` (see
    :func:`split_variant_layers`). All layers are analysed on the same
    samples, covariates and null model, so SNP, SV and gene-PAV results are
    directly comparable.

    ``method="lmm"`` (default): one kinship matrix is built from
    ``kinship_layer`` (SNP when present, otherwise the first layer) and
    used for every marker type, so PAV and SV tests are corrected for the
    genome-wide relatedness estimated from SNPs. With LOCO (default when
    markers carry chromosomes) markers on each chromosome are tested
    against a kinship from the kinship-layer markers on the other
    chromosomes; markers without a position (orthogroups) use the
    genome-wide kinship. ``method="ols"`` or ``"logistic"`` fit fixed-effect
    models (use PCs as covariates for structure).

    The result has a ``marker_type`` column, multiple-testing adjustments
    over all markers (``p_bonferroni``, ``p_fdr_bh``) and within each marker
    type (``*_within_type``). ``attrs["joint_summary"]`` gives, per type,
    the number of tests, FDR hits, the smallest p-value and lambda_GC.
    """
    method = str(method).lower()
    if method not in ("lmm", "ols", "logistic"):
        raise ValueError("method must be 'lmm', 'ols' or 'logistic'.")
    if not layers:
        raise ValueError("At least one marker layer is required.")

    # --- align samples -------------------------------------------------
    ids = None
    for name, mat in layers.items():
        if not isinstance(mat, pd.DataFrame) or mat.empty:
            raise ValueError(f"Layer '{name}' must be a non-empty DataFrame.")
        idx = set(mat.index.astype(str))
        ids = idx if ids is None else ids & idx
    yv = y.copy()
    yv.index = yv.index.astype(str)
    ids &= set(yv.dropna().index)
    if covariates is not None:
        cv = covariates.copy()
        cv.index = cv.index.astype(str)
        ids &= set(cv.dropna().index)
    order = [i for i in yv.index if i in ids]
    if len(order) < 10:
        raise PanGWASError(f"Only {len(order)} samples are shared by all layers and the phenotype.")
    dropped = len(yv.dropna()) - len(order)
    if dropped:
        _emit(log, f"[panGWAS-joint] {dropped} phenotyped samples are missing from "
                   "at least one layer and were excluded.")

    blocks, marker_type = [], {}
    for name, mat in layers.items():
        m = mat.copy()
        m.index = m.index.astype(str)
        m.columns = m.columns.astype(str)
        clash = [c for c in m.columns if c in marker_type]
        if clash:
            raise ValueError(f"Marker names repeated across layers: {clash[:5]}. "
                             "Marker names must be unique.")
        marker_type.update({c: str(name) for c in m.columns})
        blocks.append(m.loc[order])
    X = pd.concat(blocks, axis=1)
    y_al = yv.loc[order]
    cov_al = cv.loc[order] if covariates is not None else None

    common = dict(max_missingness=max_missingness, min_presence_count=min_presence_count,
                  min_absence_count=min_absence_count, alpha=alpha)

    # --- chromosomes -----------------------------------------------------
    def chrom(m: str) -> Optional[str]:
        if marker_chromosomes is not None and m in marker_chromosomes:
            return str(marker_chromosomes[m])
        if ":" in m and m.split(":", 1)[0]:
            return m.split(":", 1)[0]
        return None

    chrom_of = {m: chrom(m) for m in X.columns}
    site_map = _resolve_sites([m for m in X.columns if chrom_of[m]], sites) if sites else None

    null_info: Dict[str, Any] = {}
    site_tables: List[pd.DataFrame] = []

    if method == "lmm":
        klayer = kinship_layer or ("SNP" if "SNP" in layers else next(iter(layers)))
        if klayer not in layers:
            raise ValueError(f"kinship_layer '{klayer}' is not one of the layers.")
        kmark = [c for c in X.columns if marker_type[c] == klayer]
        kchroms = {chrom_of[c] for c in kmark if chrom_of[c]}
        if loco is None:
            loco = kinship is None and len(kchroms) >= 2
        elif loco and kinship is not None:
            _emit(log, "[panGWAS-joint] LOCO ignored: an external kinship matrix was supplied.")
            loco = False
        elif loco and len(kchroms) < 2:
            raise ValueError("LOCO needs kinship-layer markers on at least two chromosomes.")

        kin_kw = dict(max_missingness=max_missingness, min_presence_count=min_presence_count,
                      min_absence_count=min_absence_count)
        K_full = kinship if kinship is not None else compute_kinship_from_pav(X[kmark], **kin_kw)

        groups: Dict[str, List[str]] = {}
        for m in X.columns:
            key = chrom_of[m] if (loco and chrom_of[m] in kchroms) else "__genome__"
            groups.setdefault(key, []).append(m)

        parts = []
        for key, markers in groups.items():
            if key == "__genome__":
                K = K_full
            else:
                other = [c for c in kmark if chrom_of[c] != key]
                K = compute_kinship_from_pav(X[other], **kin_kw)
            group_sites = ({m: site_map[m] for m in markers if m in site_map}
                           if site_map else None)
            res = pangwas_lmm_emmax(
                X[markers], y_al, covariates=cov_al, kinship=K, loco=False,
                missing=missing, sites=group_sites or None, log=log, **common)
            if key != "__genome__":
                res["method"] = "emmax_reml_loco"
            null_info[key] = res.attrs.get("lmm_null_model", {})
            st = res.attrs.get("site_tests")
            if st is not None and not st.empty:
                if key != "__genome__":
                    st = st.assign(method="emmax_reml_loco_site_joint")
                site_tables.append(st)
            parts.append(res)
        results = pd.concat(parts, ignore_index=True)
    else:
        loco = False
        if method == "ols":
            results = pangwas_glm_ols(X, y_al, covariates=cov_al, sites=site_map, **common)
        else:
            results = pangwas_glm_logistic(X, y_al, covariates=cov_al, **common, **method_kwargs)
        st = results.attrs.get("site_tests")
        if st is not None and not st.empty:
            site_tables.append(st)

    # --- combine and adjust ---------------------------------------------
    adj_cols = ["p_bonferroni", "p_fdr_bh", "significant_bonferroni", "significant_fdr"]
    results = results.drop(columns=[c for c in adj_cols if c in results.columns])
    results.insert(1, "marker_type", results["marker"].map(marker_type))
    results.insert(2, "chrom", results["marker"].map(chrom_of))
    results = _adjust_pvalues(results.reset_index(drop=True), alpha)

    for col in ("p_bonferroni_within_type", "p_fdr_bh_within_type"):
        results[col] = np.nan
    results["significant_fdr_within_type"] = False
    summary = []
    for t, idx in results.groupby("marker_type").groups.items():
        sub = _adjust_pvalues(results.loc[idx, ["p_value"]], alpha)
        results.loc[idx, "p_bonferroni_within_type"] = sub["p_bonferroni"].to_numpy()
        results.loc[idx, "p_fdr_bh_within_type"] = sub["p_fdr_bh"].to_numpy()
        results.loc[idx, "significant_fdr_within_type"] = sub["significant_fdr"].to_numpy()
        p = results.loc[idx, "p_value"].to_numpy(dtype=float)
        summary.append({
            "marker_type": t,
            "n_markers_input": int(sum(1 for v in marker_type.values() if v == t)),
            "n_tested": int(len(idx)),
            "n_significant_fdr_within_type": int(sub["significant_fdr"].sum()),
            "min_p": float(np.nanmin(p)) if len(p) else np.nan,
            "lambda_gc": _lambda_gc(p),
        })

    results = results.sort_values("p_value", na_position="last").reset_index(drop=True)
    results.attrs["joint_summary"] = pd.DataFrame(summary)
    results.attrs["joint_model"] = {
        "method": method,
        "layers": list(layers),
        "n_samples": len(order),
        "kinship_layer": (kinship_layer or ("SNP" if "SNP" in layers else next(iter(layers))))
        if method == "lmm" else None,
        "kinship_source": ("external" if kinship is not None else "kinship_layer")
        if method == "lmm" else None,
        "loco": bool(loco),
        "null_models": null_info or None,
    }
    if site_tables:
        sites_df = pd.concat(site_tables, ignore_index=True)
        sites_df = sites_df.drop(columns=[c for c in adj_cols if c in sites_df.columns])
        results.attrs["site_tests"] = _finalize_sites(sites_df.to_dict("records"), alpha)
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
    min_presence_count = int(extra.get("min_presence_count", DEFAULT_MIN_COUNT))
    min_absence_count = int(extra.get("min_absence_count", DEFAULT_MIN_COUNT))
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
                sites=extra.get("sites", None),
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
                firth=str(extra.get("logistic_firth", "fallback")),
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
            loco=extra.get("loco", None),
            marker_chromosomes=extra.get("marker_chromosomes", None),
            missing=str(extra.get("lmm_missing", "mean_impute")),
            sites=extra.get("sites", None),
            **common,
        )

    raise ValueError(f"Unknown panGWAS configuration: {category}/{method}")