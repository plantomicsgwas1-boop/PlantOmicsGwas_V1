"""FarmCPU multi-locus GWAS (Liu et al. 2016, PLoS Genetics 12: e1005767).

FarmCPU alternates two models until the set of pseudo quantitative trait
nucleotides (pseudo-QTNs) stops changing:

FEM (fixed-effect model)
    Every marker is tested by linear regression with the covariates and the
    current pseudo-QTNs as fixed effects. Using associated markers as
    covariates controls confounding without a kinship term that also
    absorbs the tested signal.
REM (random-effect model)
    Candidate pseudo-QTNs are the most significant marker in each genomic
    bin. For each bin size and number of bins, a kinship matrix is built
    from the candidates alone and the restricted likelihood of the
    phenotype is computed; the candidate set with the best likelihood is
    kept. Candidates in strong LD with a more significant one are removed.

The p-value reported for a marker that is itself a pseudo-QTN comes from
the model with all pseudo-QTNs, as in the reference implementation.

The genotype matrix is read in blocks through a callable, so marker sets
larger than memory can be analysed.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas as pd
from scipy.stats import t as t_dist

BlockReader = Callable[[int, int], np.ndarray]


@dataclass
class FarmCPUResult:
    pvalues: np.ndarray
    effects: np.ndarray
    se: np.ndarray
    pseudo_qtns: List[int]
    iterations: int
    converged: bool
    history: List[List[int]] = field(default_factory=list)
    selection: Dict[str, float] = field(default_factory=dict)


def _impute(block: np.ndarray) -> np.ndarray:
    block = np.asarray(block, dtype=np.float64)
    if np.isnan(block).any():
        mean = np.nanmean(block, axis=0)
        mean = np.where(np.isnan(mean), 0.0, mean)
        block = np.where(np.isnan(block), mean, block)
    return block


def _fem_scan(
    y: np.ndarray,
    fixed: np.ndarray,
    read_block: BlockReader,
    m: int,
    block_size: int,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Marker-by-marker OLS t-tests with ``fixed`` as covariates (vectorised)."""
    n = len(y)
    Q, R = np.linalg.qr(fixed)
    keep = np.abs(np.diag(R)) > 1e-10 * max(1.0, np.abs(R).max())
    Q = Q[:, keep]
    df = n - Q.shape[1] - 1
    ry = y - Q @ (Q.T @ y)
    yy = float(ry @ ry)

    p = np.ones(m)
    beta = np.full(m, np.nan)
    se = np.full(m, np.nan)
    for start in range(0, m, block_size):
        stop = min(start + block_size, m)
        G = _impute(read_block(start, stop))
        RG = G - Q @ (Q.T @ G)
        den = np.einsum("ij,ij->j", RG, RG)
        num = RG.T @ ry
        ok = den > 1e-10 * max(1.0, float(np.max(den)) if den.size else 1.0)
        b = np.where(ok, num / np.where(ok, den, 1.0), np.nan)
        rss = yy - np.where(ok, num * b, 0.0)
        s = np.sqrt(np.clip(rss, 1e-300, None) / df / np.where(ok, den, 1.0))
        tstat = b / s
        p[start:stop] = np.where(ok, 2.0 * t_dist.sf(np.abs(tstat), df), 1.0)
        beta[start:stop] = b
        se[start:stop] = np.where(ok, s, np.nan)
    return p, beta, se


def _qtn_tests(y: np.ndarray, fixed: np.ndarray, S: np.ndarray):
    """t-tests of each pseudo-QTN in the joint model y ~ fixed + S."""
    X = np.column_stack([fixed, S])
    n, k = X.shape
    XtX_inv = np.linalg.pinv(X.T @ X)
    b = XtX_inv @ (X.T @ y)
    r = y - X @ b
    df = n - np.linalg.matrix_rank(X)
    s2 = float(r @ r) / df
    idx = np.arange(fixed.shape[1], k)
    se = np.sqrt(np.clip(np.diag(XtX_inv)[idx] * s2, 1e-300, None))
    tstat = b[idx] / se
    return 2.0 * t_dist.sf(np.abs(tstat), df), b[idx], se


def _reml_objective(K: np.ndarray, y: np.ndarray, fixed: np.ndarray) -> float:
    from plantvarfilter.pangenome_module.pangwas_pipeline import _estimate_reml_delta
    return float(_estimate_reml_delta(K, y, fixed)["objective"])


def _bin_candidates(
    p: np.ndarray, chrom: np.ndarray, pos: np.ndarray, bin_size: float
) -> np.ndarray:
    """Most significant marker of each bin, ordered by p-value."""
    df = pd.DataFrame({"i": np.arange(len(p)), "p": p, "c": chrom,
                       "b": (pos // bin_size).astype(np.int64)})
    best = df.sort_values("p", kind="mergesort").drop_duplicates(["c", "b"])
    return best["i"].to_numpy()


def _remove_ld(order: Sequence[int], G: np.ndarray, r_threshold: float) -> List[int]:
    """Keep markers in ``order`` unless |r| with an already kept one exceeds the threshold."""
    if len(order) == 0:
        return []
    Z = G - G.mean(axis=0)
    norm = np.sqrt((Z * Z).sum(axis=0))
    norm[norm == 0] = np.inf
    Z = Z / norm
    kept: List[int] = []
    for j in range(len(order)):
        if all(abs(float(Z[:, j] @ Z[:, k])) <= r_threshold for k in kept):
            kept.append(j)
    return [order[j] for j in kept]


def farmcpu(
    y: np.ndarray,
    read_block: BlockReader,
    n_markers: int,
    chrom: np.ndarray,
    pos: np.ndarray,
    covariates: Optional[np.ndarray] = None,
    p_threshold: Optional[float] = None,
    qtn_threshold: float = 0.01,
    max_iterations: int = 10,
    bin_sizes: Sequence[float] = (5e5, 5e6, 5e7),
    bin_selection: Sequence[int] = tuple(range(10, 101, 10)),
    ld_threshold: float = 0.7,
    block_size: int = 5000,
    log: Optional[Callable[[str], None]] = None,
) -> FarmCPUResult:
    """Run FarmCPU.

    Parameters
    ----------
    y
        Phenotype (n,), no missing values.
    read_block
        ``read_block(start, stop)`` returns the (n, stop-start) genotype block
        of markers start..stop-1 (missing as NaN; mean-imputed here).
    chrom, pos
        Chromosome code and base-pair position of each marker.
    covariates
        Optional (n, c) fixed covariates (e.g. principal components); an
        intercept is always added.
    p_threshold
        Iteration starts only if the best marker passes it. Default 0.01/m
        as in the reference implementation.
    qtn_threshold
        From the third iteration, pseudo-QTNs of the previous iteration are
        kept when the best marker p-value is below this value.
    """
    y = np.asarray(y, dtype=np.float64)
    n, m = len(y), int(n_markers)
    chrom = np.asarray(chrom)
    pos = np.asarray(pos, dtype=np.float64)
    if len(chrom) != m or len(pos) != m:
        raise ValueError("chrom and pos must have one entry per marker.")
    if covariates is not None:
        C = np.asarray(covariates, dtype=np.float64)
        if C.ndim == 1:
            C = C[:, None]
        base = np.column_stack([np.ones(n), C])
    else:
        base = np.ones((n, 1))
    if p_threshold is None:
        p_threshold = 0.01 / m
    emit = log or (lambda msg: None)

    bound = max(1, int(round(np.sqrt(n) / np.sqrt(np.log10(n)))))
    selections = sorted({min(int(s), bound) for s in bin_selection})

    def columns(idx: Sequence[int]) -> np.ndarray:
        if len(idx) == 0:
            return np.empty((n, 0))
        return np.column_stack([_impute(read_block(i, i + 1))[:, 0] for i in idx])

    p, beta, se = _fem_scan(y, base, read_block, m, block_size)
    qtns: List[int] = []
    history: List[List[int]] = []
    selection: Dict[str, float] = {}
    converged = False
    iteration = 1

    for iteration in range(2, max_iterations + 1):
        if np.nanmin(p) > p_threshold and iteration == 2:
            emit(f"[FarmCPU] No marker below p={p_threshold:.3g}; GLM result returned.")
            converged = True
            iteration = 1
            break

        # REM: choose bin size and number of pseudo-QTNs by REML likelihood.
        best = None
        for b in bin_sizes:
            ranked = _bin_candidates(p, chrom, pos, b)
            for s in selections:
                cand = list(ranked[:s])
                if not cand:
                    continue
                Z = columns(cand)
                Z = Z - Z.mean(axis=0)
                sd = Z.std(axis=0)
                Z = Z[:, sd > 0] / sd[sd > 0]
                if Z.shape[1] == 0:
                    continue
                K = Z @ Z.T / Z.shape[1]
                obj = _reml_objective(K, y, base)
                if best is None or obj < best[0]:
                    best = (obj, b, s, cand)
        if best is None:
            break
        _, b_sel, s_sel, cand = best
        selection = {"bin_size": float(b_sel), "n_bins": int(s_sel)}

        if iteration > 2 and np.nanmin(p) < qtn_threshold:
            cand = list(dict.fromkeys(list(cand) + qtns))
        cand.sort(key=lambda i: p[i])
        new_qtns = _remove_ld(cand, columns(cand), ld_threshold)

        if set(new_qtns) == set(qtns):
            converged = True
            emit(f"[FarmCPU] Converged after {iteration - 1} iterations "
                 f"with {len(qtns)} pseudo-QTNs.")
            break
        qtns = new_qtns
        history.append(list(qtns))
        emit(f"[FarmCPU] Iteration {iteration - 1}: {len(qtns)} pseudo-QTNs "
             f"(bin {b_sel:.0f} bp, {s_sel} bins).")

        # FEM with pseudo-QTNs as covariates.
        S = columns(qtns)
        p, beta, se = _fem_scan(y, np.column_stack([base, S]), read_block, m, block_size)
        p_q, b_q, se_q = _qtn_tests(y, base, S)
        p[qtns], beta[qtns], se[qtns] = p_q, b_q, se_q

    return FarmCPUResult(pvalues=p, effects=beta, se=se, pseudo_qtns=qtns,
                         iterations=max(iteration - 1, 0), converged=converged,
                         history=history, selection=selection)


# ----------------------------------------------------------------------
# PLINK input
# ----------------------------------------------------------------------

def run_farmcpu_bed(
    bed_fixed,
    pheno,
    cov_file: Optional[str] = None,
    out_csv: Optional[str] = None,
    chrom_mapping: Optional[Dict[str, int]] = None,
    log: Optional[Callable[[str], None]] = None,
    **kwargs,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """FarmCPU on a pysnptools Bed reader and Pheno reader.

    Returns (results with chromosome names, results for plotting), in the
    same column layout as the FaST-LMM output (SNP, Chr, ChrPos, PValue,
    SnpWeight, SnpWeightSE) plus ``PseudoQTN``.
    """
    import pysnptools.util as pstutil
    from pysnptools.snpreader import Pheno

    readers = [bed_fixed, pheno]
    cov = None
    if cov_file:
        cov = Pheno(cov_file)
        readers.append(cov)
    aligned = pstutil.intersect_apply(readers)
    bed_a, pheno_a = aligned[0], aligned[1]

    y = pheno_a.read().val[:, 0].astype(float)
    ok = np.isfinite(y)
    C = aligned[2].read().val.astype(float) if cov is not None else None
    if C is not None:
        ok &= np.all(np.isfinite(C), axis=1)
    if not ok.all():
        bed_a = bed_a[ok, :]
        y = y[ok]
        C = C[ok] if C is not None else None

    def read_block(start: int, stop: int) -> np.ndarray:
        return bed_a[:, start:stop].read(dtype="float32").val

    pos = bed_a.pos
    res = farmcpu(y, read_block, bed_a.sid_count, chrom=pos[:, 0], pos=pos[:, 2],
                  covariates=C, log=log, **kwargs)

    df = pd.DataFrame({
        "sid_index": np.arange(bed_a.sid_count),
        "SNP": bed_a.sid,
        "Chr": pos[:, 0],
        "GenDist": pos[:, 1],
        "ChrPos": pos[:, 2].astype(np.int64),
        "PValue": res.pvalues,
        "SnpWeight": res.effects,
        "SnpWeightSE": res.se,
        "PseudoQTN": False,
    })
    df.loc[res.pseudo_qtns, "PseudoQTN"] = True
    df = df.sort_values("PValue", kind="mergesort").reset_index(drop=True)
    df_plot = df.copy()
    if chrom_mapping:
        reverse = {v: k for k, v in chrom_mapping.items()}
        df["Chr"] = df["Chr"].map(lambda x: reverse.get(x, reverse.get(int(x), x))
                                  if pd.notna(x) else x)
    if out_csv:
        df.to_csv(out_csv, index=False)
    df.attrs["farmcpu"] = {
        "pseudo_qtns": [str(bed_a.sid[i]) for i in res.pseudo_qtns],
        "iterations": res.iterations,
        "converged": res.converged,
        **res.selection,
        "n_samples": int(len(y)),
    }
    if log:
        log(f"[FarmCPU] {len(y)} samples, {bed_a.sid_count} markers, "
            f"{len(res.pseudo_qtns)} pseudo-QTNs, converged={res.converged}.")
    return df, df_plot