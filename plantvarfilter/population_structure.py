"""Population structure and relatedness.

- compute_pca_covariates: principal components from LD-pruned SNPs.
- vanraden_grm: genomic relationship matrix, VanRaden (2008) method 1.

The PCs are used to correct GWAS models that have no kinship term (linear regression,
PLINK2-GLM, SAIGE null-model covariates) for population stratification.

Method
------
1. Markers with minor allele frequency below ``min_maf`` or missing rate above
   ``max_missing`` are dropped.
2. LD pruning within each chromosome, as in PLINK ``--indep-pairwise``:
   a window of ``window`` markers slides by ``step`` markers, and within each
   window the marker of every pair with r^2 > ``r2_threshold`` that has the
   lower MAF is removed, until no such pair remains.
3. Genotypes of the retained markers are mean-imputed and standardised
   (Patterson et al. 2006), and the top ``n_pcs`` principal components are
   computed by singular value decomposition.

The covariate file is written without a header as ``FID IID PC1 ... PCk``,
which FaST-LMM, pysnptools and PLINK 2 all read.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np
import pandas as pd

LogFn = Callable[..., None]


@dataclass
class PCAResult:
    covariate_file: str
    eigenvalues: np.ndarray
    variance_explained: np.ndarray
    n_markers_used: int
    n_samples: int


def _standardise(g: np.ndarray) -> np.ndarray:
    """Mean-impute missing genotypes and scale each marker to unit variance."""
    mean = np.nanmean(g, axis=0)
    g = np.where(np.isnan(g), mean, g)
    p = mean / 2.0
    scale = np.sqrt(2.0 * p * (1.0 - p))
    scale[scale == 0] = 1.0
    return (g - mean) / scale


def _prune_block(g: np.ndarray, maf: np.ndarray, window: int, step: int,
                 r2_threshold: float) -> np.ndarray:
    """Return a boolean keep-mask for one chromosome (columns of g)."""
    m = g.shape[1]
    keep = np.ones(m, dtype=bool)
    z = _standardise(g)
    n = z.shape[0]

    start = 0
    while start < m:
        idx = np.arange(start, min(start + window, m))
        while True:
            live = idx[keep[idx]]
            if live.size < 2:
                break
            block = z[:, live]
            r = (block.T @ block) / n
            r2 = r * r
            np.fill_diagonal(r2, 0.0)
            i, j = np.unravel_index(np.argmax(r2), r2.shape)
            if r2[i, j] <= r2_threshold:
                break
            # drop the member of the pair with the lower MAF
            drop = live[i] if maf[live[i]] < maf[live[j]] else live[j]
            keep[drop] = False
        if start + window >= m:
            break
        start += step
    return keep


def compute_pca_covariates(
    bed_prefix: str,
    out_file: str,
    n_pcs: int = 3,
    window: int = 50,
    step: int = 5,
    r2_threshold: float = 0.2,
    min_maf: float = 0.01,
    max_missing: float = 0.1,
    chrom_mapping: Optional[dict] = None,
    log: Optional[LogFn] = None,
) -> PCAResult:
    """Compute LD-pruned genotype PCs and write them as a covariate file."""
    from pysnptools.snpreader import Bed

    def emit(msg: str) -> None:
        if log is not None:
            log(msg)

    if n_pcs < 1:
        raise ValueError("n_pcs must be >= 1.")

    bed = Bed(bed_prefix, count_A1=False, chrom_map=chrom_mapping or {})
    iid = bed.iid
    chrom = bed.pos[:, 0]
    n = bed.iid_count

    kept_cols = []
    for c in pd.unique(chrom):
        cols = np.flatnonzero(chrom == c)
        g = bed[:, cols].read(dtype="float32").val

        missing = np.isnan(g).mean(axis=0)
        freq = np.nanmean(g, axis=0) / 2.0
        maf = np.minimum(freq, 1.0 - freq)
        ok = (missing <= max_missing) & (maf >= min_maf) & np.isfinite(maf)
        cols, g, maf = cols[ok], g[:, ok], maf[ok]
        if cols.size == 0:
            continue

        keep = _prune_block(g, maf, window, step, r2_threshold)
        kept_cols.append(cols[keep])

    if not kept_cols or sum(len(k) for k in kept_cols) == 0:
        raise ValueError("No markers left for PCA after MAF, missingness and LD filters.")
    kept = np.concatenate(kept_cols)
    emit(f"[PCA] {kept.size} of {bed.sid_count} markers retained after LD pruning "
         f"(window={window}, step={step}, r2>{r2_threshold}, MAF>={min_maf})")

    z = _standardise(bed[:, np.sort(kept)].read(dtype="float32").val)
    k = min(n_pcs, n - 1, z.shape[1])
    u, s, _ = np.linalg.svd(z, full_matrices=False)
    eig = (s ** 2) / z.shape[1]
    pcs = u[:, :k] * s[:k]
    var_explained = (s ** 2) / np.sum(s ** 2)

    out = pd.DataFrame(pcs, columns=[f"PC{i + 1}" for i in range(k)])
    out.insert(0, "IID", iid[:, 1])
    out.insert(0, "FID", iid[:, 0])
    out.to_csv(out_file, sep="\t", header=False, index=False, float_format="%.6g")
    emit("[PCA] Variance explained: " +
         ", ".join(f"PC{i + 1}={v:.3f}" for i, v in enumerate(var_explained[:k])))

    return PCAResult(out_file, eig[:k], var_explained[:k], int(kept.size), int(n))


def vanraden_grm(
    bed_prefix: str,
    out_npy: str,
    min_maf: float = 0.01,
    chunk_size: int = 20000,
    chrom_mapping: Optional[dict] = None,
    log: Optional[LogFn] = None,
) -> np.ndarray:
    """Genomic relationship matrix, VanRaden (2008) method 1.

    G = Z Z' / (2 * sum_j p_j (1 - p_j)), with Z = M - 2p, where M holds
    genotypes coded 0/1/2 and p_j is the frequency of the counted allele.
    Missing genotypes are set to 2p_j (Z = 0). Markers with MAF < min_maf are
    skipped. Writes ``out_npy`` and ``<out>.iid.tsv`` (FID, IID), the format
    read by ``gwas --kinship``.
    """
    from pysnptools.snpreader import Bed

    bed = Bed(bed_prefix, count_A1=False, chrom_map=chrom_mapping or {})
    n, m = bed.iid_count, bed.sid_count
    zz = np.zeros((n, n), dtype=np.float64)
    denom = 0.0
    used = 0

    for start in range(0, m, chunk_size):
        g = bed[:, start:start + chunk_size].read(dtype="float64").val
        p = np.nanmean(g, axis=0) / 2.0
        maf = np.minimum(p, 1.0 - p)
        ok = np.isfinite(p) & (maf >= min_maf)
        if not ok.any():
            continue
        g, p = g[:, ok], p[ok]
        z = g - 2.0 * p
        z[np.isnan(z)] = 0.0
        zz += z @ z.T
        denom += 2.0 * float(np.sum(p * (1.0 - p)))
        used += int(ok.sum())

    if used == 0:
        raise ValueError("No markers passed the MAF filter for the GRM.")
    grm = zz / denom

    np.save(out_npy, grm)
    iid_path = out_npy[:-4] + ".iid.tsv" if out_npy.endswith(".npy") else out_npy + ".iid.tsv"
    pd.DataFrame(bed.iid, columns=["FID", "IID"]).to_csv(iid_path, sep="\t", index=False)
    if log is not None:
        log(f"[GRM] VanRaden method 1 from {used} of {m} markers "
            f"(MAF>={min_maf}); mean diagonal = {np.mean(np.diag(grm)):.3f}")
    return grm


def merge_covariates(pc_file: str, user_cov: Optional[str], out_file: str) -> str:
    """Join PCs with an optional user covariate file on FID/IID.

    Both files are headerless and whitespace-delimited (FID IID c1 c2 ...).
    Samples missing from either file are dropped.
    """
    pcs = pd.read_csv(pc_file, sep=r"\s+", header=None, dtype={0: str, 1: str})
    if not user_cov:
        return pc_file
    cov = pd.read_csv(user_cov, sep=r"\s+", header=None, dtype={0: str, 1: str})
    merged = cov.merge(pcs, on=[0, 1], how="inner")
    merged.to_csv(out_file, sep="\t", header=False, index=False)
    return out_file