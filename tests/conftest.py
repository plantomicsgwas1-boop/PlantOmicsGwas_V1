"""Shared fixtures: a small synthetic PLINK dataset with one known causal SNP.

The dataset is generated in Python (pysnptools), so the tests need no external
binaries. Layout: 120 diploid samples, 600 SNPs on 4 chromosomes, causal SNP
at index CAUSAL_INDEX with a large additive effect on trait "t1"; trait "t2"
is pure noise.
"""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

os.environ.setdefault("MPLBACKEND", "Agg")

N_SAMPLES = 120
N_SNPS = 600
N_CHROM = 4
CAUSAL_INDEX = 37


@pytest.fixture(scope="session")
def dataset(tmp_path_factory):
    from pysnptools.snpreader import Bed, SnpData

    root = tmp_path_factory.mktemp("data")
    rng = np.random.default_rng(2026)

    maf = rng.uniform(0.1, 0.5, N_SNPS)
    geno = rng.binomial(2, maf, size=(N_SAMPLES, N_SNPS)).astype(float)

    per_chrom = N_SNPS // N_CHROM
    chrom = np.repeat(np.arange(1, N_CHROM + 1), per_chrom)
    bp = np.tile(np.arange(1, per_chrom + 1) * 1000, N_CHROM)
    sid = np.array([f"chr{c}:{p}" for c, p in zip(chrom, bp)])
    pos = np.column_stack([chrom, np.zeros(N_SNPS), bp]).astype(float)
    iid = np.array([[f"F{i}", f"S{i}"] for i in range(N_SAMPLES)])

    prefix = str(root / "toy")
    Bed.write(prefix, SnpData(iid=iid, sid=sid, val=geno, pos=pos),
              count_A1=False, _require_float32_64=False)

    t1 = 1.5 * geno[:, CAUSAL_INDEX] + rng.normal(0.0, 1.0, N_SAMPLES)
    t2 = rng.normal(0.0, 1.0, N_SAMPLES)

    pheno = root / "pheno.txt"
    pd.DataFrame({"FID": iid[:, 0], "IID": iid[:, 1], "y": t1}).to_csv(
        pheno, sep="\t", header=False, index=False)

    multi = root / "multi.csv"
    pd.DataFrame({"FID": iid[:, 0], "IID": iid[:, 1], "t1": t1, "t2": t2}).to_csv(
        multi, index=False)

    return {
        "prefix": prefix,
        "pheno": str(pheno),
        "multi": str(multi),
        "causal_snp": sid[CAUSAL_INDEX],
    }


def run_cli(*argv: str) -> int:
    from plantvarfilter.cli import main
    return main([str(a) for a in argv])