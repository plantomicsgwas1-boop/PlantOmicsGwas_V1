"""Pangenome QC defaults: PLINK missing phenotype code, minimum carrier count,
and genotype-level DP/GQ masking of graph-derived VCFs."""

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("cyvcf2")

from plantvarfilter.pangenome_module.pangwas_pipeline import (
    DEFAULT_MIN_COUNT,
    load_phenotype,
    pangwas_glm_ols,
)
from plantvarfilter.pangenome_module.vcf_pav_builder import (
    DEFAULT_MIN_DP,
    DEFAULT_MIN_GQ,
    VariantPAVBuilder,
)


def test_minus_nine_is_missing(tmp_path):
    p = tmp_path / "pheno.tsv"
    p.write_text("IID\ttrait\nA\t1.5\nB\t-9\nC\t2.0\nD\t-9.0\n")
    y = load_phenotype(str(p), "trait")
    assert list(y.index) == ["A", "C"]
    assert y.tolist() == [1.5, 2.0]


def test_default_min_count_is_five():
    assert DEFAULT_MIN_COUNT == 5
    rng = np.random.default_rng(0)
    n = 60
    y = pd.Series(rng.normal(size=n), index=[f"S{i}" for i in range(n)])
    rare = np.zeros(n)
    rare[:3] = 1          # carried by 3 samples: below the default
    common = (rng.random(n) < 0.4).astype(float)
    pav = pd.DataFrame({"rare": rare, "common": common}, index=y.index)
    res = pangwas_glm_ols(pav, y)
    assert "common" in set(res["marker"])
    assert "rare" not in set(res["marker"])
    res2 = pangwas_glm_ols(pav, y, min_presence_count=2)
    assert "rare" in set(res2["marker"])


def _vcf(tmp_path, rows, with_quality=True):
    fmt = "GT:DP:GQ" if with_quality else "GT"
    lines = ["##fileformat=VCFv4.2", "##contig=<ID=chr1,length=100000>",
             '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">']
    if with_quality:
        lines += ['##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                  '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">']
    lines.append("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\tS3\tS4")
    for pos, calls in rows:
        lines.append("\t".join(["chr1", str(pos), ".", "A", "G", "50", "PASS", ".", fmt] + calls))
    path = tmp_path / ("q.vcf" if with_quality else "noq.vcf")
    path.write_text("\n".join(lines) + "\n")
    return str(path)


def test_low_dp_or_gq_genotypes_become_missing(tmp_path):
    assert (DEFAULT_MIN_DP, DEFAULT_MIN_GQ) == (5, 20)
    vcf = _vcf(tmp_path, [(100, ["1/1:0:0", "0/1:10:3", "1/1:12:40", "0/0:30:99"])])
    builder = VariantPAVBuilder(vcf)
    m, _ = builder.build()
    col = m.iloc[:, 0]
    assert np.isnan(col["S1"])            # DP 0: graph genotype without reads
    assert np.isnan(col["S2"])            # GQ 3
    assert col["S3"] == 1 and col["S4"] == 0
    assert builder.masked_genotypes_ == 2


def test_masking_can_be_switched_off(tmp_path):
    vcf = _vcf(tmp_path, [(100, ["1/1:0:0", "0/1:10:3", "1/1:12:40", "0/0:30:99"])])
    m, _ = VariantPAVBuilder(vcf, min_dp=None, min_gq=0).build()
    assert m.iloc[:, 0].tolist() == [1, 1, 1, 0]


def test_vcf_without_quality_tags_is_unchanged(tmp_path):
    vcf = _vcf(tmp_path, [(100, ["1/1", "0/1", "1/1", "0/0"])], with_quality=False)
    builder = VariantPAVBuilder(vcf)
    m, _ = builder.build()
    assert m.iloc[:, 0].tolist() == [1, 1, 1, 0]
    assert builder.masked_genotypes_ == 0


def test_negative_threshold_rejected(tmp_path):
    vcf = _vcf(tmp_path, [(100, ["1/1:9:40", "0/1:10:30", "1/1:12:40", "0/0:30:99"])])
    with pytest.raises(ValueError):
        VariantPAVBuilder(vcf, min_dp=-1)