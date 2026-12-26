"""Variant calling and VCF filtering with bcftools.

Builds a tiny reference and three BAMs (hom-ref, het, hom-alt at one site)
with pysam, then runs `call` and `vcf-prep` through the CLI.
Skipped when bcftools, bgzip or tabix are not on PATH.
"""

import random
import shutil
import subprocess

import pytest

from conftest import run_cli

pytestmark = pytest.mark.skipif(
    any(shutil.which(t) is None for t in ("bcftools", "bgzip", "tabix")),
    reason="bcftools/bgzip/tabix not on PATH",
)

SNP_POS = 1000  # 0-based


@pytest.fixture(scope="module")
def bams(tmp_path_factory):
    pysam = pytest.importorskip("pysam")
    root = tmp_path_factory.mktemp("calling")
    rng = random.Random(1)

    ref = "".join(rng.choice("ACGT") for _ in range(2000))
    ref_fa = root / "ref.fa"
    ref_fa.write_text(">chr1\n" + "\n".join(ref[i:i + 60] for i in range(0, 2000, 60)) + "\n")
    pysam.faidx(str(ref_fa))
    alt = "A" if ref[SNP_POS] != "A" else "C"

    paths = []
    # Read counts differ so per-sample depth differs: S1 < S2 < S3.
    for name, genotype, n_reads in (("S1", 0, 300), ("S2", 1, 400), ("S3", 2, 500)):
        header = {"HD": {"VN": "1.6", "SO": "coordinate"},
                  "SQ": [{"SN": "chr1", "LN": 2000}],
                  "RG": [{"ID": name, "SM": name}]}
        unsorted = root / f"{name}.unsorted.bam"
        with pysam.AlignmentFile(str(unsorted), "wb", header=header) as out:
            for i in range(n_reads):
                start = rng.randint(SNP_POS - 99, SNP_POS)
                seq = list(ref[start:start + 100])
                if genotype == 2 or (genotype == 1 and i % 2):
                    seq[SNP_POS - start] = alt
                read = pysam.AlignedSegment()
                read.query_name = f"{name}_{i}"
                read.query_sequence = "".join(seq)
                read.flag = 0
                read.reference_id = 0
                read.reference_start = start
                read.mapping_quality = 60
                read.cigar = [(0, 100)]
                read.query_qualities = pysam.qualitystring_to_array("I" * 100)
                read.set_tag("RG", name)
                out.write(read)
        bam = root / f"{name}.bam"
        pysam.sort("-o", str(bam), str(unsorted))
        pysam.index(str(bam))
        paths.append(str(bam))

    return {"root": root, "ref": str(ref_fa), "bams": paths}


def _query(vcf, fmt):
    out = subprocess.run(["bcftools", "query", "-f", fmt, str(vcf)],
                         check=True, capture_output=True, text=True).stdout
    return out.strip().splitlines()


@pytest.fixture(scope="module")
def called_vcf(bams):
    prefix = bams["root"] / "calls"
    rc = run_cli("call", "--ref", bams["ref"], "--bams", *bams["bams"],
                 "--out", prefix, "--threads", "1", "--quiet")
    assert rc == 0
    return str(prefix) + ".vcf.gz"


def test_joint_calling_genotypes_and_gq(called_vcf):
    rows = _query(called_vcf, "%POS [%GT:%GQ ]\n")
    assert len(rows) == 1
    pos, *calls = rows[0].split()
    assert int(pos) == SNP_POS + 1
    assert [c.split(":")[0] for c in calls] == ["0/0", "0/1", "1/1"]
    # FORMAT/GQ must be present for genotype-quality masking.
    assert all(c.split(":")[1] != "." for c in calls)


def test_genotype_depth_mask_is_per_sample(bams, called_vcf):
    depths = [int(d) for d in _query(called_vcf, "[%DP ]\n")[0].split()]
    threshold = depths[0] + 1  # only S1 falls below

    prefix = bams["root"] / "prep_dp"
    rc = run_cli("vcf-prep", "--vcf", called_vcf, "--ref", bams["ref"],
                 "--out", prefix, "--min-gt-dp", str(threshold),
                 "--min-gt-gq", "20", "--quiet")
    assert rc == 0
    gts = _query(str(prefix) + ".vcf.gz", "[%GT ]\n")[0].split()
    assert gts == ["./.", "0/1", "1/1"]


def test_site_quality_filter(bams, called_vcf):
    qual = float(_query(called_vcf, "%QUAL\n")[0])

    keep = bams["root"] / "prep_keep"
    assert run_cli("vcf-prep", "--vcf", called_vcf, "--ref", bams["ref"],
                   "--out", keep, "--min-qual", str(qual - 1), "--quiet") == 0
    assert len(_query(str(keep) + ".vcf.gz", "%POS\n")) == 1

    drop = bams["root"] / "prep_drop"
    assert run_cli("vcf-prep", "--vcf", called_vcf, "--ref", bams["ref"],
                   "--out", drop, "--min-qual", str(qual + 1), "--quiet") == 0
    assert _query(str(drop) + ".vcf.gz", "%POS\n") == []