"""Allele-level variant matrix: multi-allelic sites, SV classes and encodings."""

import numpy as np
import pytest

pytest.importorskip("cyvcf2")

from plantvarfilter.pangenome_module.vcf_pav_builder import VariantPAVBuilder

INS = "A" + "T" * 60
DEL = "C" + "G" * 70

VCF_TEXT = f"""##fileformat=VCFv4.2
##contig=<ID=chr1>
##contig=<ID=chr2>
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">
##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">
##INFO=<ID=END,Number=1,Type=Integer,Description="End">
##ALT=<ID=DEL,Description="Deletion">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4
chr1\t100\t.\tA\tG\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\t./.
chr1\t200\t>5>9\tA\t{INS},AC,T\t.\tPASS\t.\tGT\t0/1\t1/2\t3/3\t0/0
chr1\t300\t.\t{DEL}\tC\t.\tPASS\t.\tGT\t0/0\t0/1\t1/1\t0/0
chr2\t400\t.\tN\t<DEL>\t.\tPASS\tSVTYPE=DEL;SVLEN=-5000;END=5400\tGT\t0/1\t0/0\t1/1\t0/0
chr2\t500\t.\tC\tT,*\t.\tPASS\t.\tGT\t0/1\t2/2\t0/0\t1/1
chr2\t600\t.\tG\tA\t.\tPASS\t.\tGT\t0/0/0/1\t0/0/1/1\t1/1/1/1\t0/./0/0
"""


@pytest.fixture(scope="module")
def vcf(tmp_path_factory):
    path = tmp_path_factory.mktemp("pav") / "cohort.vcf"
    path.write_text(VCF_TEXT)
    return str(path)


def test_allele_encoding_keeps_multiallelic_series(vcf):
    m, ann = VariantPAVBuilder(vcf).build()
    a = ann.set_index("marker")

    site = a[a["site"] == "chr1:200"]
    assert len(site) == 3 and set(site["n_alt_alleles"]) == {3}
    ins, ac, t = site.index
    assert ins == "chr1:200:A:61bp"
    # s1 0/1, s2 1/2, s3 3/3, s4 0/0
    assert m[ins].tolist() == [1, 1, 0, 0]
    assert m[ac].tolist() == [0, 1, 0, 0]
    assert m[t].tolist() == [0, 0, 1, 0]


def test_variant_classes(vcf):
    _, ann = VariantPAVBuilder(vcf).build()
    a = ann.set_index("marker")
    assert a.loc["chr1:100:A:G", "variant_class"] == "SNP"
    assert (a.loc["chr1:200:A:61bp", ["variant_class", "sv_type", "length_change"]].tolist()
            == ["SV", "INS", 60])
    assert a.loc["chr1:200:A:AC", "variant_class"] == "INDEL"
    assert (a.loc["chr1:300:71bp:C", ["variant_class", "sv_type", "length_change"]].tolist()
            == ["SV", "DEL", -70])
    sym = a.loc["chr2:400:N:<DEL>"]
    assert sym["variant_class"] == "SV" and sym["sv_type"] == "DEL"
    assert sym["length_change"] == -5000 and bool(sym["symbolic"])
    assert a.loc["chr2:400:N:<DEL>", "vcf_id"] == ""
    assert a.loc["chr1:200:A:61bp", "vcf_id"] == ">5>9"


def test_spanning_deletion_allele_is_not_a_marker(vcf):
    m, ann = VariantPAVBuilder(vcf).build()
    assert [c for c in m.columns if c.startswith("chr2:500")] == ["chr2:500:C:T"]
    # s2 is 2/2 (*/*): it does not carry T
    assert m["chr2:500:C:T"].tolist() == [1, 0, 0, 1]


def test_missing_and_polyploid_dosage(vcf):
    m, _ = VariantPAVBuilder(vcf, encoding="dosage").build()
    assert np.isnan(m.loc["s4", "chr1:100:A:G"])
    assert m["chr1:100:A:G"].tolist()[:3] == [0, 1, 2]
    poly = m["chr2:600:G:A"].tolist()
    assert poly[:3] == [1, 2, 4] and np.isnan(poly[3])


def test_site_encoding_matches_release_103(vcf):
    m, ann = VariantPAVBuilder(vcf, encoding="site").build()
    assert m.shape == (4, 6)
    col = ann.loc[ann["site"] == "chr1:200", "marker"].item()
    assert col == ">5>9"  # VCF ID used when present, as in 1.0.3
    assert m[col].tolist() == [1, 1, 1, 0]
    assert ann.loc[ann["site"] == "chr1:200", "variant_class"].item() == "SV"


def test_markers_carry_chromosome_for_loco(vcf):
    from plantvarfilter.pangenome_module.pangwas_pipeline import _marker_chromosomes
    m, _ = VariantPAVBuilder(vcf).build()
    chroms = _marker_chromosomes(list(m.columns), None)
    assert set(chroms.values()) == {"chr1", "chr2"}


def test_invalid_encoding(vcf):
    with pytest.raises(ValueError, match="encoding"):
        VariantPAVBuilder(vcf, encoding="biallelic")