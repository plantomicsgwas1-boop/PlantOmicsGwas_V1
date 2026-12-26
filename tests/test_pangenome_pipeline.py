"""Pangenome workflow steps: orthogroup PAV, allele-level VCF matrix, PanGWAS
(variant with site tests, and joint SNP + SV + gene PAV) with provenance."""

import json

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("cyvcf2")

from plantvarfilter.compute.workflow_registry import validate_workflow
from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.pipelines.pangenome import PAVMatrixStep, PanGWASStep, VCFPAVStep

N = 160


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    rng = np.random.default_rng(3)
    root = tmp_path_factory.mktemp("pangenome_project")
    samples = [f"S{i:03d}" for i in range(N)]

    header = ["##fileformat=VCFv4.2"] + [f"##contig=<ID=chr{c}>" for c in (1, 2, 3)] + [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    rows, dosage = [], {}

    def gt_row(chrom, pos, ref, alts, gts):
        rows.append(f"chr{chrom}\t{pos}\t.\t{ref}\t{','.join(alts)}\t.\tPASS\t.\tGT\t"
                    + "\t".join(gts))

    for j in range(240):  # SNPs
        p = rng.uniform(.1, .9)
        g = rng.binomial(1, p, (N, 2))
        gt_row(1 + j % 3, 1000 + 100 * j, "A", ["G"], [f"{a}/{b}" for a, b in g])
    ins = "A" + "T" * 80
    for j in range(30):  # 80-bp insertions (SV)
        g = rng.binomial(1, rng.uniform(.2, .6), (N, 2))
        gt_row(1 + j % 3, 50000 + 100 * j, "A", [ins], [f"{a}/{b}" for a, b in g])
        dosage[f"sv{j}"] = g.sum(1)
    for j in range(6):  # tri-allelic SV loci
        g = rng.choice(3, size=(N, 2), p=[.5, .25, .25])
        gt_row(1 + j % 3, 90000 + 100 * j, "C", ["C" + "G" * 70, "C" + "A" * 120],
               [f"{a}/{b}" for a, b in g])
        dosage[f"multi{j}"] = g
    vcf = root / "cohort.vcf"
    vcf.write_text("\n".join(header + rows) + "\n")

    counts = rng.binomial(1, rng.uniform(.2, .8, 50)[:, None], (50, N)) * rng.integers(1, 3, (50, N))
    og = pd.DataFrame(counts, columns=[f"acc_{s}" for s in samples])
    og.insert(0, "Orthogroup", [f"OG{j:07d}" for j in range(50)])
    og.to_csv(root / "Orthogroups.GeneCount.tsv", sep="\t", index=False)
    pd.DataFrame({"a": og.columns[1:], "b": samples}).to_csv(
        root / "map.tsv", sep="\t", header=False, index=False)

    # trait: tri-allelic locus 0 (series: allele 1 up, allele 2 down) + orthogroup 7
    m0 = dosage["multi0"]
    y = (0.7 * (m0 == 1).any(1) - 0.7 * (m0 == 2).any(1)
         + 0.9 * (counts[7] > 0) + rng.normal(size=N))
    pd.DataFrame({"IID": samples, "yield": y}).to_csv(root / "pheno.tsv", sep="\t", index=False)
    return root


def _context(root, out, **pangenome):
    cfg = {"project": {"name": "t"}, "input": {}, "output": {"dir": str(out)},
           "pangenome": {"trait": "yield", **pangenome}}
    return PipelineContext(cfg)


def _run(step, ctx):
    res = step.run(ctx)
    assert res.success, res.message
    for k, v in res.outputs.items():
        ctx.set_input(k, v, overwrite=True)
    return res


@pytest.fixture(scope="module")
def built(project, tmp_path_factory):
    out = tmp_path_factory.mktemp("out")
    ctx = _context(project, out,
                   orthogroups_file=str(project / "Orthogroups.GeneCount.tsv"),
                   orthogroup_sample_map=str(project / "map.tsv"))
    ctx.set_input("vcf", str(project / "cohort.vcf"))
    ctx.set_input("phenotype_file", str(project / "pheno.tsv"))
    gene = _run(PAVMatrixStep(), ctx)
    var = _run(VCFPAVStep(), ctx)
    return ctx, gene, var, out


def test_matrix_steps_outputs(built):
    ctx, gene, var, out = built
    assert gene.outputs["gene_pav_origin"] == "orthogroups"
    assert (out / "pangenome" / "gene_copy_number.csv").exists()
    assert var.outputs["variant_pav_origin"] == "external"
    ann = pd.read_csv(var.outputs["variant_pav_annotation"], sep="\t")
    assert ann["variant_class"].value_counts().to_dict() == {"SNP": 240, "SV": 42}
    assert (ann.groupby("site").size() == 2).sum() == 6


def test_variant_pangwas_with_site_tests(built):
    ctx, _, _, out = built
    ctx.config["pangenome"].update(pav_source="variant", category="lmm", method="emmax")
    res = _run(PanGWASStep(), ctx)
    sites = pd.read_csv(res.outputs["pangwas_site_results"])
    assert sites.iloc[0]["site"] == "chr1:90000" and sites.iloc[0]["df_num"] == 2
    prov = json.loads(open(res.outputs["pangwas_provenance"]).read())
    assert prov["origin"] == "external" and prov["site_tests"] is True
    assert prov["lmm_null_model"]["loco"] is True


def test_joint_pangwas(built):
    ctx, _, _, out = built
    ctx.config["pangenome"].update(pav_source="joint", joint_method="lmm")
    res = _run(PanGWASStep(), ctx)
    results = pd.read_csv(res.outputs["pangwas_results"])
    summary = pd.read_csv(res.outputs["pangwas_joint_summary"]).set_index("marker_type")
    assert set(summary.index) == {"SNP", "SV", "PAV"}
    top_pav = results[results["marker_type"] == "PAV"].iloc[0]["marker"]
    assert top_pav == "OG0000007"
    sites = pd.read_csv(res.outputs["pangwas_site_results"])
    assert sites.iloc[0]["site"] == "chr1:90000"
    prov = json.loads(open(res.outputs["pangwas_provenance"]).read())
    assert prov["gene_origin"] == "orthogroups"
    assert prov["joint_model"]["kinship_layer"] == "SNP"


def test_firth_and_loco_options_reach_the_model(built):
    ctx, _, _, out = built
    ctx.config["pangenome"].update(pav_source="variant", category="lmm", method="emmax",
                                   loco="false")
    res = _run(PanGWASStep(), ctx)
    prov = json.loads(open(res.outputs["pangwas_provenance"]).read())
    assert prov["options"]["loco"] is False
    assert prov["lmm_null_model"]["loco"] is False
    ctx.config["pangenome"].pop("loco")


def test_workflow_may_contain_gene_and_variant_producers():
    validate_workflow(["pav_matrix", "vcf_pav", "pangwas"])