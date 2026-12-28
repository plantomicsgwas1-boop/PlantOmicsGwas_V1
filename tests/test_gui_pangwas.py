"""panGWAS page: orthogroups, allele coding, site tests, joint model and PCs.

run_pangwas_job is the computation behind the page's Run button; the page
widgets are checked headless.
"""

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("cyvcf2")

N = 160


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    """SNPs, 80-bp insertions, tri-allelic SV loci and 50 orthogroups.

    Trait: tri-allelic locus chr1:90000 (allele 1 up, allele 2 down) and
    orthogroup OG0000007.
    """
    rng = np.random.default_rng(3)
    root = tmp_path_factory.mktemp("guipan")
    samples = [f"S{i:03d}" for i in range(N)]
    header = ["##fileformat=VCFv4.2"] + [f"##contig=<ID=chr{c}>" for c in (1, 2, 3)] + [
        '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(samples)]
    rows = []

    def row(chrom, pos, ref, alts, g):
        rows.append(f"chr{chrom}\t{pos}\t.\t{ref}\t{','.join(alts)}\t.\tPASS\t.\tGT\t"
                    + "\t".join(f"{a}/{b}" for a, b in g))

    for j in range(240):
        row(1 + j % 3, 1000 + 100 * j, "A", ["G"], rng.binomial(1, rng.uniform(.1, .9), (N, 2)))
    for j in range(30):
        row(1 + j % 3, 50000 + 100 * j, "A", ["A" + "T" * 80],
            rng.binomial(1, rng.uniform(.2, .6), (N, 2)))
    multi = None
    for j in range(6):
        g = rng.choice(3, size=(N, 2), p=[.5, .25, .25])
        row(1 + j % 3, 90000 + 100 * j, "C", ["C" + "G" * 70, "C" + "A" * 120], g)
        multi = g if j == 0 else multi
    (root / "cohort.vcf").write_text("\n".join(header + rows) + "\n")

    counts = rng.binomial(1, rng.uniform(.2, .8, 50)[:, None], (50, N)) * rng.integers(1, 3, (50, N))
    og = pd.DataFrame(counts, columns=samples)
    og.insert(0, "Orthogroup", [f"OG{j:07d}" for j in range(50)])
    og.to_csv(root / "Orthogroups.GeneCount.tsv", sep="\t", index=False)

    y = (0.7 * (multi == 1).any(1) - 0.7 * (multi == 2).any(1)
         + 0.9 * (counts[7] > 0) + rng.normal(size=N))
    pd.DataFrame({"IID": samples, "yield": y}).to_csv(root / "pheno.tsv", sep="\t", index=False)
    return root


def _job(project, tmp_path, **kw):
    from plantvarfilter.pangenome_module.pangwas_job import run_pangwas_job

    args = dict(vcf_path=str(project / "cohort.vcf"),
                orthogroups_path=str(project / "Orthogroups.GeneCount.tsv"),
                pheno_path=str(project / "pheno.tsv"), trait="yield",
                category="lmm", method="emmax", out_dir=str(tmp_path), log=lambda *_: None)
    args.update(kw)
    return run_pangwas_job(**args)


def test_joint_model_ranks_gene_and_site(project, tmp_path):
    out = _job(project, tmp_path, joint=True, site_tests=True)
    results = pd.read_csv(out["results_csv"])
    summary = pd.read_csv(out["summary_csv"]).set_index("marker_type")
    assert set(summary.index) == {"SNP", "SV", "PAV"}
    assert results[results["marker_type"] == "PAV"].iloc[0]["marker"] == "OG0000007"
    assert pd.read_csv(out["sites_csv"]).iloc[0]["site"] == "chr1:90000"


def test_variant_scan_with_pcs_and_site_tests(project, tmp_path):
    out = _job(project, tmp_path, orthogroups_path=None, category="glm", method="ols",
               n_pcs=3, site_tests=True)
    results = pd.read_csv(out["results_csv"])
    assert results.iloc[0]["marker"].startswith("chr1:90000:")


def test_orthogroups_alone(project, tmp_path):
    out = _job(project, tmp_path, vcf_path=None)
    assert pd.read_csv(out["results_csv"]).iloc[0]["marker"] == "OG0000007"


def test_joint_needs_a_model_method(project, tmp_path):
    with pytest.raises(ValueError, match="joint model"):
        _job(project, tmp_path, joint=True, category="baseline", method="ttest")


def test_page_widgets(tmp_path):
    try:
        import dearpygui.dearpygui as dpg
    except ImportError as exc:
        pytest.skip(f"dearpygui unavailable: {exc}")
    from plantvarfilter.main_ui import GWASApp
    from plantvarfilter.ui.ui_pages import _on_pangwas_algorithm_changed

    app = GWASApp()
    dpg.create_context()
    try:
        app.setup_gui()
        for item in ("pangwas_encoding", "pangwas_site_tests", "pangwas_joint",
                     "pangwas_n_pcs", "input_pangwas_og"):
            assert dpg.does_item_exist(item)
        labels = {v: k for k, v in app._pangwas_algo_map.items()}
        glm = next(lbl for lbl, (cat, _) in app._pangwas_algo_map.items() if cat == "glm")
        lmm = next(lbl for lbl, (cat, _) in app._pangwas_algo_map.items() if cat == "lmm")
        _on_pangwas_algorithm_changed(None, glm, {"app": app})
        assert dpg.get_value("pangwas_n_pcs") == 3
        _on_pangwas_algorithm_changed(None, lmm, {"app": app})
        assert dpg.get_value("pangwas_n_pcs") == 0
        assert labels
    finally:
        dpg.destroy_context()