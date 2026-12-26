"""Gene PAV from OrthoFinder orthogroups, and the gene-ID check."""

import numpy as np
import pandas as pd
import pytest

from plantvarfilter.pangenome_module.pav_matrix_builder import (
    GenePresenceAbsenceBuilder,
    OrthogroupPAVBuilder,
)

GENE_LISTS = {
    #           accA                 accB          accC        accD
    "OG0000000": ["a1, a2", "b1", "c1", "d1"],      # core, copy-number variable
    "OG0000001": ["a3", "b2", "c2", ""],             # 3 of 4 samples
    "OG0000002": ["", "b3, b4, b5", "", ""],         # private to B
    "OG0000003": ["a4", "", "c3", ""],               # shell
}
ACC = ["accA", "accB", "accC", "accD"]


@pytest.fixture()
def orthofinder(tmp_path):
    rows = [[og, *cells] for og, cells in GENE_LISTS.items()]
    og = pd.DataFrame(rows, columns=["Orthogroup", *ACC])
    og.to_csv(tmp_path / "Orthogroups.tsv", sep="\t", index=False)

    counts = og.copy()
    for c in ACC:
        counts[c] = counts[c].map(lambda s: len([g for g in s.split(",") if g.strip()]))
    counts["Total"] = counts[ACC].sum(axis=1)
    counts.to_csv(tmp_path / "Orthogroups.GeneCount.tsv", sep="\t", index=False)

    un = pd.DataFrame([["OG0000004", "", "", "", "d9"]], columns=["Orthogroup", *ACC])
    un.to_csv(tmp_path / "Orthogroups_UnassignedGenes.tsv", sep="\t", index=False)
    return tmp_path


def test_gene_lists_and_gene_counts_give_same_matrix(orthofinder):
    a = OrthogroupPAVBuilder(str(orthofinder / "Orthogroups.tsv"))
    b = OrthogroupPAVBuilder(str(orthofinder / "Orthogroups.GeneCount.tsv"))
    pd.testing.assert_frame_equal(a.build(), b.build())
    pd.testing.assert_frame_equal(a.copy_number_, b.copy_number_)
    assert a.build().loc["accD", "OG0000001"] == 0
    assert a.copy_number_.loc["accB", "OG0000002"] == 3
    assert a.copy_number_.loc["accA", "OG0000000"] == 2


def test_categories_and_unassigned_genes(orthofinder):
    builder = OrthogroupPAVBuilder(
        str(orthofinder / "Orthogroups.tsv"),
        unassigned_path=str(orthofinder / "Orthogroups_UnassignedGenes.tsv"),
    )
    pav = builder.build()
    ann = builder.annotation_.set_index("marker")
    assert pav.loc["accD", "OG0000004"] == 1
    assert ann.loc["OG0000000", "category"] == "core"
    assert bool(ann.loc["OG0000000", "variable_copy_number"]) is True
    assert ann.loc["OG0000002", "category"] == "private"
    assert ann.loc["OG0000003", "category"] == "shell"
    assert ann.loc["OG0000004", "category"] == "private"
    assert set(ann["variant_class"]) == {"PAV"}


def test_sample_map_and_order(orthofinder):
    builder = OrthogroupPAVBuilder(
        str(orthofinder / "Orthogroups.GeneCount.tsv"),
        sample_map={"accA": "S1", "accB": "S2", "accC": "S3", "accD": "S4"},
        samples=["S3", "S1"],
    )
    pav = builder.build()
    assert list(pav.index) == ["S3", "S1"]
    with pytest.raises(ValueError, match="not found"):
        OrthogroupPAVBuilder(str(orthofinder / "Orthogroups.tsv"), samples=["X"]).build()


def test_rejects_non_orthofinder_table(tmp_path):
    p = tmp_path / "bad.tsv"
    p.write_text("gene\ts1\ng1\t1\n")
    with pytest.raises(ValueError, match="OrthoFinder"):
        OrthogroupPAVBuilder(str(p)).build()


def _write_gff(path, genes):
    lines = [f"chr1\tsrc\tgene\t{10 * i + 1}\t{10 * i + 9}\t.\t+\t.\tID={g}"
             for i, g in enumerate(genes)]
    path.write_text("\n".join(lines) + "\n")


def test_gene_id_pav_warns_on_assembly_specific_ids(tmp_path):
    for s in ("A", "B", "C"):
        _write_gff(tmp_path / f"{s}.gff3", [f"{s}g{i:04d}" for i in range(20)])
    with pytest.warns(UserWarning, match="orthogroups"):
        GenePresenceAbsenceBuilder(str(tmp_path)).build_matrix()


def test_gene_id_pav_shared_ids_no_warning(tmp_path, recwarn):
    shared = [f"Gene{i:04d}" for i in range(20)]
    _write_gff(tmp_path / "A.gff", shared)
    _write_gff(tmp_path / "B.gff", shared[:15])
    (tmp_path / "C.gff").write_text("")  # sample with no genes stays in the matrix
    pav = GenePresenceAbsenceBuilder(str(tmp_path)).build_matrix()
    assert list(pav.index) == ["A", "B", "C"]
    assert pav.loc["B", "Gene0017"] == 0 and pav.loc["C"].sum() == 0
    assert not [w for w in recwarn if issubclass(w.category, UserWarning)]


def test_orthogroup_pav_in_pangwas(tmp_path):
    from plantvarfilter.pangenome_module.pangwas_pipeline import pangwas_glm_ols
    rng = np.random.default_rng(2)
    n, m = 120, 60
    counts = rng.binomial(2, 0.5, (m, n))
    acc = [f"acc{i}" for i in range(n)]
    og = pd.DataFrame(counts, columns=acc)
    og.insert(0, "Orthogroup", [f"OG{j:07d}" for j in range(m)])
    og.to_csv(tmp_path / "Orthogroups.GeneCount.tsv", sep="\t", index=False)

    pav = OrthogroupPAVBuilder(str(tmp_path / "Orthogroups.GeneCount.tsv")).build()
    y = pd.Series(1.5 * pav["OG0000005"].to_numpy() + rng.normal(size=n), index=pav.index)
    res = pangwas_glm_ols(pav.astype(float), y)
    assert res.iloc[0]["marker"] == "OG0000005"