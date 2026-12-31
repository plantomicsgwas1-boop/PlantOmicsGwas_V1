"""
panGWAS run behind the graphical interface's panGWAS page.

Kept free of GUI imports so it can be used and tested without a display:
variant and/or orthogroup matrices, optional genotype PCs, single-matrix
scan or joint model (SNP + indel + SV + gene PAV), with per-site tests.
"""

from __future__ import annotations


def genotype_pcs(matrix, n_pcs):
    """Top principal components of a samples x markers matrix (mean-imputed)."""
    import numpy as np
    import pandas as pd

    X = matrix.apply(pd.to_numeric, errors="coerce")
    X = X.loc[:, X.notna().any()]
    X = X.fillna(X.mean())
    sd = X.std(ddof=0)
    X = X.loc[:, sd > 0]
    if X.shape[1] < 2:
        raise ValueError("Too few variable markers to compute PCs.")
    Z = ((X - X.mean()) / X.std(ddof=0)).to_numpy(dtype=float)
    n_pcs = min(int(n_pcs), Z.shape[0] - 1, Z.shape[1])
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pcs = U[:, :n_pcs] * S[:n_pcs]
    return pd.DataFrame(pcs, index=matrix.index, columns=[f"PC{i + 1}" for i in range(n_pcs)])


def run_pangwas_job(
    vcf_path,
    orthogroups_path,
    pheno_path,
    trait,
    category,
    method,
    encoding="allele",
    max_variants=0,
    joint=False,
    site_tests=True,
    n_pcs=0,
    out_dir=".",
    log=print,
    min_dp=None,
    min_gq=None,
):
    """The panGWAS run behind the GUI page (no GUI calls; testable)."""
    from pathlib import Path
    from plantvarfilter.pangenome_module.vcf_pav_builder import VariantPAVBuilder
    from plantvarfilter.pangenome_module.pav_matrix_builder import OrthogroupPAVBuilder
    from plantvarfilter.pangenome_module.pangwas_pipeline import (
        load_phenotype,
        pangwas_joint,
        run_pangwas,
        split_variant_layers,
    )

    category = str(category).lower()
    method = str(method).lower()
    y = load_phenotype(pheno_path, trait)

    variant = annotation = gene = None
    if vcf_path:
        log(f"[panGWAS] Building variant matrix ({encoding} coding)...")
        from plantvarfilter.pangenome_module.vcf_pav_builder import DEFAULT_MIN_DP, DEFAULT_MIN_GQ
        builder = VariantPAVBuilder(
            vcf_path=vcf_path, max_variants=max_variants, encoding=encoding,
            min_dp=DEFAULT_MIN_DP if min_dp is None else min_dp,
            min_gq=DEFAULT_MIN_GQ if min_gq is None else min_gq,
        )
        variant, annotation = builder.build()
        if builder.masked_genotypes_:
            log(f"[panGWAS] {builder.masked_genotypes_:,} genotypes with DP < {builder.min_dp} "
                f"or GQ < {builder.min_gq} treated as missing.")
    if orthogroups_path:
        log("[panGWAS] Building gene presence/absence from orthogroups...")
        gene = OrthogroupPAVBuilder(orthogroups_path).build()

    covariates = None
    if n_pcs and category != "baseline":
        source = variant if variant is not None else gene
        covariates = genotype_pcs(source, n_pcs)
        log(f"[panGWAS] {covariates.shape[1]} PCs added as covariates.")

    site_map = None
    if site_tests and annotation is not None and encoding == "allele" \
            and {"marker", "site"} <= set(annotation.columns):
        site_map = dict(zip(annotation["marker"].astype(str), annotation["site"].astype(str)))

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = {}

    if joint:
        if category == "baseline":
            raise ValueError("The joint model needs a mixed-model or linear-model method, not a baseline test.")
        joint_method = "lmm" if category == "lmm" else ("logistic" if method == "logistic" else "ols")
        layers = {}
        if variant is not None:
            layers.update(split_variant_layers(variant, annotation))
        if gene is not None:
            layers["PAV"] = gene
        if not layers:
            raise ValueError("No marker layers to test.")
        log(f"[panGWAS] Joint model ({joint_method}) over layers: {', '.join(layers)}")
        results = pangwas_joint(
            layers, y, covariates=covariates, method=joint_method,
            sites=site_map if joint_method != "logistic" else None, log=log,
        )
        stem = f"pangwas_{trait}_joint_{joint_method}"
        summary = results.attrs.get("joint_summary")
        if summary is not None:
            written["summary_csv"] = str(out / f"{stem}_summary.csv")
            summary.to_csv(written["summary_csv"], index=False)
    else:
        if variant is not None and gene is not None:
            log("[panGWAS] Both inputs given without the joint model: testing the VCF variants.")
        pav = variant if variant is not None else gene
        extra = {"log": log}
        if site_map and category == "lmm":
            extra["sites"] = site_map
        results = run_pangwas(pav, y, category, method, covariates=covariates, extra=extra)
        stem = f"pangwas_{trait}_{category}_{method}"

    sites = results.attrs.get("site_tests")
    if sites is not None and len(sites):
        written["sites_csv"] = str(out / f"{stem}_sites.csv")
        sites.to_csv(written["sites_csv"], index=False)

    written["results_csv"] = str(out / f"{stem}.csv")
    results.to_csv(written["results_csv"], index=False)
    log(f"[panGWAS] Results written: {written['results_csv']}")
    return written