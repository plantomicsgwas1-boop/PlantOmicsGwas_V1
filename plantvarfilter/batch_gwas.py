# plantvarfilter/batch_gwas.py
import os
import tempfile
import pandas as pd
from pysnptools.snpreader import Bed, Pheno
import pysnptools.util as pstutil

from plantvarfilter.gwas_pipeline import genomic_inflation_lambda


# Canonical algorithm names, accepting both the CLI and the GUI spellings.
_ALGORITHM_ALIASES = {
    "FaST-LMM": "FaST-LMM",
    "Linear regression": "Linear regression",
    "RandomForest": "RandomForest",
    "Random Forest (AI)": "RandomForest",
    "XGBoost": "XGBoost",
    "XGBoost (AI)": "XGBoost",
    "Ridge": "Ridge",
    "Ridge Regression": "Ridge",
    "GLM-PLINK2": "GLM-PLINK2",
    "PLINK2 GLM": "GLM-PLINK2",
    "SAIGE": "SAIGE",
    "SAIGE (mixed model)": "SAIGE",
    "FarmCPU": "FarmCPU",
    "FarmCPU (multi-locus)": "FarmCPU",
}

# Methods that report per-marker p-values (all others report MarkerScore).
_PVALUE_METHODS = ("FaST-LMM", "Linear regression", "GLM-PLINK2", "SAIGE", "FarmCPU")


def _read_pheno_multi(pheno_path):
    try:
        df = pd.read_csv(pheno_path)
        if df.shape[1] < 3:
            raise ValueError
        return df
    except Exception:
        df = pd.read_csv(pheno_path, sep=r"\s+|,", engine="python", header=0)
        if df.shape[1] < 3:
            raise ValueError(f"Phenotype file must have at least FID IID and one trait column: {pheno_path}")
        return df


def run_batch_gwas_for_all_traits(
    gwas, helper, bed_path, pheno_path, cov_path, algorithm, out_dir,
    log_fn, nr_jobs=-1, gb_goal=0, train_size=0.7, estimators=200, model_nr=1,
    max_depth=3, aggregation_method="sum", snp_limit=None,
    alpha=1.0, kinship_path=None, kinship_method="vanraden",
):
    """Run single-trait GWAS for every trait column of a multi-trait table.

    train_size is the training fraction (0-1); the test fraction passed to the
    ML engines is 1 - train_size. snp_limit only limits how many result rows
    are drawn in the plots; every marker is always tested.
    """
    method = _ALGORITHM_ALIASES.get(algorithm)
    if method is None:
        raise ValueError(
            f"Unsupported algorithm for batch mode: {algorithm}. "
            f"Supported: {sorted(set(_ALGORITHM_ALIASES.values()))}"
        )

    os.makedirs(out_dir, exist_ok=True)
    dfp = _read_pheno_multi(pheno_path)

    cols = list(dfp.columns)
    fid_col, iid_col = cols[0], cols[1]
    trait_cols = cols[2:]
    if len(trait_cols) == 0:
        raise ValueError("No trait columns found. Expecting: FID, IID, <Trait1>, <Trait2>, ...")

    chrom_mapping = helper.replace_with_integers(bed_path.replace(".bed", ".bim"))

    summary_rows = []
    per_trait_outputs = []

    bed = Bed(str(bed_path), count_A1=False, chrom_map=chrom_mapping)

    cov = Pheno(str(cov_path)) if cov_path else None

    # FaST-LMM: compute the default VanRaden kinship once for all traits.
    if method == "FaST-LMM" and not kinship_path:
        from plantvarfilter.gwas_pipeline import normalize_kinship_method
        if normalize_kinship_method(kinship_method) == "vanraden":
            from plantvarfilter.population_structure import vanraden_grm
            kinship_path = os.path.join(out_dir, "kinship_vanraden.npy")
            log_fn("[Batch-GWAS] Computing VanRaden kinship once for all traits.")
            vanraden_grm(bed_path[:-4] if bed_path.endswith(".bed") else bed_path,
                         kinship_path, chrom_mapping=chrom_mapping, log=log_fn)
    test_size = 1.0 - float(train_size)
    plot_algo = "PLINK2 GLM" if method == "GLM-PLINK2" else method

    with tempfile.TemporaryDirectory() as tmpdir:
        for trait in trait_cols:
            trait_pheno_path = os.path.join(tmpdir, f"pheno_{trait}.txt")
            sub = dfp[[fid_col, iid_col, trait]].copy()
            sub.columns = ["FID", "IID", "Value"]
            sub = sub.dropna(subset=["Value"])
            sub.to_csv(trait_pheno_path, sep="\t", index=False, header=False)

            res_csv = os.path.join(out_dir, f"{trait}_gwas_results.csv")
            man_png = os.path.join(out_dir, f"{trait}_manhattan.png")
            qq_png  = os.path.join(out_dir, f"{trait}_qq.png")

            gwas_df, df_plot = None, None

            if method in ("GLM-PLINK2", "SAIGE"):
                # File-based engines: they read the BED and phenotype files directly.
                log_fn(f"[Batch-GWAS] Trait '{trait}': N_samples={len(sub)}")
                if method == "GLM-PLINK2":
                    gwas_df, df_plot = gwas.run_gwas_glm_plink2(
                        bed_file=bed_path, pheno_file=trait_pheno_path,
                        cov_file=cov_path, out_csv=res_csv,
                        chrom_mapping=chrom_mapping, add_log=log_fn,
                    )
                else:
                    gwas_df, df_plot = gwas.run_gwas_saige(
                        bed_file=bed_path, pheno_file=trait_pheno_path,
                        out_csv=res_csv, chrom_mapping=chrom_mapping,
                        add_log=log_fn, cov_file=cov_path,
                        threads=nr_jobs if nr_jobs > 0 else 4,
                    )
            else:
                pheno = Pheno(str(trait_pheno_path))
                bed_i, pheno_i = pstutil.intersect_apply([bed, pheno])
                bed_fixed = gwas.filter_out_missing(bed_i)

                log_fn(f"[Batch-GWAS] Trait '{trait}': N_SNP={bed_fixed.sid_count}, N_samples={pheno_i.iid_count}")

                if method in ("FaST-LMM", "Linear regression"):
                    gwas_df, df_plot = gwas.run_gwas_lmm(
                        bed_fixed, pheno_i, chrom_mapping, log_fn,
                        res_csv, method, bed_path, cov, gb_goal,
                        kinship_path=kinship_path, kinship_method=kinship_method,
                    )
                elif method == "FarmCPU":
                    from plantvarfilter.farmcpu import run_farmcpu_bed
                    gwas_df, df_plot = run_farmcpu_bed(
                        bed_fixed, pheno_i, cov_file=cov_path, out_csv=res_csv,
                        chrom_mapping=chrom_mapping, log=log_fn,
                    )
                elif method == "RandomForest":
                    gwas_df, df_plot = gwas.run_gwas_rf(
                        bed_fixed, pheno_i, bed_path, test_size, estimators,
                        res_csv, chrom_mapping, log_fn, model_nr, nr_jobs, aggregation_method
                    )
                elif method == "XGBoost":
                    gwas_df, df_plot = gwas.run_gwas_xg(
                        bed_fixed, pheno_i, bed_path, test_size, estimators,
                        res_csv, chrom_mapping, log_fn, model_nr, max_depth, nr_jobs, aggregation_method
                    )
                elif method == "Ridge":
                    gwas_df, df_plot = gwas.run_gwas_ridge(
                        bed_fixed, pheno_i, bed_path, test_size, alpha,
                        res_csv, chrom_mapping, log_fn, model_nr, aggregation_method
                    )

            if gwas_df is None:
                log_fn(f"[Batch-GWAS] Trait '{trait}': no results produced", warn=True)
                continue

            try:
                gwas.plot_gwas(df_plot, snp_limit, plot_algo, man_png, qq_png, chrom_mapping)
            except Exception as exc:
                log_fn(f"[Batch-GWAS] Trait '{trait}': plotting skipped ({exc})", warn=True)

            top_snp, top_score, score_name = None, None, None
            if method in _PVALUE_METHODS and "PValue" in gwas_df.columns:
                ranked = gwas_df.sort_values("PValue", ascending=True)
                score_name = "PValue"
            elif "MarkerScore" in gwas_df.columns:
                ranked = gwas_df.sort_values("MarkerScore", ascending=False)
                score_name = "MarkerScore"
            else:
                ranked = None
            if ranked is not None and not ranked.empty:
                row0 = ranked.iloc[0]
                top_snp, top_score = str(row0.get("SNP")), float(row0.get(score_name))

            lambda_gc = None
            if score_name == "PValue":
                lambda_gc = genomic_inflation_lambda(gwas_df["PValue"])

            summary_rows.append({
                "Trait": trait,
                "Method": method,
                "Top_hit": top_snp,
                "Score": top_score,
                "ScoreType": score_name,
                "LambdaGC": lambda_gc,
                "ResultsCSV": os.path.basename(res_csv),
                "ManhattanPNG": os.path.basename(man_png) if os.path.exists(man_png) else "",
                "QQPNG": os.path.basename(qq_png) if os.path.exists(qq_png) else "",
            })
            per_trait_outputs.append({
                "trait": trait,
                "csv": res_csv,
                "manhattan": man_png if os.path.exists(man_png) else None,
                "qq": qq_png if os.path.exists(qq_png) else None,
            })
            log_fn(f"[Batch-GWAS] Trait '{trait}': done → {os.path.basename(res_csv)}")

    summary_path = os.path.join(out_dir, "batch_gwas_summary.csv")
    pd.DataFrame(summary_rows).to_csv(summary_path, index=False)
    return {
        "summary_csv": summary_path,
        "per_trait": per_trait_outputs
    }