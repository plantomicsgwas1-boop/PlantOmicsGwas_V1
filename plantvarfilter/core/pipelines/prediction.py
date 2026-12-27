"""
PlantOmicsGWAS Core Pipeline - Genomic Prediction

Workflow wrapper for genomic prediction using an explicit PLINK BED/BIM/FAM
dataset and phenotype file.

The wrapper preserves the corrected genomic-prediction implementation and does
not perform hidden VCF-to-PLINK conversion.

Workflow outputs:
- prediction_dir
- prediction_results
- model_metrics
- bland_altman_plot
- prediction_scatter_plot
- prediction_algorithm
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Dict, Optional

import pandas as pd
from pysnptools.snpreader import Bed, Pheno

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.genomic_prediction_pipeline import GenomicPrediction
from plantvarfilter.helpers import HELPERS


SUPPORTED_ALGORITHMS = {
    "GBLUP",
    "LMM",
    "RandomForest",
    "XGBoost",
    "Ridge",
}


ALGORITHM_ALIASES = {
    "gblup": "GBLUP",
    "rrblup": "GBLUP",
    "rr-blup": "GBLUP",
    "blup": "GBLUP",

    "lmm": "LMM",
    "gp_lmm": "LMM",
    "fast-lmm": "LMM",
    "fastlmm": "LMM",

    "randomforest": "RandomForest",
    "random forest": "RandomForest",
    "random forest (ai)": "RandomForest",
    "rf": "RandomForest",

    "xgboost": "XGBoost",
    "xgboost (ai)": "XGBoost",
    "xgb": "XGBoost",

    "ridge": "Ridge",
    "ridge regression": "Ridge",
    "random_forest": "RandomForest",
}

# GBLUP (REML-estimated ridge penalty) is the standard genomic prediction
# model and the default when no algorithm is configured.
DEFAULT_ALGORITHM = "GBLUP"


class GenomicPredictionWrapperError(RuntimeError):
    """Raised when genomic prediction cannot be completed safely."""


def _require_nonempty_file(path: Any, label: str) -> Path:
    if not path:
        raise ValueError(f"Missing required input: {label}")

    result = Path(str(path)).expanduser().resolve()

    if not result.is_file():
        raise FileNotFoundError(f"{label} not found: {result}")

    if result.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {result}")

    return result


def _get_prediction_config(context: PipelineContext) -> Dict[str, Any]:
    """Settings from the 'genomic_prediction' section (step name) or the
    older 'prediction' section; 'model' is accepted for 'algorithm'."""
    cfg: Dict[str, Any] = {}

    for section in ("prediction", "genomic_prediction"):
        value = context.config.get(section)

        if value is None:
            continue

        if not isinstance(value, dict):
            raise ValueError(
                f"Configuration section '{section}' must be a mapping."
            )

        cfg.update(value)

    if "algorithm" not in cfg and "model" in cfg:
        cfg["algorithm"] = cfg["model"]

    return cfg


def _get_setting(
    context: PipelineContext,
    cfg: Dict[str, Any],
    key: str,
    default: Any = None,
) -> Any:
    value = context.get_input(key)

    if value is not None:
        return value

    if key in cfg:
        return cfg[key]

    return default


def _get_plink_prefix(context: PipelineContext) -> str:
    prefix = (
        context.get_input("plink_prefix")
        or context.get_input("bed_prefix")
    )

    if not prefix:
        raise ValueError(
            "Missing required input: plink_prefix. "
            "Genomic prediction requires PLINK BED/BIM/FAM input. "
            "If starting from VCF, run vcf_to_plink first."
        )

    prefix_str = str(Path(str(prefix)).expanduser())

    lower = prefix_str.lower()

    if lower.endswith(".bed"):
        prefix_str = prefix_str[:-4]
    elif lower.endswith(".bim"):
        prefix_str = prefix_str[:-4]
    elif lower.endswith(".fam"):
        prefix_str = prefix_str[:-4]

    prefix_path = Path(prefix_str).expanduser().resolve()

    files = [
        Path(f"{prefix_path}.bed"),
        Path(f"{prefix_path}.bim"),
        Path(f"{prefix_path}.fam"),
    ]

    invalid = []

    for path in files:
        if not path.is_file():
            invalid.append(f"missing: {path}")
        elif path.stat().st_size <= 0:
            invalid.append(f"empty: {path}")

    if invalid:
        raise FileNotFoundError(
            "Invalid PLINK binary dataset: "
            + "; ".join(invalid)
        )

    return str(prefix_path)


def _get_phenotype(context: PipelineContext) -> str:
    phenotype = (
        context.get_input("phenotype_file")
        or context.get_input("phenotype")
        or context.get_input("pheno")
    )

    return str(
        _require_nonempty_file(
            phenotype,
            "phenotype_file",
        )
    )


def _normalise_algorithm(value: Any) -> str:
    if value is None:
        return DEFAULT_ALGORITHM

    text = str(value).strip()

    if text in SUPPORTED_ALGORITHMS:
        return text

    alias = ALGORITHM_ALIASES.get(
        text.lower()
    )

    if alias:
        return alias

    raise ValueError(
        f"Unsupported genomic prediction algorithm: {value}. "
        f"Supported algorithms: {', '.join(sorted(SUPPORTED_ALGORITHMS))}"
    )


def _parse_float(
    value: Any,
    label: str,
    *,
    minimum: Optional[float] = None,
    maximum: Optional[float] = None,
) -> float:
    try:
        result = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{label} must be numeric."
        ) from exc

    if minimum is not None and result < minimum:
        raise ValueError(
            f"{label} must be >= {minimum}."
        )

    if maximum is not None and result > maximum:
        raise ValueError(
            f"{label} must be <= {maximum}."
        )

    return result


def _parse_int(
    value: Any,
    label: str,
    *,
    minimum: Optional[int] = None,
) -> int:
    try:
        result = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{label} must be an integer."
        ) from exc

    if minimum is not None and result < minimum:
        raise ValueError(
            f"{label} must be >= {minimum}."
        )

    return result


def _safe_metrics_from_dataframe(df: pd.DataFrame) -> Dict[str, Any]:
    metrics: Dict[str, Any] = {
        "rows": int(len(df)),
        "columns": list(map(str, df.columns)),
    }

    candidate_names = {
        "r2",
        "r_squared",
        "rmse",
        "mae",
        "pearson",
        "pearson_r",
        "correlation",
        "mse",
    }

    for column in df.columns:
        normalised = str(column).strip().lower()

        if normalised not in candidate_names:
            continue

        numeric = pd.to_numeric(
            df[column],
            errors="coerce",
        ).dropna()

        if numeric.empty:
            continue

        metrics[normalised] = {
            "mean": float(numeric.mean()),
            "min": float(numeric.min()),
            "max": float(numeric.max()),
        }

    return metrics


class GenomicPredictionStep(PipelineStep):
    step_id = "genomic_prediction"
    name = "Genomic Prediction"
    description = (
        "Run genomic prediction models from an explicit "
        "PLINK BED/BIM/FAM dataset."
    )
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_prediction_config(context)

        plink_prefix = _get_plink_prefix(context)
        phenotype = _get_phenotype(context)

        algorithm = _normalise_algorithm(
            _get_setting(
                context,
                cfg,
                "algorithm",
                DEFAULT_ALGORITHM,
            )
        )

        test_size = _parse_float(
            _get_setting(
                context,
                cfg,
                "test_size",
                0.3,
            ),
            "prediction.test_size",
            minimum=0.0,
            maximum=1.0,
        )

        if not 0.0 < test_size < 1.0:
            raise ValueError(
                "prediction.test_size must be strictly between 0 and 1."
            )

        estimators = _parse_int(
            _get_setting(
                context,
                cfg,
                "estimators",
                100,
            ),
            "prediction.estimators",
            minimum=1,
        )

        model_nr = _parse_int(
            _get_setting(
                context,
                cfg,
                "model_nr",
                5,
            ),
            "prediction.model_nr",
            minimum=1,
        )

        max_depth = _parse_int(
            _get_setting(
                context,
                cfg,
                "max_depth",
                3,
            ),
            "prediction.max_depth",
            minimum=1,
        )

        nr_jobs_value = context.get_input("threads")

        if nr_jobs_value is None:
            nr_jobs_value = cfg.get(
                "nr_jobs",
                cfg.get(
                    "threads",
                    getattr(context, "threads", 1),
                ),
            )

        nr_jobs = _parse_int(
            nr_jobs_value,
            "prediction.nr_jobs",
        )

        if nr_jobs == 0 or nr_jobs < -1:
            raise ValueError(
                "prediction.nr_jobs must be -1 or >= 1."
            )

        alpha = _parse_float(
            _get_setting(
                context,
                cfg,
                "alpha",
                1.0,
            ),
            "prediction.alpha",
            minimum=0.0,
        )

        out_dir = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "prediction"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        out_csv = (
            out_dir
            / "genomic_prediction_results.csv"
        )

        bland_png = (
            out_dir
            / "Bland_Altman_plot.png"
        )

        scatter_png = (
            out_dir
            / "GP_scatter_plot.png"
        )

        metrics_json = (
            out_dir
            / "model_metrics.json"
        )

        bed_file = f"{plink_prefix}.bed"
        bim_file = f"{plink_prefix}.bim"

        helper = HELPERS()

        try:
            chrom_mapping = helper.replace_with_integers(
                bim_file
            )
        except Exception as exc:
            raise GenomicPredictionWrapperError(
                f"Failed to build chromosome mapping from: {bim_file}"
            ) from exc

        try:
            bed = Bed(
                plink_prefix,
                count_A1=False,
                chrom_map=chrom_mapping,
            )

            pheno = Pheno(
                phenotype
            )

        except Exception as exc:
            raise GenomicPredictionWrapperError(
                "Failed to load PLINK genotype or phenotype data."
            ) from exc

        predictor = GenomicPrediction()

        try:
            if algorithm == "LMM":
                gp_df = predictor.run_lmm_gp(
                    bed_fixed=bed,
                    pheno=pheno,
                    genomic_predict_name=str(out_csv),
                    model_nr=model_nr,
                    add_log=print,
                    bed_file=bed_file,
                    chrom_mapping=chrom_mapping,
                )

            elif algorithm == "GBLUP":
                gp_df = predictor.run_gp_gblup(
                    bed_fixed=bed,
                    pheno=pheno,
                    bed_file=bed_file,
                    test_size=test_size,
                    genomic_predict_name=str(out_csv),
                    chrom_mapping=chrom_mapping,
                    add_log=print,
                    model_nr=model_nr,
                )

            elif algorithm == "RandomForest":
                gp_df = predictor.run_gp_rf(
                    bed_fixed=bed,
                    pheno=pheno,
                    bed_file=bed_file,
                    test_size=test_size,
                    estimators=estimators,
                    genomic_predict_name=str(out_csv),
                    chrom_mapping=chrom_mapping,
                    add_log=print,
                    model_nr=model_nr,
                    nr_jobs=nr_jobs,
                )

            elif algorithm == "Ridge":
                gp_df = predictor.run_gp_ridge(
                    bed_fixed=bed,
                    pheno=pheno,
                    bed_file=bed_file,
                    test_size=test_size,
                    alpha=alpha,
                    genomic_predict_name=str(out_csv),
                    chrom_mapping=chrom_mapping,
                    add_log=print,
                    model_nr=model_nr,
                )

            elif algorithm == "XGBoost":
                gp_df = predictor.run_gp_xg(
                    bed_fixed=bed,
                    pheno=pheno,
                    bed_file=bed_file,
                    test_size=test_size,
                    estimators=estimators,
                    genomic_predict_name=str(out_csv),
                    chrom_mapping=chrom_mapping,
                    add_log=print,
                    model_nr=model_nr,
                    max_dep_set=max_depth,
                    nr_jobs=nr_jobs,
                )

            else:
                raise GenomicPredictionWrapperError(
                    f"Unsupported algorithm after normalization: {algorithm}"
                )

        except Exception as exc:
            if isinstance(
                exc,
                GenomicPredictionWrapperError,
            ):
                raise

            raise GenomicPredictionWrapperError(
                f"Genomic prediction failed using {algorithm}: "
                f"{type(exc).__name__}: {exc}"
            ) from exc

        if not isinstance(
            gp_df,
            pd.DataFrame,
        ):
            raise GenomicPredictionWrapperError(
                "Genomic prediction implementation must return "
                "a pandas DataFrame."
            )

        if gp_df.empty:
            raise GenomicPredictionWrapperError(
                "Genomic prediction completed but returned no predictions."
            )

        if not out_csv.is_file():
            gp_df.to_csv(
                out_csv,
                index=False,
            )

        if (
            not out_csv.is_file()
            or out_csv.stat().st_size <= 0
        ):
            raise GenomicPredictionWrapperError(
                "Genomic prediction completed without producing a valid "
                f"results file: {out_csv}"
            )

        metrics = _safe_metrics_from_dataframe(
            gp_df
        )

        metrics.update(
            {
                "algorithm": algorithm,
                "test_size": test_size,
                "estimators": estimators,
                "model_nr": model_nr,
                "max_depth": max_depth,
                "nr_jobs": nr_jobs,
                "alpha": alpha,
            }
        )

        metrics_json.write_text(
            json.dumps(
                metrics,
                indent=2,
                sort_keys=True,
            ),
            encoding="utf-8",
        )

        if (
            not metrics_json.is_file()
            or metrics_json.stat().st_size <= 0
        ):
            raise GenomicPredictionWrapperError(
                "Failed to write genomic prediction model metrics."
            )

        try:
            predictor.plot_gp(
                gp_df,
                str(bland_png),
                algorithm,
            )

            predictor.plot_gp_scatter(
                gp_df,
                str(scatter_png),
                algorithm,
            )

        except Exception as exc:
            print(
                "[WARN] Genomic prediction plotting failed: "
                f"{exc}"
            )

        self.add_output(
            "prediction_dir",
            str(out_dir),
        )

        self.add_output(
            "prediction_results",
            str(out_csv.resolve()),
        )

        # Backward-compatible alias for code that still consumes the
        # historical key.
        self.add_output(
            "genomic_prediction_results",
            str(out_csv.resolve()),
        )

        self.add_output(
            "model_metrics",
            str(metrics_json.resolve()),
        )

        if (
            bland_png.is_file()
            and bland_png.stat().st_size > 0
        ):
            self.add_output(
                "bland_altman_plot",
                str(bland_png.resolve()),
            )

        if (
            scatter_png.is_file()
            and scatter_png.stat().st_size > 0
        ):
            self.add_output(
                "prediction_scatter_plot",
                str(scatter_png.resolve()),
            )

        self.add_output(
            "prediction_algorithm",
            algorithm,
        )

        self.result.message = (
            f"Genomic prediction completed successfully using {algorithm}."
        )


def create_step() -> GenomicPredictionStep:
    return GenomicPredictionStep()


__all__ = [
    "GenomicPredictionWrapperError",
    "GenomicPredictionStep",
    "create_step",
]