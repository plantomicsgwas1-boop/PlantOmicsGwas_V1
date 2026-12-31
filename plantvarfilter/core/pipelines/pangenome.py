"""
PlantOmicsGWAS Core Pipeline - Pangenome / PanGWAS

Wrappers for:
- plantvarfilter.pangenome_builder.build_pangenome_graph
- plantvarfilter.pangenome_module.graph_genotyping.genotype_pangenome_graph
- plantvarfilter.pangenome_module.pav_matrix_builder.GenePresenceAbsenceBuilder
- plantvarfilter.pangenome_module.vcf_pav_builder.VariantPAVBuilder
- plantvarfilter.pangenome_module.pangwas_pipeline
- plantvarfilter.pangenome_module.pangwas_plots

Design principles
-----------------
1. Pangenome graph construction, graph genotyping, PAV construction, and
   PanGWAS are separate computational stages.
2. A GFA/VG/GBZ graph is not itself an association-ready genotype matrix.
3. Graph-derived sample genotypes are represented as a multi-sample VCF
   before conversion to binary variant PAV.
4. Gene-PAV and variant-PAV are distinct data products.
5. Gene-PAV and variant-PAV must never overwrite the same workflow output key.
6. PanGWAS must use one explicit PAV source per run.
7. Legacy external ``pav_matrix`` input is supported only when its source
   can be determined explicitly.
8. PanGWAS provenance is recorded through ``pangwas_source``.
9. Variant-PAV can consume conventional filtered VCF, generic external VCF,
   or graph-derived cohort VCF.
10. Graph reference paths must be supplied explicitly for graph genotyping;
    the wrapper does not guess the coordinate-defining reference path.
"""

from __future__ import annotations

import inspect
import json
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence, Tuple

import numpy as np
import pandas as pd

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep

from plantvarfilter.pangenome_builder import build_pangenome_graph

from plantvarfilter.pangenome_module.graph_genotyping import (
    GraphSample,
    genotype_pangenome_graph,
    load_sample_manifest,
)

from plantvarfilter.pangenome_module.pav_matrix_builder import (
    GenePresenceAbsenceBuilder,
    OrthogroupPAVBuilder,
)

from plantvarfilter.pangenome_module.vcf_pav_builder import (
    DEFAULT_MIN_DP,
    DEFAULT_MIN_GQ,
    VariantPAVBuilder,
)

from plantvarfilter.pangenome_module.pangwas_pipeline import (
    DEFAULT_MIN_COUNT,
    load_covariates,
    load_phenotype,
    pangwas_joint,
    run_pangwas,
    split_variant_layers,
)

from plantvarfilter.pangenome_module.pangwas_plots import (
    plot_pangwas_manhattan,
)


class PangenomePipelineError(RuntimeError):
    """Raised when a pangenome workflow cannot be executed safely."""


# ----------------------------------------------------------------------
# Shared helpers
# ----------------------------------------------------------------------

def _get_pangenome_config(context: PipelineContext) -> Dict[str, Any]:
    config = context.config.get("pangenome", {})

    if config is None:
        return {}

    if not isinstance(config, dict):
        raise ValueError(
            "context.config['pangenome'] must be a dictionary."
        )

    return config


def _ensure_existing_file(path: Any, label: str) -> Path:
    if not path:
        raise ValueError(
            f"Missing required input: {label}"
        )

    result = Path(str(path)).expanduser().resolve()

    if not result.exists():
        raise FileNotFoundError(
            f"{label} not found: {result}"
        )

    if not result.is_file():
        raise ValueError(
            f"{label} is not a file: {result}"
        )

    if result.stat().st_size <= 0:
        raise ValueError(
            f"{label} is empty: {result}"
        )

    return result


def _ensure_existing_directory(path: Any, label: str) -> Path:
    if not path:
        raise ValueError(
            f"Missing required input: {label}"
        )

    result = Path(str(path)).expanduser().resolve()

    if not result.exists():
        raise FileNotFoundError(
            f"{label} not found: {result}"
        )

    if not result.is_dir():
        raise NotADirectoryError(
            f"{label} is not a directory: {result}"
        )

    return result


def _output_directory(context: PipelineContext) -> Path:
    out_dir = Path(context.output_dir).expanduser().resolve() / "pangenome"
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _graph_build_output_directory(context: PipelineContext) -> Path:
    out_dir = _output_directory(context) / "graph_build"
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _graph_genotyping_output_directory(context: PipelineContext) -> Path:
    out_dir = _output_directory(context) / "graph_genotyping"
    out_dir.mkdir(parents=True, exist_ok=True)
    return out_dir


def _input_or_config(
    context: PipelineContext,
    config: Dict[str, Any],
    key: str,
    default: Any = None,
) -> Any:
    value = context.get_input(key)

    if value is not None:
        return value

    if key in config:
        return config[key]

    return default


def _as_bool(value: Any, name: str) -> bool:
    if isinstance(value, bool):
        return value

    if value is None:
        return False

    if isinstance(value, (int, np.integer)):
        if int(value) in {0, 1}:
            return bool(value)

    text = str(value).strip().lower()

    if text in {"1", "true", "yes", "y", "on"}:
        return True

    if text in {"0", "false", "no", "n", "off", ""}:
        return False

    raise ValueError(
        f"{name} must be a boolean value."
    )


def _as_positive_int(
    value: Any,
    name: str,
    default: Optional[int] = None,
) -> int:
    if value is None:
        if default is None:
            raise ValueError(
                f"{name} is required."
            )
        value = default

    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{name} must be an integer."
        ) from exc

    if parsed < 1:
        raise ValueError(
            f"{name} must be >= 1."
        )

    return parsed


def _as_nonnegative_int(
    value: Any,
    name: str,
    default: int = 0,
) -> int:
    if value is None:
        value = default

    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"{name} must be an integer."
        ) from exc

    if parsed < 0:
        raise ValueError(
            f"{name} must be >= 0."
        )

    return parsed


def _normalise_reference_paths(value: Any) -> List[str]:
    if value is None:
        return []

    if isinstance(value, str):
        text = value.strip()

        if not text:
            return []

        if "," in text:
            values = [
                item.strip()
                for item in text.split(",")
                if item.strip()
            ]
        else:
            values = [
                item.strip()
                for item in text.split()
                if item.strip()
            ]

    elif isinstance(value, Sequence):
        values = [
            str(item).strip()
            for item in value
            if str(item).strip()
        ]

    else:
        raise TypeError(
            "reference_paths must be a sequence of graph path names "
            "or a comma-separated string."
        )

    seen = set()
    result: List[str] = []

    for item in values:
        if item in seen:
            raise ValueError(
                f"Duplicate graph reference path: {item}"
            )

        seen.add(item)
        result.append(item)

    return result


def _normalise_graph_samples(value: Any) -> List[GraphSample]:
    if value is None:
        return []

    if isinstance(value, GraphSample):
        return [value]

    if isinstance(value, Mapping):
        return [
            GraphSample(
                sample_id=str(
                    value.get(
                        "sample_id",
                        value.get(
                            "sample",
                            value.get("id", ""),
                        ),
                    )
                ),
                read1=str(
                    value.get(
                        "read1",
                        value.get(
                            "r1",
                            value.get("fastq1", ""),
                        ),
                    )
                ),
                read2=(
                    str(
                        value.get(
                            "read2",
                            value.get(
                                "r2",
                                value.get("fastq2"),
                            ),
                        )
                    )
                    if value.get(
                        "read2",
                        value.get(
                            "r2",
                            value.get("fastq2"),
                        ),
                    )
                    else None
                ),
            )
        ]

    if not isinstance(value, Sequence) or isinstance(
        value,
        (str, bytes),
    ):
        raise TypeError(
            "graph_samples must be a sequence of GraphSample objects "
            "or sample dictionaries."
        )

    samples: List[GraphSample] = []

    for index, item in enumerate(value, start=1):
        if isinstance(item, GraphSample):
            samples.append(item)
            continue

        if not isinstance(item, Mapping):
            raise TypeError(
                f"graph_samples item {index} must be a GraphSample "
                "or dictionary."
            )

        sample_id = item.get(
            "sample_id",
            item.get(
                "sample",
                item.get("id"),
            ),
        )

        read1 = item.get(
            "read1",
            item.get(
                "r1",
                item.get("fastq1"),
            ),
        )

        read2 = item.get(
            "read2",
            item.get(
                "r2",
                item.get("fastq2"),
            ),
        )

        if sample_id is None:
            raise ValueError(
                f"graph_samples item {index} has no sample_id."
            )

        if read1 is None:
            raise ValueError(
                f"graph_samples item {index} has no read1."
            )

        samples.append(
            GraphSample(
                sample_id=str(sample_id),
                read1=str(read1),
                read2=str(read2) if read2 else None,
            )
        )

    return samples


def _normalise_pav_source(value: Any) -> Optional[str]:
    if value is None:
        return None

    source = str(value).strip().lower()

    aliases = {
        "gene": "gene",
        "genes": "gene",
        "gene_pav": "gene",
        "gene-pav": "gene",
        "gene_pav_matrix": "gene",

        "variant": "variant",
        "variants": "variant",
        "vcf": "variant",
        "vcf_pav": "variant",
        "variant_pav": "variant",
        "variant-pav": "variant",
        "variant_pav_matrix": "variant",

        "graph": "variant",
        "graph_vcf": "variant",
        "graph-variant": "variant",
        "graph_variant": "variant",

        "joint": "joint",
        "combined": "joint",
        "snp_sv_pav": "joint",
    }

    if source not in aliases:
        raise ValueError(
            "pav_source must identify the gene-PAV, variant-PAV or joint "
            "route. Accepted values include: gene, gene_pav, variant, "
            "variant_pav, vcf, graph, graph_vcf, joint."
        )

    return aliases[source]


def _validate_pav_dataframe(
    pav: pd.DataFrame,
    source: str,
    allow_dosage: bool = False,
) -> pd.DataFrame:
    """
    Basic structural validation before passing the matrix to PanGWAS.

    Values must be 0, 1 or missing, or with ``allow_dosage`` (variant
    matrices built with encoding='dosage') non-negative allele counts.

    Detailed marker filtering and statistical validation remain the
    responsibility of pangwas_pipeline.run_pangwas().
    """

    if not isinstance(pav, pd.DataFrame):
        raise TypeError(
            "PAV matrix must be a pandas DataFrame."
        )

    if pav.empty:
        raise ValueError(
            "PAV matrix is empty."
        )

    if pav.index.has_duplicates:
        duplicated = (
            pav.index[
                pav.index.duplicated()
            ]
            .astype(str)
            .tolist()
        )

        raise ValueError(
            "Duplicate PAV sample IDs detected: "
            + ", ".join(duplicated[:10])
        )

    if pav.columns.has_duplicates:
        duplicated = (
            pav.columns[
                pav.columns.duplicated()
            ]
            .astype(str)
            .tolist()
        )

        raise ValueError(
            "Duplicate PAV marker IDs detected: "
            + ", ".join(duplicated[:10])
        )

    if pav.shape[0] < 2:
        raise ValueError(
            "PAV matrix must contain at least two samples."
        )

    if pav.shape[1] < 1:
        raise ValueError(
            "PAV matrix does not contain any markers."
        )

    numeric = pav.apply(
        pd.to_numeric,
        errors="coerce",
    )

    original_non_missing = pav.notna()
    failed_conversion = (
        original_non_missing
        & numeric.isna()
    )

    if failed_conversion.any().any():
        bad_columns = failed_conversion.any(
            axis=0
        )

        names = [
            str(col)
            for col in failed_conversion.columns[
                bad_columns
            ]
        ]

        raise ValueError(
            "PAV matrix contains non-numeric values in marker columns: "
            + ", ".join(names[:10])
        )

    finite_values = numeric.to_numpy(
        dtype=float
    )

    finite_mask = np.isfinite(
        finite_values
    )

    if finite_mask.any():
        observed = finite_values[
            finite_mask
        ]

        if allow_dosage:
            invalid = (observed < 0) | ~np.isclose(observed, np.round(observed))
        else:
            invalid = (
                ~np.isclose(
                    observed,
                    0.0,
                )
                & ~np.isclose(
                    observed,
                    1.0,
                )
            )

        if invalid.any() and allow_dosage:
            examples = np.unique(observed[invalid])[:10]
            raise ValueError(
                f"{source.capitalize()} dosage matrix contains negative or "
                "non-integer values. Examples: " + ", ".join(map(str, examples))
            )

        if invalid.any():
            examples = np.unique(
                observed[invalid]
            )[:10]

            raise ValueError(
                f"{source.capitalize()} PAV matrix contains values other "
                "than 0, 1, or missing values. Examples: "
                + ", ".join(map(str, examples))
            )

    numeric.index = pav.index.astype(
        str
    )

    numeric.columns = pav.columns.astype(
        str
    )

    return numeric


def _load_pav_matrix(
    path: Path,
    source: str,
    allow_dosage: bool = False,
) -> pd.DataFrame:
    try:
        pav = pd.read_csv(
            path,
            index_col=0,
        )
    except Exception as exc:
        raise PangenomePipelineError(
            f"Unable to read {source} PAV matrix: {path}"
        ) from exc

    return _validate_pav_dataframe(
        pav=pav,
        source=source,
        allow_dosage=allow_dosage,
    )


def _load_site_mapping(path: Optional[Path]) -> Optional[Dict[str, str]]:
    """marker -> site mapping from a VariantPAVBuilder annotation table."""
    if path is None or not Path(path).is_file():
        return None
    ann = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    if not {"marker", "site"} <= set(ann.columns):
        raise PangenomePipelineError(
            f"Variant annotation {path} lacks the 'marker' and 'site' columns."
        )
    return dict(zip(ann["marker"], ann["site"]))


def _write_provenance(path: Path, record: Dict[str, Any]) -> Path:
    def default(value: Any) -> Any:
        if isinstance(value, (np.integer,)):
            return int(value)
        if isinstance(value, (np.floating,)):
            return float(value)
        if isinstance(value, Path):
            return str(value)
        if isinstance(value, pd.DataFrame):
            return value.to_dict("records")
        return str(value)

    with open(path, "w", encoding="utf-8") as handle:
        json.dump(record, handle, indent=2, default=default)
    return path


def _load_external_kinship(
    path: str,
) -> pd.DataFrame:
    """
    Load a labelled external kinship matrix.

    Unlabelled .npy matrices are intentionally rejected because sample
    order cannot be verified safely.
    """

    kinship_path = _ensure_existing_file(
        path,
        "kinship_file",
    )

    if kinship_path.suffix.lower() == ".npy":
        raise ValueError(
            "Unlabelled .npy kinship matrices are not accepted by the "
            "PanGWAS workflow because sample order cannot be verified. "
            "Provide a labelled CSV/TSV square matrix."
        )

    try:
        kinship = pd.read_csv(
            kinship_path,
            sep=None,
            engine="python",
            index_col=0,
        )
    except Exception as exc:
        raise PangenomePipelineError(
            f"Could not read kinship matrix: {kinship_path}"
        ) from exc

    if kinship.empty:
        raise ValueError(
            "Kinship matrix is empty."
        )

    if kinship.shape[0] != kinship.shape[1]:
        raise ValueError(
            "Kinship matrix must be square."
        )

    if kinship.index.has_duplicates:
        raise ValueError(
            "Kinship matrix contains duplicate row sample IDs."
        )

    if kinship.columns.has_duplicates:
        raise ValueError(
            "Kinship matrix contains duplicate column sample IDs."
        )

    kinship.index = kinship.index.astype(
        str
    )

    kinship.columns = kinship.columns.astype(
        str
    )

    if set(kinship.index) != set(
        kinship.columns
    ):
        raise ValueError(
            "Kinship matrix row and column sample IDs do not match."
        )

    kinship = kinship.loc[
        kinship.index,
        kinship.index,
    ]

    kinship = kinship.apply(
        pd.to_numeric,
        errors="coerce",
    )

    matrix = kinship.to_numpy(
        dtype=float
    )

    if not np.all(
        np.isfinite(matrix)
    ):
        raise ValueError(
            "Kinship matrix contains non-finite values."
        )

    if not np.allclose(
        matrix,
        matrix.T,
        atol=1e-8,
        rtol=1e-8,
    ):
        raise ValueError(
            "Kinship matrix is not symmetric."
        )

    eigenvalues = np.linalg.eigvalsh(
        (matrix + matrix.T) / 2.0
    )

    tolerance = max(
        1e-8,
        1e-8
        * float(
            np.max(
                np.abs(eigenvalues)
            )
        ),
    )

    if float(
        eigenvalues.min()
    ) < -tolerance:
        raise ValueError(
            "Kinship matrix is not positive semi-definite. "
            f"Minimum eigenvalue: {eigenvalues.min():.6g}"
        )

    return kinship


def _pangwas_extra_config(
    context: PipelineContext,
    pangenome_cfg: Dict[str, Any],
) -> Dict[str, Any]:
    """
    Collect optional PanGWAS statistical/QC configuration.

    Values absent from configuration are not injected; therefore defaults
    in pangwas_pipeline.py remain authoritative.
    """

    allowed = (
        "max_marker_missingness",
        "min_presence_count",
        "min_absence_count",
        "case_value",
        "alpha",
        "reml_log_delta_min",
        "reml_log_delta_max",
        "logistic_max_iter",
        "logistic_tolerance",
        "logistic_firth",
        "loco",
        "lmm_missing",
    )

    extra: Dict[str, Any] = {}

    for key in allowed:
        value = context.get_input(
            key
        )

        if value is None:
            value = pangenome_cfg.get(
                key
            )

        if value is not None:
            extra[key] = value

    if "loco" in extra:
        extra["loco"] = _as_bool(extra["loco"], "loco")

    if "logistic_firth" in extra:
        extra["logistic_firth"] = str(extra["logistic_firth"]).strip().lower()

    if "lmm_missing" in extra:
        extra["lmm_missing"] = str(extra["lmm_missing"]).strip().lower()

    return extra


def _call_run_pangwas(
    pav: pd.DataFrame,
    y: Any,
    category: str,
    method: str,
    covariates: Any,
    extra: Dict[str, Any],
    kinship_file: Optional[str] = None,
):
    """
    Call run_pangwas while respecting the actual installed function signature.

    This keeps the core wrapper compatible with the corrected PanGWAS module
    without silently ignoring requested features.
    """

    signature = inspect.signature(
        run_pangwas
    )

    parameters = signature.parameters

    kwargs: Dict[str, Any] = {
        "pav": pav,
        "y": y,
        "category": category,
        "method": method,
    }

    if "covariates" in parameters:
        kwargs["covariates"] = covariates

    elif covariates is not None:
        raise PangenomePipelineError(
            "Covariates were requested, but the installed run_pangwas() "
            "does not expose a covariates parameter."
        )

    if "extra" in parameters:
        kwargs["extra"] = extra

    else:
        unsupported = []

        for key, value in extra.items():
            if key in parameters:
                kwargs[key] = value
            else:
                unsupported.append(
                    key
                )

        if unsupported:
            raise PangenomePipelineError(
                "The following configured PanGWAS options are not supported "
                "by the installed run_pangwas() signature: "
                + ", ".join(
                    sorted(unsupported)
                )
            )

    if kinship_file:
        if "kinship_path" in parameters:
            kwargs["kinship_path"] = kinship_file

        elif "kinship_file" in parameters:
            kwargs["kinship_file"] = kinship_file

        elif "kinship" in parameters:
            kwargs["kinship"] = _load_external_kinship(
                kinship_file
            )

        elif "extra" in parameters:
            kwargs["extra"] = dict(
                kwargs.get(
                    "extra",
                    {},
                )
            )

            kwargs["extra"][
                "kinship_file"
            ] = kinship_file

        else:
            raise PangenomePipelineError(
                "kinship_file was provided, but the installed "
                "run_pangwas() implementation exposes no supported "
                "kinship input."
            )

    return run_pangwas(
        **kwargs
    )


# ======================================================================
# Pangenome Graph Construction
# ======================================================================

class PangenomeGraphStep(PipelineStep):
    """
    Build a pangenome graph from multiple genome assemblies.

    This step performs graph construction only. It does not generate
    sample-level graph genotypes or association-ready marker matrices.
    """

    step_id = "pangenome_graph"
    name = "Pangenome Graph Construction"
    description = (
        "Construct a pangenome graph from multiple genome assemblies."
    )

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        pangenome_cfg = _get_pangenome_config(
            context
        )

        assemblies_input = _input_or_config(
            context,
            pangenome_cfg,
            "assemblies_input",
        )

        if not assemblies_input:
            raise ValueError(
                "Missing assemblies_input for pangenome graph construction."
            )

        if isinstance(
            assemblies_input,
            (str, Path),
        ):
            assembly_path = Path(
                str(assemblies_input)
            ).expanduser().resolve()

            if not assembly_path.exists():
                raise FileNotFoundError(
                    f"assemblies_input not found: {assembly_path}"
                )

            assemblies_value: Any = str(
                assembly_path
            )

        elif isinstance(
            assemblies_input,
            Sequence,
        ):
            assemblies_value = []

            for item in assemblies_input:
                item_path = Path(
                    str(item)
                ).expanduser().resolve()

                if not item_path.exists():
                    raise FileNotFoundError(
                        f"Assembly input not found: {item_path}"
                    )

                if not item_path.is_file():
                    raise ValueError(
                        f"Assembly input is not a file: {item_path}"
                    )

                assemblies_value.append(
                    str(item_path)
                )

            if len(
                assemblies_value
            ) < 2:
                raise ValueError(
                    "At least two assembly FASTA files are required "
                    "to build a pangenome graph."
                )

        else:
            raise TypeError(
                "assemblies_input must be a directory path, FASTA path, "
                "or sequence of FASTA paths."
            )

        out_dir = _graph_build_output_directory(
            context
        )

        mode = str(
            _input_or_config(
                context,
                pangenome_cfg,
                "mode",
                "full",
            )
        ).strip().lower()

        if mode not in {
            "full",
            "fast",
        }:
            raise ValueError(
                "Pangenome graph mode must be 'full' or 'fast'."
            )

        subset_n = _as_positive_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "subset_n",
                25,
            ),
            "subset_n",
            default=25,
        )

        threads = _as_positive_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "threads",
                8,
            ),
            "threads",
            default=8,
        )

        minigraph_preset = str(
            _input_or_config(
                context,
                pangenome_cfg,
                "minigraph_preset",
                "ggs",
            )
        ).strip()

        if not minigraph_preset:
            raise ValueError(
                "minigraph_preset must not be empty."
            )

        backbone_strategy = str(
            _input_or_config(
                context,
                pangenome_cfg,
                "backbone_strategy",
                "largest",
            )
        ).strip().lower()

        if backbone_strategy not in {
            "largest",
            "first",
        }:
            raise ValueError(
                "backbone_strategy must be 'largest' or 'first'."
            )

        backbone = _input_or_config(
            context,
            pangenome_cfg,
            "backbone",
        )

        if backbone:
            backbone = str(
                Path(
                    str(backbone)
                ).expanduser().resolve()
            )

        vg_gzip_only = _as_bool(
            _input_or_config(
                context,
                pangenome_cfg,
                "vg_gzip_only",
                False,
            ),
            "vg_gzip_only",
        )

        try:
            result = build_pangenome_graph(
                assemblies_input=assemblies_value,
                output_dir=str(out_dir),
                mode=mode,
                subset_n=subset_n,
                threads=threads,
                minigraph_preset=minigraph_preset,
                backbone_strategy=backbone_strategy,
                backbone=backbone,
                logger=None,
                vg_gzip_only=vg_gzip_only,
            )

        except TypeError as exc:
            if "backbone" not in str(exc):
                raise

            if backbone is not None:
                raise PangenomePipelineError(
                    "An explicit pangenome backbone was requested, but the "
                    "installed build_pangenome_graph() implementation does "
                    "not support the 'backbone' parameter."
                ) from exc

            result = build_pangenome_graph(
                assemblies_input=assemblies_value,
                output_dir=str(out_dir),
                mode=mode,
                subset_n=subset_n,
                threads=threads,
                minigraph_preset=minigraph_preset,
                backbone_strategy=backbone_strategy,
                logger=None,
                vg_gzip_only=vg_gzip_only,
            )

        gfa = _ensure_existing_file(
            result.pangenome_gfa,
            "generated pangenome GFA",
        )

        vg_value = getattr(
            result,
            "pangenome_vg",
            None,
        )

        vg_gz_value = getattr(
            result,
            "pangenome_vg_gz",
            None,
        )

        manifest_value = getattr(
            result,
            "manifest_tsv",
            None,
        )

        report_value = getattr(
            result,
            "report_txt",
            None,
        )

        log_value = getattr(
            result,
            "log_txt",
            None,
        )

        self.add_output(
            "pangenome_dir",
            str(out_dir),
        )

        self.add_output(
            "pangenome_gfa",
            str(gfa),
        )

        if vg_value:
            vg_path = Path(
                str(vg_value)
            ).expanduser().resolve()

            if vg_path.exists():
                self.add_output(
                    "pangenome_vg",
                    str(vg_path),
                )

        if vg_gz_value:
            vg_gz_path = Path(
                str(vg_gz_value)
            ).expanduser().resolve()

            if vg_gz_path.exists():
                self.add_output(
                    "pangenome_vg_gz",
                    str(vg_gz_path),
                )

        if manifest_value:
            manifest_path = _ensure_existing_file(
                manifest_value,
                "pangenome assembly manifest",
            )

            self.add_output(
                "pangenome_manifest",
                str(manifest_path),
            )

        if report_value:
            report_path = _ensure_existing_file(
                report_value,
                "pangenome construction report",
            )

            self.add_output(
                "pangenome_report",
                str(report_path),
            )

        if log_value:
            log_path = _ensure_existing_file(
                log_value,
                "pangenome construction log",
            )

            self.add_output(
                "pangenome_log",
                str(log_path),
            )

        self.result.message = (
            "Pangenome graph constructed successfully. "
            "Graph construction does not itself constitute graph genotyping."
        )


# ======================================================================
# Graph Genotyping
# ======================================================================

class GraphGenotypingStep(PipelineStep):
    """
    Map sequencing reads to a pangenome graph and produce a graph-derived
    multi-sample cohort VCF.

    The resulting graph_vcf is suitable for downstream VariantPAVBuilder.
    """

    step_id = "graph_genotyping"
    name = "Pangenome Graph Genotyping"
    description = (
        "Map short-read samples to a pangenome graph and produce "
        "a graph-derived cohort VCF."
    )

    def _resolve_graph(
        self,
        context: PipelineContext,
        pangenome_cfg: Dict[str, Any],
    ) -> Path:
        candidates = [
            context.get_input(
                "graph_path"
            ),
            context.get_input(
                "pangenome_gfa"
            ),
            context.get_input(
                "mapping_graph"
            ),
            pangenome_cfg.get(
                "graph_path"
            ),
            pangenome_cfg.get(
                "pangenome_gfa"
            ),
            pangenome_cfg.get(
                "mapping_graph"
            ),
        ]

        graph = next(
            (
                value
                for value in candidates
                if value
            ),
            None,
        )

        if graph is None:
            expected = (
                _graph_build_output_directory(
                    context
                )
                / "pangenome.gfa"
            )

            if expected.exists():
                graph = expected

        return _ensure_existing_file(
            graph,
            "graph_path/pangenome_gfa/mapping_graph",
        )

    def _resolve_samples(
        self,
        context: PipelineContext,
        pangenome_cfg: Dict[str, Any],
    ) -> List[GraphSample]:
        manifest = (
            context.get_input(
                "sample_manifest"
            )
            or pangenome_cfg.get(
                "sample_manifest"
            )
        )

        graph_samples = (
            context.get_input(
                "graph_samples"
            )
        )

        if graph_samples is None:
            graph_samples = pangenome_cfg.get(
                "graph_samples"
            )

        if manifest and graph_samples:
            raise PangenomePipelineError(
                "Provide either sample_manifest or graph_samples for graph "
                "genotyping, not both."
            )

        if manifest:
            manifest_path = _ensure_existing_file(
                manifest,
                "sample_manifest",
            )

            samples = load_sample_manifest(
                str(manifest_path)
            )

        elif graph_samples is not None:
            samples = _normalise_graph_samples(
                graph_samples
            )

        else:
            raise PangenomePipelineError(
                "Graph genotyping requires either sample_manifest or "
                "graph_samples."
            )

        if not samples:
            raise PangenomePipelineError(
                "No graph-genotyping samples were resolved."
            )

        return samples

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        pangenome_cfg = _get_pangenome_config(
            context
        )

        graph_path = self._resolve_graph(
            context,
            pangenome_cfg,
        )

        samples = self._resolve_samples(
            context,
            pangenome_cfg,
        )

        reference_paths = _normalise_reference_paths(
            context.get_input(
                "reference_paths"
            )
            if context.get_input(
                "reference_paths"
            ) is not None
            else pangenome_cfg.get(
                "reference_paths"
            )
        )

        if not reference_paths:
            raise PangenomePipelineError(
                "Graph genotyping requires explicit reference_paths. "
                "The wrapper will not guess which graph path defines "
                "VCF coordinates."
            )

        threads = _as_positive_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "threads",
                8,
            ),
            "threads",
            default=8,
        )

        min_mapq = _as_nonnegative_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "min_mapq",
                0,
            ),
            "min_mapq",
            default=0,
        )

        min_base_quality = _as_nonnegative_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "min_base_quality",
                0,
            ),
            "min_base_quality",
            default=0,
        )

        ploidy = _as_positive_int(
            _input_or_config(
                context,
                pangenome_cfg,
                "ploidy",
                2,
            ),
            "ploidy",
            default=2,
        )

        if ploidy not in {
            1,
            2,
        }:
            raise ValueError(
                "The current graph-genotyping route supports ploidy 1 or 2."
            )

        keep_raw_gam = _as_bool(
            _input_or_config(
                context,
                pangenome_cfg,
                "keep_raw_gam",
                True,
            ),
            "keep_raw_gam",
        )

        keep_raw_vcf = _as_bool(
            _input_or_config(
                context,
                pangenome_cfg,
                "keep_raw_vcf",
                False,
            ),
            "keep_raw_vcf",
        )

        out_dir = _graph_genotyping_output_directory(
            context
        )

        result = genotype_pangenome_graph(
            graph_path=str(graph_path),
            samples=samples,
            output_dir=str(out_dir),
            reference_paths=reference_paths,
            threads=threads,
            min_mapq=min_mapq,
            min_base_quality=min_base_quality,
            ploidy=ploidy,
            keep_raw_gam=keep_raw_gam,
            keep_raw_vcf=keep_raw_vcf,
            logger=None,
        )

        mapping_graph = _ensure_existing_file(
            result.mapping_graph,
            "graph mapping/calling representation",
        )

        graph_sites_vcf = _ensure_existing_file(
            result.graph_sites_vcf_gz,
            "graph-defined sites VCF",
        )

        graph_vcf = _ensure_existing_file(
            result.cohort_vcf_gz,
            "graph-derived cohort VCF",
        )

        graph_vcf_index = _ensure_existing_file(
            result.cohort_vcf_index,
            "graph-derived cohort VCF index",
        )

        manifest = _ensure_existing_file(
            result.sample_manifest_tsv,
            "graph genotyping manifest",
        )

        report = _ensure_existing_file(
            result.report_txt,
            "graph genotyping report",
        )

        log_file = _ensure_existing_file(
            result.log_txt,
            "graph genotyping log",
        )

        self.add_output(
            "graph_genotyping_dir",
            str(out_dir),
        )

        self.add_output(
            "graph_mapping_graph",
            str(mapping_graph),
        )

        self.add_output(
            "graph_sites_vcf",
            str(graph_sites_vcf),
        )

        self.add_output(
            "graph_vcf",
            str(graph_vcf),
        )

        self.add_output(
            "graph_vcf_index",
            str(graph_vcf_index),
        )

        self.add_output(
            "graph_genotyping_manifest",
            str(manifest),
        )

        self.add_output(
            "graph_genotyping_report",
            str(report),
        )

        self.add_output(
            "graph_genotyping_log",
            str(log_file),
        )

        self.result.message = (
            f"Graph genotyping completed successfully for {len(samples)} "
            "sample(s); graph-derived cohort VCF is ready for variant-PAV "
            "construction."
        )


# ======================================================================
# Gene PAV
# ======================================================================

class PAVMatrixStep(PipelineStep):
    """
    Build a gene presence/absence matrix.

    The legacy step ID ``pav_matrix`` is retained for compatibility.
    The produced data key is explicitly ``gene_pav_matrix``.
    """

    step_id = "pav_matrix"
    name = "Gene PAV Matrix Construction"
    description = (
        "Build gene presence/absence matrix from OrthoFinder orthogroups "
        "(recommended) or from GFF/GTF gene IDs."
    )

    def _execute_orthogroups(
        self,
        context: PipelineContext,
        pangenome_cfg: Dict[str, Any],
        orthogroups_file: Any,
    ) -> None:
        og_path = _ensure_existing_file(orthogroups_file, "orthogroups_file")
        out_dir = _output_directory(context)

        unassigned = (context.get_input("orthogroups_unassigned_file")
                      or pangenome_cfg.get("orthogroups_unassigned_file"))
        unassigned_path = (_ensure_existing_file(unassigned, "orthogroups_unassigned_file")
                           if unassigned else None)

        sample_map_file = (context.get_input("orthogroup_sample_map")
                           or pangenome_cfg.get("orthogroup_sample_map"))
        sample_map = None
        if sample_map_file:
            smap = pd.read_csv(
                _ensure_existing_file(sample_map_file, "orthogroup_sample_map"),
                sep=None, engine="python", header=None, dtype=str,
            )
            if smap.shape[1] < 2:
                raise ValueError(
                    "orthogroup_sample_map needs two columns: OrthoFinder "
                    "accession name and sample ID."
                )
            sample_map = dict(zip(smap.iloc[:, 0].str.strip(), smap.iloc[:, 1].str.strip()))

        builder = OrthogroupPAVBuilder(
            str(og_path),
            unassigned_path=str(unassigned_path) if unassigned_path else None,
            sample_map=sample_map,
            soft_core_fraction=float(pangenome_cfg.get("soft_core_fraction", 0.95)),
        )

        out_matrix = out_dir / "gene_pav_matrix.csv"
        out_cn = out_dir / "gene_copy_number.csv"
        out_ann = out_dir / "gene_pav_annotation.tsv"
        builder.save(str(out_matrix), str(out_cn), str(out_ann))
        _load_pav_matrix(out_matrix, source="gene")

        counts = builder.annotation_["category"].value_counts().to_dict()
        self.add_output("pangenome_dir", str(out_dir))
        self.add_output("gene_pav_matrix", str(out_matrix))
        self.add_output("gene_copy_number", str(out_cn))
        self.add_output("gene_pav_annotation", str(out_ann))
        self.add_output("gene_pav_origin", "orthogroups")
        self.result.message = (
            "Gene PAV matrix generated from OrthoFinder orthogroups: "
            + ", ".join(f"{k}={v}" for k, v in sorted(counts.items()))
        )

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        pangenome_cfg = _get_pangenome_config(
            context
        )

        orthogroups_file = (
            context.get_input("orthogroups_file")
            or pangenome_cfg.get("orthogroups_file")
        )

        if orthogroups_file:
            self._execute_orthogroups(context, pangenome_cfg, orthogroups_file)
            return

        gff_dir = (
            context.get_input(
                "gff_dir"
            )
            or context.get_input(
                "pav_input"
            )
        )

        if not gff_dir:
            raise ValueError(
                "Gene PAV construction needs orthogroups_file (OrthoFinder "
                "Orthogroups.GeneCount.tsv or Orthogroups.tsv; recommended) "
                "or gff_dir."
            )

        gff_dir_path = _ensure_existing_directory(
            gff_dir,
            "gff_dir or pav_input",
        )

        out_dir = _output_directory(
            context
        )

        pangenome_cfg = _get_pangenome_config(
            context
        )

        sample_list = (
            context.get_input(
                "sample_list"
            )
            or pangenome_cfg.get(
                "sample_list"
            )
        )

        gene_id_field = (
            context.get_input(
                "gene_id_field"
            )
            or pangenome_cfg.get(
                "gene_id_field",
                "ID",
            )
        )

        max_genes = context.get_input(
            "max_genes"
        )

        if max_genes is None:
            max_genes = pangenome_cfg.get(
                "max_genes"
            )

        if max_genes is not None:
            max_genes = int(
                max_genes
            )

            if max_genes < 0:
                raise ValueError(
                    "max_genes must be >= 0."
                )

        sort_genes_value = context.get_input(
            "sort_genes"
        )

        if sort_genes_value is None:
            sort_genes_value = pangenome_cfg.get(
                "sort_genes",
                True,
            )

        sort_genes = _as_bool(
            sort_genes_value,
            "sort_genes",
        )

        out_matrix = (
            out_dir
            / "gene_pav_matrix.csv"
        )

        builder = GenePresenceAbsenceBuilder(
            gff_dir=str(gff_dir_path),
            sample_list=sample_list,
            gene_id_field=str(gene_id_field),
            max_genes=max_genes,
            sort_genes=sort_genes,
        )

        matrix_path = builder.save_matrix(
            str(out_matrix)
        )

        matrix_path = _ensure_existing_file(
            matrix_path,
            "generated gene PAV matrix",
        )

        _load_pav_matrix(
            matrix_path,
            source="gene",
        )

        self.add_output(
            "pangenome_dir",
            str(out_dir),
        )

        self.add_output(
            "gene_pav_matrix",
            str(matrix_path),
        )

        self.add_output(
            "gene_pav_origin",
            "gene_ids",
        )

        self.result.message = (
            "Gene PAV matrix generated from GFF/GTF gene IDs. Gene IDs are "
            "only comparable when annotations share one ID space; use "
            "orthogroups_file for independently annotated genomes."
        )


# ======================================================================
# Variant PAV
# ======================================================================

class VCFPAVStep(PipelineStep):
    """
    Build a binary variant presence/absence matrix from a multi-sample VCF.

    Accepted VCF sources:
    - graph_vcf: graph-genotyped cohort VCF
    - filtered_vcf: conventional processed VCF
    - vcf: externally supplied generic VCF

    The produced data key is explicitly ``variant_pav_matrix``.
    """

    step_id = "vcf_pav"
    name = "Variant PAV Matrix Construction"
    description = (
        "Build variant presence/absence matrix from a multi-sample VCF."
    )

    def _resolve_vcf(
        self,
        context: PipelineContext,
    ) -> Tuple[Path, str]:
        graph_vcf = context.get_input(
            "graph_vcf"
        )

        filtered_vcf = context.get_input(
            "filtered_vcf"
        )

        external_vcf = context.get_input(
            "vcf"
        )

        if graph_vcf:
            return (
                _ensure_existing_file(
                    graph_vcf,
                    "graph_vcf",
                ),
                "graph",
            )

        if filtered_vcf:
            return (
                _ensure_existing_file(
                    filtered_vcf,
                    "filtered_vcf",
                ),
                "conventional",
            )

        if external_vcf:
            return (
                _ensure_existing_file(
                    external_vcf,
                    "vcf",
                ),
                "external",
            )

        raise PangenomePipelineError(
            "Variant-PAV construction requires one multi-sample VCF input: "
            "graph_vcf, filtered_vcf, or vcf."
        )

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        vcf_path, vcf_source = self._resolve_vcf(
            context
        )

        out_dir = _output_directory(
            context
        )

        pangenome_cfg = _get_pangenome_config(
            context
        )

        max_variants = context.get_input(
            "max_variants"
        )

        if max_variants is None:
            max_variants = pangenome_cfg.get(
                "max_variants",
                0,
            )

        max_variants = int(
            max_variants
        )

        if max_variants < 0:
            raise ValueError(
                "max_variants must be >= 0."
            )

        out_matrix = (
            out_dir
            / "variant_pav_matrix.csv"
        )

        out_annotation = (
            out_dir
            / "variant_pav_annotation.tsv"
        )

        encoding = str(
            context.get_input("variant_encoding")
            or pangenome_cfg.get("variant_encoding", "allele")
        ).strip().lower()

        sv_min_length = int(
            context.get_input("sv_min_length")
            or pangenome_cfg.get("sv_min_length", 50)
        )

        builder = VariantPAVBuilder(
            vcf_path=str(vcf_path),
            max_variants=max_variants,
            encoding=encoding,
            sv_min_length=sv_min_length,
            min_dp=pangenome_cfg.get("variant_min_dp", DEFAULT_MIN_DP),
            min_gq=pangenome_cfg.get("variant_min_gq", DEFAULT_MIN_GQ),
        )

        df, annotation = builder.build()
        # genotypes failing DP/GQ that were treated as missing (provenance)
        self.add_output("variant_pav_masked_genotypes", int(builder.masked_genotypes_))

        df = _validate_pav_dataframe(
            df,
            source="variant",
            allow_dosage=(encoding == "dosage"),
        )

        annotation.to_csv(out_annotation, sep="\t", index=False)
        self.add_output("variant_pav_annotation", str(out_annotation))
        self.add_output("variant_pav_origin", vcf_source)
        self.add_output("variant_encoding", encoding)

        df.to_csv(
            out_matrix,
            index=True,
        )

        _ensure_existing_file(
            out_matrix,
            "generated variant PAV matrix",
        )

        self.add_output(
            "pangenome_dir",
            str(out_dir),
        )

        self.add_output(
            "variant_pav_matrix",
            str(out_matrix),
        )

        classes = annotation["variant_class"].value_counts().to_dict() if len(annotation) else {}
        self.result.message = (
            f"Variant matrix ({encoding} encoding) generated from {vcf_source} "
            "multi-sample VCF input: "
            + ", ".join(f"{k}={v}" for k, v in sorted(classes.items()))
        )


# ======================================================================
# PanGWAS
# ======================================================================

class PanGWASStep(PipelineStep):
    """
    Run PanGWAS on one explicitly selected marker source.

    Supported sources
    -----------------
    gene
        Gene PAV matrix (orthogroups or GFF/GTF gene IDs).

    variant
        Allele-level variant matrix from a multi-sample VCF. The source VCF
        may originate from conventional (linear-reference) or graph-based
        genotyping; the origin is recorded in the provenance file. With
        ``site_tests`` (default on for ols/emmax) all alleles of each
        multi-allelic site are also tested jointly.

    joint
        SNP, indel and SV alleles from the variant matrix plus gene PAV, in
        one model with SNP-based kinship (``pangwas_joint``).
    """

    step_id = "pangwas"
    name = "Pan-GWAS Analysis"
    description = (
        "Run pan-genome-wide association analysis using one explicitly "
        "selected PAV matrix."
    )

    def _resolve_pav_source(
        self,
        context: PipelineContext,
        pangenome_cfg: Dict[str, Any],
    ) -> Tuple[str, Path]:
        explicit_source = (
            context.get_input(
                "pav_source"
            )
            or pangenome_cfg.get(
                "pav_source"
            )
        )

        source = _normalise_pav_source(
            explicit_source
        )

        gene_input = context.get_input(
            "gene_pav_matrix"
        )

        variant_input = context.get_input(
            "variant_pav_matrix"
        )

        legacy_input = context.get_input(
            "pav_matrix"
        )

        if source is None:
            available_sources = []

            if gene_input:
                available_sources.append(
                    "gene"
                )

            if variant_input:
                available_sources.append(
                    "variant"
                )

            if len(
                available_sources
            ) == 1:
                source = available_sources[
                    0
                ]

            elif len(
                available_sources
            ) > 1:
                raise PangenomePipelineError(
                    "Both gene_pav_matrix and variant_pav_matrix are "
                    "available. Set pangenome.pav_source explicitly to "
                    "'gene' or 'variant'."
                )

            elif legacy_input:
                raise PangenomePipelineError(
                    "A legacy pav_matrix input was provided without "
                    "pav_source. Set pangenome.pav_source explicitly to "
                    "'gene' or 'variant' so matrix provenance is known."
                )

            else:
                raise PangenomePipelineError(
                    "No PanGWAS PAV source was selected. Set "
                    "pangenome.pav_source to 'gene' or 'variant', or "
                    "provide exactly one of gene_pav_matrix or "
                    "variant_pav_matrix."
                )

        out_dir = _output_directory(
            context
        )

        if source == "gene":
            matrix = gene_input

            if not matrix and legacy_input:
                matrix = legacy_input

            if not matrix:
                expected = (
                    out_dir
                    / "gene_pav_matrix.csv"
                )

                if expected.exists():
                    matrix = expected

            if not matrix:
                raise PangenomePipelineError(
                    "pav_source='gene' was selected, but no "
                    "gene_pav_matrix is available."
                )

        elif source == "variant":
            matrix = variant_input

            if not matrix and legacy_input:
                matrix = legacy_input

            if not matrix:
                expected = (
                    out_dir
                    / "variant_pav_matrix.csv"
                )

                if expected.exists():
                    matrix = expected

            if not matrix:
                raise PangenomePipelineError(
                    "pav_source='variant' was selected, but no "
                    "variant_pav_matrix is available."
                )

        else:
            raise PangenomePipelineError(
                f"Unsupported PAV source: {source}"
            )

        matrix_path = _ensure_existing_file(
            matrix,
            f"{source} PAV matrix",
        )

        return source, matrix_path

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        pangenome_cfg = _get_pangenome_config(
            context
        )

        requested = _normalise_pav_source(
            context.get_input("pav_source")
            or pangenome_cfg.get("pav_source")
        )

        if requested == "joint":
            self._execute_joint(context, pangenome_cfg)
            return

        source, pav_path = self._resolve_pav_source(
            context,
            pangenome_cfg,
        )

        phenotype = (
            context.get_input(
                "phenotype_file"
            )
            or context.get_input(
                "phenotype"
            )
        )

        phenotype_path = _ensure_existing_file(
            phenotype,
            "phenotype_file",
        )

        out_dir = _output_directory(
            context
        )

        trait = (
            context.get_input(
                "trait"
            )
            or pangenome_cfg.get(
                "trait"
            )
            or context.config.get(
                "gwas",
                {},
            ).get(
                "trait_column"
            )
        )

        if not trait:
            raise ValueError(
                "Missing PanGWAS trait. Set pangenome.trait "
                "or gwas.trait_column."
            )

        category = (
            context.get_input(
                "category"
            )
            or pangenome_cfg.get(
                "category",
                "baseline",
            )
        )

        method = (
            context.get_input(
                "method"
            )
            or pangenome_cfg.get(
                "method",
                "ttest",
            )
        )

        covariates_file = (
            context.get_input(
                "covariates_file"
            )
            or pangenome_cfg.get(
                "covariates_file"
            )
        )

        kinship_file = (
            context.get_input(
                "kinship_file"
            )
            or pangenome_cfg.get(
                "kinship_file"
            )
        )

        if covariates_file:
            covariates_path = _ensure_existing_file(
                covariates_file,
                "covariates_file",
            )
        else:
            covariates_path = None

        if kinship_file:
            kinship_path = _ensure_existing_file(
                kinship_file,
                "kinship_file",
            )
        else:
            kinship_path = None

        pav = _load_pav_matrix(
            pav_path,
            source=source,
            allow_dosage=(source == "variant"),
        )

        y = load_phenotype(
            str(phenotype_path),
            trait=str(trait),
        )

        covariates = None

        if covariates_path is not None:
            covariates = load_covariates(
                str(covariates_path)
            )

        extra = _pangwas_extra_config(
            context=context,
            pangenome_cfg=pangenome_cfg,
        )

        annotation_path = self._variant_annotation_path(context, out_dir)
        site_tests = _as_bool(
            context.get_input("site_tests")
            if context.get_input("site_tests") is not None
            else pangenome_cfg.get("site_tests", True),
            "site_tests",
        )

        if (
            source == "variant"
            and site_tests
            and str(method).lower() in ("ols", "emmax")
        ):
            site_map = _load_site_mapping(annotation_path)
            if site_map:
                extra["sites"] = site_map

        results = _call_run_pangwas(
            pav=pav,
            y=y,
            category=str(category),
            method=str(method),
            covariates=covariates,
            extra=extra,
            kinship_file=(
                str(
                    kinship_path
                )
                if kinship_path
                else None
            ),
        )

        if not isinstance(
            results,
            pd.DataFrame,
        ):
            raise PangenomePipelineError(
                "run_pangwas() must return a pandas DataFrame."
            )

        if results.empty:
            raise PangenomePipelineError(
                "PanGWAS completed but returned no marker results."
            )

        out_csv = (
            out_dir
            / f"pangwas_{source}_results.csv"
        )

        results.to_csv(
            out_csv,
            index=False,
        )

        site_table = results.attrs.get("site_tests")
        if site_table is not None and not site_table.empty:
            out_sites = out_dir / f"pangwas_{source}_sites.csv"
            site_table.to_csv(out_sites, index=False)
            self.add_output("pangwas_site_results", str(out_sites))

        origin = (
            context.get_input("variant_pav_origin")
            if source == "variant"
            else context.get_input("gene_pav_origin")
        )
        provenance = _write_provenance(
            out_dir / f"pangwas_{source}_run.json",
            {
                "source": source,
                "matrix": str(pav_path),
                "origin": origin,
                "category": str(category),
                "method": str(method),
                "trait": str(trait),
                "n_samples_matrix": int(pav.shape[0]),
                "n_markers_matrix": int(pav.shape[1]),
                "n_markers_tested": int(len(results)),
                "covariates_file": str(covariates_path) if covariates_path else None,
                "kinship_file": str(kinship_path) if kinship_path else None,
                "options": {k: v for k, v in extra.items() if k != "sites"},
                "site_tests": "sites" in extra,
                "lmm_null_model": results.attrs.get("lmm_null_model"),
            },
        )

        self.add_output(
            "pangenome_dir",
            str(out_dir),
        )

        self.add_output(
            "pangwas_results",
            str(out_csv),
        )

        self.add_output(
            "pangwas_source",
            source,
        )

        self.add_output(
            "pangwas_provenance",
            str(provenance),
        )

        self.result.message = (
            f"Pan-GWAS completed using {source} markers"
            + (f" ({origin})" if origin else "")
            + f" with {category}/{method}."
        )

    @staticmethod
    def _variant_annotation_path(
        context: PipelineContext,
        out_dir: Path,
    ) -> Optional[Path]:
        given = context.get_input("variant_pav_annotation")
        if given:
            return _ensure_existing_file(given, "variant_pav_annotation")
        default = out_dir / "variant_pav_annotation.tsv"
        return default if default.exists() else None

    @staticmethod
    def _matrix_path(
        context: PipelineContext,
        out_dir: Path,
        key: str,
        default_name: str,
    ) -> Path:
        value = context.get_input(key)
        if not value and (out_dir / default_name).exists():
            value = out_dir / default_name
        if not value:
            raise PangenomePipelineError(
                f"pav_source='joint' needs {key}; run the corresponding "
                "matrix step first or supply the file."
            )
        return _ensure_existing_file(value, key)

    def _execute_joint(
        self,
        context: PipelineContext,
        pangenome_cfg: Dict[str, Any],
    ) -> None:
        out_dir = _output_directory(context)

        variant_path = self._matrix_path(
            context, out_dir, "variant_pav_matrix", "variant_pav_matrix.csv")
        annotation_path = self._variant_annotation_path(context, out_dir)
        if annotation_path is None:
            raise PangenomePipelineError(
                "pav_source='joint' needs variant_pav_annotation (written by "
                "the vcf_pav step) to separate SNPs, indels and SVs."
            )

        variant = _load_pav_matrix(variant_path, source="variant", allow_dosage=True)
        annotation = pd.read_csv(annotation_path, sep="\t", dtype={"marker": str})
        layers: Dict[str, pd.DataFrame] = dict(split_variant_layers(variant, annotation))

        include_gene = _as_bool(pangenome_cfg.get("joint_include_gene_pav", True),
                                "joint_include_gene_pav")
        gene_path = None
        if include_gene:
            gene_path = self._matrix_path(
                context, out_dir, "gene_pav_matrix", "gene_pav_matrix.csv")
            layers["PAV"] = _load_pav_matrix(gene_path, source="gene")

        phenotype = context.get_input("phenotype_file") or context.get_input("phenotype")
        phenotype_path = _ensure_existing_file(phenotype, "phenotype_file")
        trait = (context.get_input("trait") or pangenome_cfg.get("trait")
                 or context.config.get("gwas", {}).get("trait_column"))
        if not trait:
            raise ValueError("Missing PanGWAS trait. Set pangenome.trait or gwas.trait_column.")
        y = load_phenotype(str(phenotype_path), trait=str(trait))

        covariates_file = (context.get_input("covariates_file")
                           or pangenome_cfg.get("covariates_file"))
        covariates = (load_covariates(str(_ensure_existing_file(covariates_file, "covariates_file")))
                      if covariates_file else None)
        kinship_file = (context.get_input("kinship_file")
                        or pangenome_cfg.get("kinship_file"))
        kinship = (_load_external_kinship(str(_ensure_existing_file(kinship_file, "kinship_file")))
                   if kinship_file else None)

        extra = _pangwas_extra_config(context=context, pangenome_cfg=pangenome_cfg)
        method = str(context.get_input("joint_method")
                     or pangenome_cfg.get("joint_method", "lmm")).lower()
        site_tests = _as_bool(pangenome_cfg.get("site_tests", True), "site_tests")

        kwargs: Dict[str, Any] = dict(
            covariates=covariates,
            method=method,
            kinship=kinship,
            kinship_layer=pangenome_cfg.get("joint_kinship_layer"),
            loco=extra.get("loco"),
            sites=_load_site_mapping(annotation_path) if site_tests and method != "logistic" else None,
            max_missingness=float(extra.get("max_marker_missingness", 0.20)),
            min_presence_count=int(extra.get("min_presence_count", DEFAULT_MIN_COUNT)),
            min_absence_count=int(extra.get("min_absence_count", DEFAULT_MIN_COUNT)),
            alpha=float(extra.get("alpha", 0.05)),
            missing=extra.get("lmm_missing", "mean_impute"),
        )
        if method == "logistic":
            kwargs["firth"] = extra.get("logistic_firth", "fallback")
            if extra.get("case_value") is not None:
                kwargs["case_value"] = extra["case_value"]

        results = pangwas_joint(layers, y, **kwargs)
        if results.empty:
            raise PangenomePipelineError("Joint PanGWAS returned no marker results.")

        out_csv = out_dir / "pangwas_joint_results.csv"
        results.to_csv(out_csv, index=False)
        summary = results.attrs["joint_summary"]
        out_summary = out_dir / "pangwas_joint_summary.csv"
        summary.to_csv(out_summary, index=False)

        site_table = results.attrs.get("site_tests")
        if site_table is not None and not site_table.empty:
            out_sites = out_dir / "pangwas_joint_sites.csv"
            site_table.to_csv(out_sites, index=False)
            self.add_output("pangwas_site_results", str(out_sites))

        provenance = _write_provenance(
            out_dir / "pangwas_joint_run.json",
            {
                "source": "joint",
                "variant_matrix": str(variant_path),
                "variant_origin": context.get_input("variant_pav_origin"),
                "gene_matrix": str(gene_path) if gene_path else None,
                "gene_origin": context.get_input("gene_pav_origin"),
                "trait": str(trait),
                "layers": {k: int(v.shape[1]) for k, v in layers.items()},
                "covariates_file": str(covariates_file) if covariates_file else None,
                "kinship_file": str(kinship_file) if kinship_file else None,
                "joint_model": results.attrs.get("joint_model"),
                "summary": summary,
            },
        )

        self.add_output("pangenome_dir", str(out_dir))
        self.add_output("pangwas_results", str(out_csv))
        self.add_output("pangwas_joint_summary", str(out_summary))
        self.add_output("pangwas_source", "joint")
        self.add_output("pangwas_provenance", str(provenance))
        self.result.message = (
            f"Joint PanGWAS ({method}) completed on "
            + ", ".join(f"{k}={v.shape[1]}" for k, v in layers.items())
            + " markers."
        )


# ======================================================================
# PanGWAS plots
# ======================================================================

class PanGWASPlotsStep(PipelineStep):
    step_id = "pangwas_plots"
    name = "Pan-GWAS Plots"
    description = (
        "Generate Manhattan plot for PanGWAS results."
    )

    def execute(
        self,
        context: PipelineContext,
    ) -> None:
        results_csv = context.get_input(
            "pangwas_results"
        )

        source = _normalise_pav_source(
            context.get_input(
                "pangwas_source"
            )
            or context.get_input(
                "pav_source"
            )
            or _get_pangenome_config(
                context
            ).get(
                "pav_source"
            )
        )

        out_dir = _output_directory(
            context
        )

        if not results_csv:
            candidates = []

            if source:
                candidates.append(
                    out_dir
                    / f"pangwas_{source}_results.csv"
                )

            candidates.extend(
                [
                    out_dir
                    / "pangwas_gene_results.csv",
                    out_dir
                    / "pangwas_variant_results.csv",
                ]
            )

            existing = []
            seen = set()

            for candidate in candidates:
                candidate = Path(
                    candidate
                )

                if candidate in seen:
                    continue

                seen.add(
                    candidate
                )

                if candidate.exists():
                    existing.append(
                        candidate
                    )

            if len(
                existing
            ) == 1:
                results_csv = existing[
                    0
                ]

            elif len(
                existing
            ) > 1:
                raise PangenomePipelineError(
                    "Multiple PanGWAS result files are present. "
                    "Provide pangwas_results or pangwas_source explicitly."
                )

            else:
                raise FileNotFoundError(
                    "No PanGWAS result file was found."
                )

        results_path = _ensure_existing_file(
            results_csv,
            "pangwas_results",
        )

        pangenome_cfg = _get_pangenome_config(
            context
        )

        p_col = (
            context.get_input(
                "p_col"
            )
            or pangenome_cfg.get(
                "p_col",
                "p_value",
            )
        )

        marker_col = (
            context.get_input(
                "marker_col"
            )
            or pangenome_cfg.get(
                "marker_col",
                "marker",
            )
        )

        alpha_value = context.get_input(
            "alpha"
        )

        if alpha_value is None:
            alpha_value = pangenome_cfg.get(
                "alpha",
                0.05,
            )

        alpha = float(
            alpha_value
        )

        if not 0.0 < alpha < 1.0:
            raise ValueError(
                "alpha must be between 0 and 1."
            )

        if source is None:
            filename = results_path.name.lower()

            if "gene" in filename:
                source = "gene"

            elif "variant" in filename:
                source = "variant"

        if source:
            out_png = (
                out_dir
                / f"pangwas_{source}_manhattan.png"
            )
        else:
            out_png = (
                out_dir
                / "pangwas_manhattan.png"
            )

        plot_path = plot_pangwas_manhattan(
            results_csv=str(results_path),
            out_png=str(out_png),
            p_col=str(p_col),
            marker_col=str(marker_col),
            alpha=alpha,
        )

        self.add_output(
            "pangenome_dir",
            str(out_dir),
        )

        if plot_path:
            plot_path = _ensure_existing_file(
                plot_path,
                "PanGWAS Manhattan plot",
            )

            self.add_output(
                "pangwas_manhattan",
                str(plot_path),
            )

        self.result.message = (
            "Pan-GWAS plot generated successfully"
            + (
                f" for the {source} PAV analysis."
                if source
                else "."
            )
        )


# ======================================================================
# Factory functions
# ======================================================================

def create_pangenome_graph_step() -> PangenomeGraphStep:
    """Factory for pangenome graph construction."""
    return PangenomeGraphStep()


def create_graph_genotyping_step() -> GraphGenotypingStep:
    """Factory for graph-based sample genotyping."""
    return GraphGenotypingStep()


def create_pav_matrix_step() -> PAVMatrixStep:
    """Backward-compatible factory for gene-PAV construction."""
    return PAVMatrixStep()


def create_vcf_pav_step() -> VCFPAVStep:
    """Factory for variant-PAV construction from a multi-sample VCF."""
    return VCFPAVStep()


def create_pangwas_step() -> PanGWASStep:
    """Factory for PanGWAS analysis."""
    return PanGWASStep()


def create_pangwas_plots_step() -> PanGWASPlotsStep:
    """Factory for PanGWAS plotting."""
    return PanGWASPlotsStep()


__all__ = [
    "PangenomePipelineError",
    "PangenomeGraphStep",
    "GraphGenotypingStep",
    "PAVMatrixStep",
    "VCFPAVStep",
    "PanGWASStep",
    "PanGWASPlotsStep",
    "create_pangenome_graph_step",
    "create_graph_genotyping_step",
    "create_pav_matrix_step",
    "create_vcf_pav_step",
    "create_pangwas_step",
    "create_pangwas_plots_step",
]