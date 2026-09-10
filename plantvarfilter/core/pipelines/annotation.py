"""
PlantOmicsGWAS Core Pipeline - Variant/GWAS Annotation

Workflow wrapper for annotating conventional GWAS results with nearby genes
from a GTF/GFF annotation file.

Optional variant mapping metadata produced by the VCF-to-PLINK step is accepted
through either `variant_map` or the legacy alias `variant_map_path`.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

import pandas as pd

from plantvarfilter.annotation_utils import Annotator
from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep


class AnnotationPipelineError(RuntimeError):
    """Raised when GWAS annotation cannot be completed safely."""


def _require_nonempty_file(path: Any, label: str) -> Path:
    if not path:
        raise ValueError(f"Missing required input: {label}")

    result = Path(str(path)).expanduser().resolve()

    if not result.is_file():
        raise FileNotFoundError(f"{label} not found: {result}")

    if result.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {result}")

    return result


def _get_annotation_config(context: PipelineContext) -> Dict[str, Any]:
    section = context.config.get("annotation", {})

    if section is None:
        return {}

    if not isinstance(section, dict):
        raise ValueError(
            "Configuration section 'annotation' must be a mapping."
        )

    return section


def _get_annotation_file(context: PipelineContext) -> Path:
    value = (
        context.get_input("gff_file")
        or context.get_input("gtf_file")
        or context.get_input("annotation_file")
    )

    return _require_nonempty_file(
        value,
        "gff_file / gtf_file / annotation_file",
    )


def _get_gwas_file(context: PipelineContext) -> Path:
    value = (
        context.get_input("gwas_results")
        or context.get_input("gwas_file")
    )

    if not value:
        fallback = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "gwas"
            / "gwas_results.csv"
        )

        if fallback.is_file():
            value = fallback

    return _require_nonempty_file(
        value,
        "gwas_results",
    )


def _get_variant_map(context: PipelineContext) -> Optional[Path]:
    value = (
        context.get_input("variant_map")
        or context.get_input("variant_map_path")
    )

    if not value:
        return None

    return _require_nonempty_file(
        value,
        "variant_map",
    )


def _get_setting(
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


class AnnotationStep(PipelineStep):
    step_id = "annotation"
    name = "Variant Annotation"
    description = (
        "Annotate GWAS results with nearest genes from GTF/GFF annotation."
    )
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        annotation_cfg = _get_annotation_config(context)

        gff_path = _get_annotation_file(context)
        gwas_path = _get_gwas_file(context)
        variant_map_path = _get_variant_map(context)

        window_kb_value = _get_setting(
            context,
            annotation_cfg,
            "window_kb",
            50,
        )

        try:
            window_kb = int(window_kb_value)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                "annotation.window_kb must be an integer."
            ) from exc

        if window_kb < 0:
            raise ValueError(
                "annotation.window_kb must be >= 0."
            )

        chr_col = str(
            _get_setting(
                context,
                annotation_cfg,
                "chr_col",
                "Chr",
            )
        ).strip()

        pos_col = str(
            _get_setting(
                context,
                annotation_cfg,
                "pos_col",
                "ChrPos",
            )
        ).strip()

        region = _get_setting(
            context,
            annotation_cfg,
            "region",
            None,
        )

        if not chr_col:
            raise ValueError(
                "annotation.chr_col must not be empty."
            )

        if not pos_col:
            raise ValueError(
                "annotation.pos_col must not be empty."
            )

        try:
            gwas_df = pd.read_csv(gwas_path)
        except Exception as exc:
            raise AnnotationPipelineError(
                f"Unable to read GWAS results: {gwas_path}"
            ) from exc

        if gwas_df.empty:
            raise ValueError(
                f"GWAS results file contains no rows: {gwas_path}"
            )

        missing_columns = [
            column
            for column in (chr_col, pos_col)
            if column not in gwas_df.columns
        ]

        if missing_columns:
            raise ValueError(
                "GWAS results are missing required annotation columns: "
                + ", ".join(missing_columns)
            )

        if region:
            try:
                gwas_df = Annotator.filter_region(
                    gwas_df,
                    region=str(region),
                    chr_col=chr_col,
                    pos_col=pos_col,
                )
            except Exception as exc:
                raise AnnotationPipelineError(
                    f"Failed to filter GWAS results to region: {region}"
                ) from exc

            if gwas_df.empty:
                raise AnnotationPipelineError(
                    f"No GWAS variants remain after region filtering: {region}"
                )

        annotator = Annotator()

        try:
            annotator.load_gtf_or_gff(
                str(gff_path)
            )

            annotator.build_index()

        except Exception as exc:
            raise AnnotationPipelineError(
                f"Failed to load/index annotation file: {gff_path}"
            ) from exc

        out_dir = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "annotation"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        out_csv = (
            out_dir
            / "gwas_annotated.csv"
        )

        try:
            annotated_path = annotator.annotate_and_save(
                gwas_df=gwas_df,
                out_csv=str(out_csv),
                window_kb=window_kb,
                chr_col=chr_col,
                pos_col=pos_col,
            )
        except Exception as exc:
            raise AnnotationPipelineError(
                "GWAS annotation failed."
            ) from exc

        annotated_path = _require_nonempty_file(
            annotated_path or out_csv,
            "annotated GWAS output",
        )

        self.add_output(
            "annotation_dir",
            str(out_dir),
        )

        self.add_output(
            "annotated_gwas",
            str(annotated_path),
        )

        if variant_map_path is not None:
            self.add_output(
                "variant_map",
                str(variant_map_path),
            )

        self.result.message = (
            "GWAS annotation completed successfully."
        )


def create_step() -> AnnotationStep:
    return AnnotationStep()


__all__ = [
    "AnnotationPipelineError",
    "AnnotationStep",
    "create_step",
]