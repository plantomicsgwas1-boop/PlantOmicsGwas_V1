"""
PlantOmicsGWAS Core Pipeline - Linkage Disequilibrium

Workflow wrapper for linkage disequilibrium analyses implemented by
plantvarfilter.ld_utils.LDAnalyzer.

Supported genotype inputs:
- PLINK BED/BIM/FAM prefix
- VCF / VCF.GZ

When both are available, PLINK is used explicitly because LDAnalyzer itself
uses bfile_prefix before vcf_path.

Workflow outputs:
- ld_dir
- ld_results
- individual LD/diversity artifact outputs returned by LDAnalyzer
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.ld_utils import LDAnalyzer


class LDWrapperError(RuntimeError):
    """Raised when the LD workflow wrapper cannot complete safely."""


def _get_config(context: PipelineContext) -> Dict[str, Any]:
    cfg = context.config.get("ld", {})

    if cfg is None:
        return {}

    if not isinstance(cfg, dict):
        raise ValueError("Configuration section 'ld' must be a mapping.")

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


def _parse_int(
    value: Any,
    label: str,
    *,
    minimum: Optional[int] = None,
) -> int:
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be an integer.") from exc

    if minimum is not None and parsed < minimum:
        raise ValueError(f"{label} must be >= {minimum}.")

    return parsed


def _parse_float(
    value: Any,
    label: str,
    *,
    minimum: Optional[float] = None,
    maximum: Optional[float] = None,
) -> float:
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be numeric.") from exc

    if minimum is not None and parsed < minimum:
        raise ValueError(f"{label} must be >= {minimum}.")

    if maximum is not None and parsed > maximum:
        raise ValueError(f"{label} must be <= {maximum}.")

    return parsed


def _parse_bool(value: Any, label: str) -> bool:
    if isinstance(value, bool):
        return value

    if isinstance(value, int) and value in (0, 1):
        return bool(value)

    if isinstance(value, str):
        normalized = value.strip().lower()

        if normalized in {"1", "true", "yes", "y", "on"}:
            return True

        if normalized in {"0", "false", "no", "n", "off"}:
            return False

    raise ValueError(f"{label} must be boolean.")


def _normalize_plink_prefix(value: Any) -> Optional[str]:
    if not value:
        return None

    prefix = str(Path(str(value)).expanduser())

    lower = prefix.lower()

    if lower.endswith(".bed") or lower.endswith(".bim") or lower.endswith(".fam"):
        prefix = prefix[:-4]

    prefix_path = Path(prefix).expanduser().resolve()

    bed = Path(f"{prefix_path}.bed")
    bim = Path(f"{prefix_path}.bim")
    fam = Path(f"{prefix_path}.fam")

    invalid = []

    for path in (bed, bim, fam):
        if not path.is_file():
            invalid.append(f"missing: {path}")
        elif path.stat().st_size <= 0:
            invalid.append(f"empty: {path}")

    if invalid:
        raise FileNotFoundError(
            "Invalid PLINK binary dataset: " + "; ".join(invalid)
        )

    return str(prefix_path)


def _normalize_vcf(value: Any) -> Optional[str]:
    if not value:
        return None

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"VCF not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"VCF is empty: {path}")

    return str(path)


def _normalize_keep_file(value: Any) -> Optional[str]:
    if not value:
        return None

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"PLINK keep file not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"PLINK keep file is empty: {path}")

    return str(path)


def _resolve_genotype_source(
    context: PipelineContext,
) -> Tuple[Optional[str], Optional[str], str]:
    plink_prefix = _normalize_plink_prefix(
        context.get_input("plink_prefix")
        or context.get_input("bed_prefix")
    )

    vcf = _normalize_vcf(
        context.get_input("filtered_vcf")
        or context.get_input("vcf")
    )

    if plink_prefix:
        if vcf:
            print(
                "Both PLINK and VCF inputs were supplied for LD analysis; "
                "using PLINK explicitly."
            )

        return plink_prefix, None, "PLINK"

    if vcf:
        return None, vcf, "VCF"

    raise ValueError(
        "LD analysis requires either plink_prefix/bed_prefix "
        "or filtered_vcf/vcf."
    )


def _validate_result_mapping(
    result: Any,
    label: str,
) -> Dict[str, Any]:
    if result is None:
        raise LDWrapperError(f"{label} returned no result.")

    if not isinstance(result, dict):
        raise LDWrapperError(
            f"{label} must return a dictionary of output artifacts."
        )

    if not result:
        raise LDWrapperError(
            f"{label} completed without reporting output artifacts."
        )

    return result


class LDAnalysisStep(PipelineStep):
    step_id = "ld_analysis"
    name = "Linkage Disequilibrium Analysis"
    description = "Run LD decay, LD heatmap, and diversity analysis."
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_config(context)

        plink_prefix, vcf, source_type = _resolve_genotype_source(context)

        region = _get_setting(context, cfg, "region", None)

        if region is not None:
            region = str(region).strip() or None

        keep_samples = _normalize_keep_file(
            _get_setting(context, cfg, "keep_samples", None)
        )

        window_kb = _parse_int(
            _get_setting(context, cfg, "window_kb", 500),
            "ld.window_kb",
            minimum=1,
        )

        window_snps = _parse_int(
            _get_setting(context, cfg, "window_snps", 5000),
            "ld.window_snps",
            minimum=1,
        )

        max_dist_kb = _parse_int(
            _get_setting(context, cfg, "max_dist_kb", 1000),
            "ld.max_dist_kb",
            minimum=1,
        )

        min_r2 = _parse_float(
            _get_setting(context, cfg, "min_r2", 0.1),
            "ld.min_r2",
            minimum=0.0,
            maximum=1.0,
        )

        max_snps_for_plot = _parse_int(
            _get_setting(context, cfg, "max_snps_for_plot", 500),
            "ld.max_snps_for_plot",
            minimum=1,
        )

        do_decay = _parse_bool(
            _get_setting(context, cfg, "do_decay", True),
            "ld.do_decay",
        )

        do_heatmap = _parse_bool(
            _get_setting(context, cfg, "do_heatmap", True),
            "ld.do_heatmap",
        )

        do_diversity = _parse_bool(
            _get_setting(context, cfg, "do_diversity", True),
            "ld.do_diversity",
        )

        if not any((do_decay, do_heatmap, do_diversity)):
            raise ValueError(
                "LD analysis has no enabled analysis component. "
                "At least one of do_decay, do_heatmap, or do_diversity must be true."
            )

        out_dir = Path(context.output_dir).expanduser().resolve() / "ld"
        out_dir.mkdir(parents=True, exist_ok=True)

        analyzer = LDAnalyzer()

        all_outputs: Dict[str, Any] = {}

        try:
            if do_decay:
                decay = analyzer.ld_decay(
                    out_prefix=str(out_dir / "ld_decay"),
                    bfile_prefix=plink_prefix,
                    vcf_path=vcf,
                    window_kb=window_kb,
                    window_snps=window_snps,
                    max_dist_kb=max_dist_kb,
                    min_r2=min_r2,
                    region=region,
                    keep_samples=keep_samples,
                )

                decay = _validate_result_mapping(
                    decay,
                    "LD decay analysis",
                )

                all_outputs.update(
                    {
                        f"decay_{key}": value
                        for key, value in decay.items()
                    }
                )

            if do_heatmap:
                heatmap = analyzer.ld_heatmap(
                    out_prefix=str(out_dir / "ld_heatmap"),
                    bfile_prefix=plink_prefix,
                    vcf_path=vcf,
                    region=region,
                    window_snps=window_snps,
                    min_r2=min_r2,
                    keep_samples=keep_samples,
                    max_snps_for_plot=max_snps_for_plot,
                )

                heatmap = _validate_result_mapping(
                    heatmap,
                    "LD heatmap analysis",
                )

                all_outputs.update(
                    {
                        f"heatmap_{key}": value
                        for key, value in heatmap.items()
                    }
                )

            if do_diversity:
                diversity = analyzer.diversity(
                    out_prefix=str(out_dir / "diversity"),
                    bfile_prefix=plink_prefix,
                    vcf_path=vcf,
                    keep_samples=keep_samples,
                    region=region,
                )

                diversity = _validate_result_mapping(
                    diversity,
                    "Diversity analysis",
                )

                all_outputs.update(
                    {
                        f"diversity_{key}": value
                        for key, value in diversity.items()
                    }
                )

        except Exception as exc:
            if isinstance(exc, LDWrapperError):
                raise

            raise LDWrapperError(
                f"LD analysis failed using {source_type} input."
            ) from exc

        if not all_outputs:
            raise LDWrapperError(
                "LD analysis completed without producing any output artifacts."
            )

        self.add_output("ld_dir", str(out_dir))

        self.add_output(
            "ld_results",
            all_outputs.copy(),
        )

        for key, value in all_outputs.items():
            self.add_output(key, value)

        self.result.message = (
            f"LD analysis completed successfully using {source_type} input."
        )


def create_step() -> LDAnalysisStep:
    return LDAnalysisStep()


__all__ = [
    "LDWrapperError",
    "LDAnalysisStep",
    "create_step",
]