"""
PlantOmicsGWAS Core Pipeline
Variant Calling and VCF Processing

Workflow wrappers for:
- conventional single-sample or multi-sample variant calling;
- bcftools-based normalization, genotype masking, filtering, compression,
  indexing, and statistics.

Scientific variant-calling and VCF-processing logic remains inside:
- plantvarfilter.variant_caller_utils.VariantCaller
- plantvarfilter.bcftools_utils.BCFtools

This module only resolves workflow inputs, validates them, calls the core
implementations, and publishes stable workflow outputs.
"""

from __future__ import annotations

import inspect
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

from plantvarfilter.bcftools_utils import BCFtools
from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.variant_caller_utils import VariantCaller


class VariantPipelineError(RuntimeError):
    """Raised when a variant workflow wrapper cannot complete safely."""


def _config_section(context: PipelineContext, name: str) -> Dict[str, Any]:
    section = context.config.get(name, {})

    if section is None:
        return {}

    if not isinstance(section, dict):
        raise ValueError(f"Configuration section '{name}' must be a mapping.")

    return section


def _get_setting(
    context: PipelineContext,
    key: str,
    *,
    section: Optional[Dict[str, Any]] = None,
    compute_key: Optional[str] = None,
    default: Any = None,
) -> Any:
    """
    Resolve a workflow setting using the standard precedence:

        explicit context input
        -> named config section
        -> legacy context.compute
        -> default
    """

    value = context.get_input(key)

    if value is not None:
        return value

    if section is not None and key in section:
        return section[key]

    legacy_key = compute_key or key

    if legacy_key in context.compute:
        return context.compute[legacy_key]

    return default


def _as_int(
    value: Any,
    label: str,
    *,
    minimum: Optional[int] = None,
    maximum: Optional[int] = None,
) -> int:
    try:
        result = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be an integer.") from exc

    if minimum is not None and result < minimum:
        raise ValueError(f"{label} must be >= {minimum}.")

    if maximum is not None and result > maximum:
        raise ValueError(f"{label} must be <= {maximum}.")

    return result


def _as_optional_int(
    value: Any,
    label: str,
    *,
    minimum: Optional[int] = None,
    maximum: Optional[int] = None,
) -> Optional[int]:
    if value is None or value == "":
        return None

    return _as_int(value, label, minimum=minimum, maximum=maximum)


def _as_bool(value: Any, label: str) -> bool:
    if isinstance(value, bool):
        return value

    if isinstance(value, int) and value in (0, 1):
        return bool(value)

    if isinstance(value, str):
        normalised = value.strip().lower()

        if normalised in {"1", "true", "yes", "y", "on"}:
            return True

        if normalised in {"0", "false", "no", "n", "off"}:
            return False

    raise ValueError(f"{label} must be boolean.")


def _as_optional_text(value: Any) -> Optional[str]:
    if value is None:
        return None

    text = str(value).strip()

    return text or None


def _require_nonempty_file(value: Any, label: str) -> Path:
    if not value:
        raise ValueError(f"Missing required input: {label}")

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {path}")

    return path


def _optional_nonempty_file(value: Any, label: str) -> Optional[str]:
    if not value:
        return None

    return str(_require_nonempty_file(value, label))


class VariantCallingStep(PipelineStep):
    step_id = "variant_calling"
    name = "Variant Calling"
    description = "Perform single-sample or multi-sample variant calling from processed BAM/CRAM files."
    version = "1.1"

    @staticmethod
    def _normalize_explicit_alignment_input(value: object) -> List[str]:
        """
        Convert an explicit workflow input into a list of BAM/CRAM paths.

        Supported forms:
        - one BAM/CRAM path;
        - list, tuple, or set of BAM/CRAM paths.
        """

        if value is None:
            return []

        if isinstance(value, str):
            value = value.strip()
            return [value] if value else []

        if isinstance(value, (list, tuple, set)):
            values: List[str] = []

            for item in value:
                if item is None:
                    continue

                path = str(item).strip()

                if path:
                    values.append(path)

            return values

        raise TypeError(
            "Alignment input must be a BAM/CRAM path or a list/tuple/set of alignment paths."
        )

    @staticmethod
    def _validate_alignment_paths(paths: Sequence[str]) -> List[str]:
        if not paths:
            raise FileNotFoundError("No BAM/CRAM files were provided.")

        validated: List[str] = []
        seen = set()

        for raw_path in paths:
            path = Path(raw_path).expanduser().resolve()

            if not path.is_file():
                raise FileNotFoundError(f"Alignment file not found: {path}")

            if path.stat().st_size <= 0:
                raise ValueError(f"Alignment file is empty: {path}")

            if path.suffix.lower() not in {".bam", ".cram"}:
                raise ValueError(
                    f"Unsupported alignment file: {path}. Expected BAM or CRAM."
                )

            canonical = str(path)

            if canonical in seen:
                raise ValueError(f"Duplicate alignment file supplied: {canonical}")

            seen.add(canonical)
            validated.append(canonical)

        return validated

    def _find_bams(self, bam_dir: Path) -> List[str]:
        """
        Conservative filesystem fallback.

        No filename-based preference such as "dedup", "sorted", or "final" is
        applied because doing so can silently remove valid samples.
        """

        if not bam_dir.exists():
            raise FileNotFoundError(f"Alignment directory not found: {bam_dir}")

        if not bam_dir.is_dir():
            raise NotADirectoryError(f"Alignment path is not a directory: {bam_dir}")

        alignment_files = sorted(
            [
                path
                for path in bam_dir.iterdir()
                if path.is_file()
                and path.suffix.lower() in {".bam", ".cram"}
                and not path.name.startswith(".")
            ],
            key=lambda path: path.name,
        )

        if not alignment_files:
            raise FileNotFoundError(f"No BAM/CRAM files found in: {bam_dir}")

        return [str(path.resolve()) for path in alignment_files]

    def _resolve_alignments(self, context: PipelineContext) -> List[str]:
        """
        Resolve final alignment inputs.

        Priority:
        1. explicit multi-sample final alignment collections;
        2. explicit single alignment;
        3. conservative filesystem fallback.
        """

        multi_sample_keys = [
            "final_bams",
            "final_crams",
            "processed_bams",
            "processed_alignments",
            "alignment_files",
            "bam_files",
        ]

        for key in multi_sample_keys:
            value = context.get_input(key)
            alignments = self._normalize_explicit_alignment_input(value)

            if alignments:
                print(f"Using explicit alignment collection from context input '{key}'.")
                return self._validate_alignment_paths(alignments)

        single_sample_keys = [
            "final_bam",
            "final_cram",
            "sorted_bam",
            "sorted_cram",
            "bam_file",
            "cram_file",
            "bam",
            "cram",
        ]

        for key in single_sample_keys:
            value = context.get_input(key)
            alignments = self._normalize_explicit_alignment_input(value)

            if alignments:
                print(f"Using explicit alignment input from context key '{key}'.")
                return self._validate_alignment_paths(alignments)

        bam_dir_value = (
            context.get_input("sorted_bam_dir")
            or context.get_input("processed_bam_dir")
            or context.get_input("bam_dir")
            or context.get_input("alignment_dir")
            or str(Path(context.output_dir) / "bam_processing")
        )

        bam_dir = Path(str(bam_dir_value)).expanduser().resolve()

        print(
            "No explicit final alignment collection was supplied; "
            f"using directory fallback: {bam_dir}"
        )

        return self._validate_alignment_paths(self._find_bams(bam_dir))

    def execute(self, context: PipelineContext) -> None:
        reference = (
            context.get_input("indexed_reference_fasta")
            or context.get_input("reference_fasta")
            or context.get_input("reference")
            or context.get_input("genome")
        )

        reference_path = _require_nonempty_file(reference, "reference_fasta")

        alignments = self._resolve_alignments(context)

        if len(alignments) == 1:
            print("VariantCallingStep mode: single-sample")
        else:
            print(f"VariantCallingStep mode: multi-sample ({len(alignments)} alignment files)")

        out_dir = Path(context.output_dir).expanduser().resolve() / "variants"
        out_dir.mkdir(parents=True, exist_ok=True)
        out_prefix = str(out_dir / "raw_variants")

        cfg = _config_section(context, "variant_calling")

        regions_bed = _optional_nonempty_file(
            context.get_input("regions_bed") or cfg.get("regions_bed"),
            "Regions BED file",
        )

        min_baseq = _as_int(
            _get_setting(context, "min_baseq", section=cfg, default=13),
            "variant_calling.min_baseq",
            minimum=0,
            maximum=60,
        )

        min_mapq = _as_int(
            _get_setting(context, "min_mapq", section=cfg, default=20),
            "variant_calling.min_mapq",
            minimum=0,
            maximum=60,
        )

        ploidy = _as_int(
            _get_setting(context, "ploidy", section=cfg, default=2),
            "variant_calling.ploidy",
            minimum=1,
        )

        threads_value = context.get_input("threads")

        if threads_value is None:
            threads_value = cfg.get("threads", getattr(context, "threads", 1))

        threads = _as_int(
            threads_value,
            "variant_calling.threads",
            minimum=1,
        )

        split_after_value = _get_setting(
            context,
            "split_after_calling",
            section=cfg,
            default=False,
        )

        split_after_calling = _as_bool(
            split_after_value,
            "variant_calling.split_after_calling",
        )

        caller = VariantCaller()

        try:
            vcf_gz, vcf_index = caller.call_bcftools(
                bams=alignments,
                ref_fasta=str(reference_path),
                out_prefix=out_prefix,
                regions_bed=regions_bed,
                threads=threads,
                min_baseq=min_baseq,
                min_mapq=min_mapq,
                ploidy=ploidy,
                log=print,
                split_after_calling=split_after_calling,
            )
        except Exception as exc:
            raise VariantPipelineError("Variant calling failed.") from exc

        vcf_path = _require_nonempty_file(vcf_gz, "Variant-calling VCF")

        if vcf_index:
            index_path = _require_nonempty_file(vcf_index, "Variant-calling VCF index")
        else:
            index_path = None

        self.add_output("variants_dir", str(out_dir))
        self.add_output("raw_vcf", str(vcf_path))

        if index_path is not None:
            self.add_output("raw_vcf_index", str(index_path))

        split_paths = caller.get_last_split()

        if split_paths:
            for key, value in split_paths.items():
                if not value:
                    continue

                split_path = _require_nonempty_file(
                    value,
                    f"Split variant output '{key}'",
                )

                self.add_output(f"{key}_vcf", str(split_path))

        self.result.message = "Variant calling completed successfully."


class BCFtoolsProcessingStep(PipelineStep):
    step_id = "bcftools_processing"
    name = "BCFtools Variant Processing"
    description = "Normalize, sort, genotype-mask, filter, compress, index, and summarize VCF files."
    version = "1.1"

    def _resolve_input_vcf(self, context: PipelineContext) -> Path:
        input_vcf = context.get_input("raw_vcf") or context.get_input("vcf")

        if not input_vcf:
            fallback = (
                Path(context.output_dir).expanduser().resolve()
                / "variants"
                / "raw_variants.vcf.gz"
            )

            if fallback.is_file():
                input_vcf = fallback

        return _require_nonempty_file(input_vcf, "raw_vcf")

    @staticmethod
    def _supported_preprocess_parameters(bcftools: BCFtools) -> set[str]:
        try:
            return set(inspect.signature(bcftools.preprocess).parameters)
        except (TypeError, ValueError) as exc:
            raise VariantPipelineError(
                "Unable to inspect BCFtools.preprocess() signature."
            ) from exc

    @staticmethod
    def _add_optional_core_argument(
        kwargs: Dict[str, Any],
        supported_parameters: set[str],
        name: str,
        value: Any,
    ) -> None:
        if value is None:
            return

        if name not in supported_parameters:
            raise VariantPipelineError(
                f"Workflow option '{name}' was configured, but the installed "
                "BCFtools.preprocess() implementation does not support that parameter."
            )

        kwargs[name] = value

    def execute(self, context: PipelineContext) -> None:
        input_vcf_path = self._resolve_input_vcf(context)

        out_dir = Path(context.output_dir).expanduser().resolve() / "variants"
        out_dir.mkdir(parents=True, exist_ok=True)
        out_prefix = str(out_dir / "filtered_variants")

        cfg = _config_section(context, "bcftools_processing")
        legacy_vcf_cfg = _config_section(context, "vcf")

        ref_fasta = (
            context.get_input("indexed_reference_fasta")
            or context.get_input("reference_fasta")
            or context.get_input("reference")
            or context.get_input("genome")
            or cfg.get("reference_fasta")
        )

        if ref_fasta:
            ref_fasta = str(_require_nonempty_file(ref_fasta, "Reference FASTA"))

        regions_bed = (
            context.get_input("regions_bed")
            or cfg.get("regions_bed")
        )

        if regions_bed:
            regions_bed = str(_require_nonempty_file(regions_bed, "Regions BED file"))

        filter_expr = context.get_input("filter_expr")

        if filter_expr is None:
            filter_expr = cfg.get("filter_expr")

        if filter_expr is None:
            filter_expr = context.compute.get("filter_expr")

        if filter_expr is None:
            filter_expr = legacy_vcf_cfg.get("filter_expr")

        filter_expr = _as_optional_text(filter_expr)

        split_multiallelic = _as_bool(
            _get_setting(
                context,
                "split_multiallelic",
                section=cfg,
                # GWAS, prediction and PLINK conversion need biallelic records;
                # each ALT allele of a multiallelic site becomes its own record.
                default=True,
            ),
            "bcftools_processing.split_multiallelic",
        )

        left_align = _as_bool(
            _get_setting(
                context,
                "left_align",
                section=cfg,
                default=True,
            ),
            "bcftools_processing.left_align",
        )

        do_sort = _as_bool(
            _get_setting(
                context,
                "sort_vcf",
                section=cfg,
                default=True,
            ),
            "bcftools_processing.sort_vcf",
        )

        set_id_from_fields = _as_bool(
            _get_setting(
                context,
                "set_id_from_fields",
                section=cfg,
                default=True,
            ),
            "bcftools_processing.set_id_from_fields",
        )

        remove_filtered = _as_bool(
            _get_setting(
                context,
                "remove_filtered",
                section=cfg,
                default=False,
            ),
            "bcftools_processing.remove_filtered",
        )

        compress_output = _as_bool(
            _get_setting(
                context,
                "compress_output",
                section=cfg,
                default=True,
            ),
            "bcftools_processing.compress_output",
        )

        index_output = _as_bool(
            _get_setting(
                context,
                "index_output",
                section=cfg,
                default=True,
            ),
            "bcftools_processing.index_output",
        )

        keep_temps = _as_bool(
            _get_setting(
                context,
                "keep_temps",
                section=cfg,
                default=False,
            ),
            "bcftools_processing.keep_temps",
        )

        fill_tags = _as_bool(
            _get_setting(
                context,
                "fill_tags",
                section=cfg,
                default=False,
            ),
            "bcftools_processing.fill_tags",
        )

        site_include_expr = _as_optional_text(
            _get_setting(
                context,
                "site_include_expr",
                section=cfg,
                default=None,
            )
        )

        soft_filter_expr = _as_optional_text(
            _get_setting(
                context,
                "soft_filter_expr",
                section=cfg,
                default=None,
            )
        )

        min_genotype_dp = _as_optional_int(
            _get_setting(
                context,
                "min_genotype_dp",
                section=cfg,
                default=None,
            ),
            "bcftools_processing.min_genotype_dp",
            minimum=0,
        )

        min_genotype_gq = _as_optional_int(
            _get_setting(
                context,
                "min_genotype_gq",
                section=cfg,
                default=None,
            ),
            "bcftools_processing.min_genotype_gq",
            minimum=0,
        )

        print("BCFtools processing configuration:")
        print(f"  split_multiallelic = {split_multiallelic}")
        print(f"  left_align = {left_align}")
        print(f"  sort_vcf = {do_sort}")
        print(f"  set_id_from_fields = {set_id_from_fields}")
        print(f"  remove_filtered = {remove_filtered}")
        print(f"  compress_output = {compress_output}")
        print(f"  index_output = {index_output}")
        print(f"  keep_temps = {keep_temps}")
        print(f"  fill_tags = {fill_tags}")
        print(f"  filter_expr = {filter_expr}")
        print(f"  site_include_expr = {site_include_expr}")
        print(f"  soft_filter_expr = {soft_filter_expr}")
        print(f"  min_genotype_dp = {min_genotype_dp}")
        print(f"  min_genotype_gq = {min_genotype_gq}")

        bcftools = BCFtools()
        supported = self._supported_preprocess_parameters(bcftools)

        preprocess_kwargs: Dict[str, Any] = {
            "input_vcf": str(input_vcf_path),
            "out_prefix": out_prefix,
            "log": print,
            "ref_fasta": ref_fasta,
            "regions_bed": regions_bed,
            "split_multiallelic": split_multiallelic,
            "left_align": left_align,
            "do_sort": do_sort,
            "set_id_from_fields": set_id_from_fields,
            "filter_expr": filter_expr,
            "remove_filtered": remove_filtered,
            "compress_output": compress_output,
            "index_output": index_output,
            "keep_temps": keep_temps,
            "fill_tags": fill_tags,
        }

        mandatory_wrapper_parameters = set(preprocess_kwargs) - {
            "input_vcf",
            "out_prefix",
        }

        for parameter in mandatory_wrapper_parameters:
            if parameter not in supported:
                raise VariantPipelineError(
                    f"BCFtools wrapper/core API mismatch: preprocess() does not "
                    f"support expected parameter '{parameter}'."
                )

        self._add_optional_core_argument(
            preprocess_kwargs,
            supported,
            "site_include_expr",
            site_include_expr,
        )

        self._add_optional_core_argument(
            preprocess_kwargs,
            supported,
            "soft_filter_expr",
            soft_filter_expr,
        )

        self._add_optional_core_argument(
            preprocess_kwargs,
            supported,
            "min_genotype_dp",
            min_genotype_dp,
        )

        self._add_optional_core_argument(
            preprocess_kwargs,
            supported,
            "min_genotype_gq",
            min_genotype_gq,
        )

        try:
            final_vcf, stats_path = bcftools.preprocess(**preprocess_kwargs)
        except Exception as exc:
            raise VariantPipelineError("BCFtools VCF processing failed.") from exc

        final_vcf_path = _require_nonempty_file(
            final_vcf,
            "Processed VCF",
        )

        self.add_output("variants_dir", str(out_dir))
        self.add_output("filtered_vcf", str(final_vcf_path))

        if stats_path:
            stats_file = _require_nonempty_file(
                stats_path,
                "BCFtools statistics output",
            )

            self.add_output("bcftools_stats", str(stats_file))

        self.result.message = "BCFtools VCF processing completed successfully."


def create_variant_calling_step() -> VariantCallingStep:
    return VariantCallingStep()


def create_bcftools_processing_step() -> BCFtoolsProcessingStep:
    return BCFtoolsProcessingStep()


__all__ = [
    "VariantPipelineError",
    "VariantCallingStep",
    "BCFtoolsProcessingStep",
    "create_variant_calling_step",
    "create_bcftools_processing_step",
]