"""
PlantOmicsGWAS Core Pipeline - BAM Processing

Workflow wrapper for:
    plantvarfilter.samtools_utils.Samtools

The BAM-processing implementation remains inside Samtools.preprocess().
This wrapper only resolves workflow inputs, validates them, invokes the
core implementation, validates the generated artifacts, and publishes
stable workflow outputs.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.core.samples import run_per_sample
from plantvarfilter.samtools_utils import Samtools


class BamProcessingWrapperError(RuntimeError):
    """Raised when the BAM-processing workflow wrapper cannot complete safely."""


def _get_config(context: PipelineContext) -> Dict[str, Any]:
    cfg = context.config.get("bam_processing", {})

    if cfg is None:
        return {}

    if not isinstance(cfg, dict):
        raise ValueError("Configuration section 'bam_processing' must be a mapping.")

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


def _parse_int(value: Any, label: str, minimum: Optional[int] = None) -> int:
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{label} must be an integer.") from exc

    if minimum is not None and parsed < minimum:
        raise ValueError(f"{label} must be >= {minimum}.")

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


def _require_nonempty_file(value: Any, label: str) -> Path:
    if not value:
        raise ValueError(f"Missing required input: {label}")

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {path}")

    return path


class BamProcessingStep(PipelineStep):
    step_id = "bam_processing"
    name = "BAM Processing"
    description = "Sort, fixmate, mark duplicates, index, and generate BAM QC statistics."
    version = "1.1"

    @staticmethod
    def _find_single_alignment_file(bam_dir: Path) -> str:
        if not bam_dir.exists():
            raise FileNotFoundError(f"BAM directory not found: {bam_dir}")

        if not bam_dir.is_dir():
            raise NotADirectoryError(f"BAM path is not a directory: {bam_dir}")

        candidates = sorted(
            [
                path.resolve()
                for path in bam_dir.iterdir()
                if path.is_file() and path.suffix.lower() in {".bam", ".sam", ".cram"}
            ],
            key=lambda path: path.name,
        )

        if not candidates:
            raise FileNotFoundError(
                f"No BAM/SAM/CRAM files found in: {bam_dir}"
            )

        if len(candidates) > 1:
            raise ValueError(
                "Automatic BAM-processing input discovery is ambiguous. "
                f"Found {len(candidates)} alignment files in {bam_dir}. "
                "Provide bam_file explicitly."
            )

        return str(candidates[0])

    def _resolve_input_alignment(self, context: PipelineContext) -> Path:
        value = (
            context.get_input("bam_file")
            or context.get_input("alignment_bam")
            or context.get_input("bam")
            or context.get_input("final_bam")
        )

        if value:
            path = _require_nonempty_file(value, "bam_file")

            if path.suffix.lower() not in {".bam", ".sam", ".cram"}:
                raise ValueError(
                    f"Unsupported BAM-processing input: {path}. "
                    "Expected BAM, SAM, or CRAM."
                )

            return path

        bam_dir_value = (
            context.get_input("bam_dir")
            or str(Path(context.output_dir) / "alignment")
        )

        bam_dir = Path(str(bam_dir_value)).expanduser().resolve()

        discovered = self._find_single_alignment_file(bam_dir)

        return _require_nonempty_file(discovered, "bam_file")

    @staticmethod
    def _validate_output_file(
        value: Any,
        label: str,
        required: bool = True,
    ) -> Optional[str]:
        if not value:
            if required:
                raise BamProcessingWrapperError(
                    f"BAM processing completed without reporting {label}."
                )

            return None

        path = Path(str(value)).expanduser().resolve()

        if not path.is_file():
            raise BamProcessingWrapperError(
                f"BAM processing completed but {label} was not created: {path}"
            )

        if path.stat().st_size <= 0:
            raise BamProcessingWrapperError(
                f"BAM processing completed but {label} is empty: {path}"
            )

        return str(path)

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_config(context)

        alignments = context.get_input("alignment_bams")

        if isinstance(alignments, (list, tuple)) and len(alignments) > 1:
            self._execute_samples(context, [str(path) for path in alignments])
            return

        input_path = self._resolve_input_alignment(context)

        threads_value = context.get_input("threads")

        if threads_value is None:
            threads_value = cfg.get(
                "threads",
                getattr(context, "threads", 1),
            )

        threads = _parse_int(
            threads_value,
            "bam_processing.threads",
            minimum=1,
        )

        remove_duplicates_value = context.get_input("remove_duplicates")

        if remove_duplicates_value is None:
            remove_duplicates_value = cfg.get(
                "remove_duplicates",
                context.compute.get("remove_duplicates", False),
            )

        remove_duplicates = _parse_bool(
            remove_duplicates_value,
            "bam_processing.remove_duplicates",
        )

        compute_stats_value = context.get_input("compute_bam_stats")

        if compute_stats_value is None:
            compute_stats_value = cfg.get(
                "compute_bam_stats",
                context.compute.get("compute_bam_stats", True),
            )

        compute_stats = _parse_bool(
            compute_stats_value,
            "bam_processing.compute_bam_stats",
        )

        keep_temps_value = context.get_input("keep_temps")

        if keep_temps_value is None:
            keep_temps_value = cfg.get(
                "keep_temps",
                context.compute.get("keep_temps", False),
            )

        keep_temps = _parse_bool(
            keep_temps_value,
            "bam_processing.keep_temps",
        )

        out_dir = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "bam_processing"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        out_prefix_value = context.get_input("out_prefix")

        if out_prefix_value is None:
            out_prefix_value = cfg.get(
                "out_prefix",
                input_path.stem,
            )

        out_prefix_name = str(out_prefix_value).strip()

        if not out_prefix_name:
            raise ValueError(
                "bam_processing.out_prefix must not be empty."
            )

        if Path(out_prefix_name).name != out_prefix_name:
            raise ValueError(
                "bam_processing.out_prefix must be a filename prefix, not a path."
            )

        out_prefix = str(
            out_dir / out_prefix_name
        )

        samtools = Samtools()

        try:
            result = samtools.preprocess(
                input_path=str(input_path),
                out_prefix=out_prefix,
                threads=threads,
                remove_dups=remove_duplicates,
                compute_stats=compute_stats,
                log=print,
                keep_temps=keep_temps,
            )

        except Exception as exc:
            raise BamProcessingWrapperError(
                f"BAM processing failed for: {input_path}"
            ) from exc

        final_bam = self._validate_output_file(
            result.final_bam,
            "final BAM",
        )

        bai = self._validate_output_file(
            result.bai,
            "BAM index",
            required=False,
        )

        if bai is None:
            raise BamProcessingWrapperError(
                "BAM processing completed without producing a BAM index."
            )

        stats_files: Dict[str, str] = {}

        raw_stats_files = getattr(
            result,
            "stats_files",
            {},
        )

        if raw_stats_files is None:
            raw_stats_files = {}

        if not isinstance(raw_stats_files, dict):
            raise BamProcessingWrapperError(
                "Samtools.preprocess() returned an invalid stats_files object."
            )

        for key, value in raw_stats_files.items():
            validated = self._validate_output_file(
                value,
                f"BAM statistics artifact '{key}'",
                required=False,
            )

            if validated is not None:
                stats_files[str(key)] = validated

        if compute_stats and not stats_files:
            raise BamProcessingWrapperError(
                "compute_bam_stats=True was requested but no BAM statistics "
                "artifacts were produced."
            )

        self.add_output(
            "bam_processing_dir",
            str(out_dir),
        )

        self.add_output(
            "final_bam",
            final_bam,
        )

        self.add_output(
            "final_bams",
            [final_bam],
        )

        self.add_output(
            "sorted_bam",
            final_bam,
        )

        self.add_output(
            "bam_file",
            final_bam,
        )

        self.add_output(
            "bai",
            bai,
        )

        self.add_output(
            "bam_index",
            bai,
        )

        self.add_output(
            "bam_indexes",
            [bai],
        )

        for key, value in stats_files.items():
            self.add_output(
                key,
                value,
            )

        self.result.message = (
            "BAM processing completed successfully."
        )


    def _execute_samples(self, context: PipelineContext, alignments) -> None:
        """Process the BAM of every sample of a multi-sample run."""
        runs = run_per_sample(
            self,
            context,
            alignments,
            overrides=lambda bam: {
                "bam_file": bam,
                "alignment_bams": None,
                "alignment_bam": None,
                "bam": None,
                "final_bam": None,
                "out_prefix": Path(bam).stem,
            },
            label=lambda bam: Path(bam).stem,
        )

        final_bams = [outputs["final_bam"] for outputs in runs]
        indexes = [outputs["bam_index"] for outputs in runs]
        self.add_output("bam_processing_dir", str(runs[0]["bam_processing_dir"]))
        self.add_output("final_bams", final_bams)
        self.add_output("bam_indexes", indexes)
        self.result.message = (
            f"BAM processing completed for {len(final_bams)} samples."
        )


def create_step() -> BamProcessingStep:
    return BamProcessingStep()


__all__ = [
    "BamProcessingWrapperError",
    "BamProcessingStep",
    "create_step",
]