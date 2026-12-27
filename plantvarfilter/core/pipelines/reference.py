"""
PlantOmicsGWAS Core Pipeline - Reference Indexing

Workflow wrapper for:
    plantvarfilter.preanalysis.reference_manager.ReferenceManager

The actual reference-index construction remains inside ReferenceManager.
This wrapper resolves workflow inputs, validates the reference FASTA,
configures the requested index set, validates generated artifacts, and
publishes stable workflow outputs.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.preanalysis.reference_manager import ReferenceManager


class ReferenceIndexingWrapperError(RuntimeError):
    """Raised when reference indexing cannot complete safely."""


def _get_config(context: PipelineContext) -> Dict[str, Any]:
    cfg = context.config.get("reference", {})

    if cfg is None:
        return {}

    if not isinstance(cfg, dict):
        raise ValueError("Configuration section 'reference' must be a mapping.")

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


def _validate_optional_file(value: Any, label: str) -> Optional[str]:
    if not value:
        return None

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise ReferenceIndexingWrapperError(
            f"Reference indexing reported {label}, but the file does not exist: {path}"
        )

    if path.stat().st_size <= 0:
        raise ReferenceIndexingWrapperError(
            f"Reference indexing reported {label}, but the file is empty: {path}"
        )

    return str(path)


def _validate_bowtie2_prefix(value: Any) -> Optional[str]:
    if not value:
        return None

    prefix = Path(str(value)).expanduser().resolve()

    small_index = [
        Path(f"{prefix}.1.bt2"),
        Path(f"{prefix}.2.bt2"),
        Path(f"{prefix}.3.bt2"),
        Path(f"{prefix}.4.bt2"),
        Path(f"{prefix}.rev.1.bt2"),
        Path(f"{prefix}.rev.2.bt2"),
    ]

    large_index = [
        Path(f"{prefix}.1.bt2l"),
        Path(f"{prefix}.2.bt2l"),
        Path(f"{prefix}.3.bt2l"),
        Path(f"{prefix}.4.bt2l"),
        Path(f"{prefix}.rev.1.bt2l"),
        Path(f"{prefix}.rev.2.bt2l"),
    ]

    small_ok = all(path.is_file() and path.stat().st_size > 0 for path in small_index)
    large_ok = all(path.is_file() and path.stat().st_size > 0 for path in large_index)

    if not small_ok and not large_ok:
        raise ReferenceIndexingWrapperError(
            f"Reference indexing reported an incomplete Bowtie2 index prefix: {prefix}"
        )

    return str(prefix)


class ReferenceIndexingStep(PipelineStep):
    step_id = "reference_indexing"
    name = "Reference Genome Indexing"
    description = "Build and validate reference genome indexes."
    version = "1.1"

    def _resolve_reference(self, context: PipelineContext) -> Path:
        reference = (
            context.get_input("reference_fasta")
            or context.get_input("reference")
            or context.get_input("genome")
        )

        reference_path = _require_nonempty_file(
            reference,
            "reference_fasta",
        )

        if reference_path.suffix.lower() not in {
            ".fa",
            ".fasta",
            ".fna",
            ".fas",
            ".faa",
        }:
            raise ValueError(
                "reference_fasta must be a FASTA file with a supported extension "
                "(.fa, .fasta, .fna, .fas, or .faa)."
            )

        return reference_path

    def _resolve_output_dir(
        self,
        context: PipelineContext,
        cfg: Dict[str, Any],
    ) -> Path:
        shared_index_dir = _get_setting(
            context,
            cfg,
            "shared_index_dir",
            None,
        )

        if shared_index_dir:
            out_dir = Path(str(shared_index_dir)).expanduser().resolve()
        else:
            out_dir = (
                Path(context.output_dir)
                .expanduser()
                .resolve()
                / "reference_index"
            )

        if out_dir.exists() and not out_dir.is_dir():
            raise NotADirectoryError(
                f"Reference index output path is not a directory: {out_dir}"
            )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        return out_dir

    def _check_unsupported_index_prefix(
        self,
        context: PipelineContext,
        cfg: Dict[str, Any],
    ) -> None:
        index_prefix = context.get_input("index_prefix")

        if index_prefix is None:
            index_prefix = cfg.get("index_prefix")

        if index_prefix is not None and str(index_prefix).strip():
            raise ReferenceIndexingWrapperError(
                "The workflow option 'index_prefix' is not supported by the current "
                "ReferenceManager API. ReferenceManager derives index names from the "
                "reference FASTA basename. Remove index_prefix or extend "
                "ReferenceManager explicitly before using a custom index basename."
            )

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_config(context)

        reference_path = self._resolve_reference(context)

        self._check_unsupported_index_prefix(
            context,
            cfg,
        )

        out_dir = self._resolve_output_dir(
            context,
            cfg,
        )

        build_mmi = _parse_bool(
            _get_setting(
                context,
                cfg,
                "build_mmi",
                True,
            ),
            "reference.build_mmi",
        )

        build_bt2 = _parse_bool(
            _get_setting(
                context,
                cfg,
                "build_bt2",
                True,
            ),
            "reference.build_bt2",
        )

        build_dict = _parse_bool(
            _get_setting(
                context,
                cfg,
                "build_dict",
                True,
            ),
            "reference.build_dict",
        )

        if not build_mmi and not build_bt2:
            raise ValueError(
                "At least one alignment index must be requested. "
                "Enable build_mmi and/or build_bt2."
            )

        manager = ReferenceManager(
            logger=print,
            workspace=str(
                Path(context.output_dir)
                .expanduser()
                .resolve()
            ),
        )

        try:
            status = manager.build_indices(
                fasta=str(reference_path),
                out_dir=str(out_dir),
                build_mmi=build_mmi,
                build_bt2=build_bt2,
                build_dict=build_dict,
            )
        except Exception as exc:
            raise ReferenceIndexingWrapperError(
                f"Reference indexing failed for: {reference_path}"
            ) from exc

        indexed_reference = _require_nonempty_file(
            status.fasta,
            "Indexed reference FASTA",
        )

        reference_dir = Path(str(status.reference_dir)).expanduser().resolve()

        if not reference_dir.is_dir():
            raise ReferenceIndexingWrapperError(
                f"Reference index directory was not created: {reference_dir}"
            )

        faidx = _validate_optional_file(
            status.faidx,
            "FASTA index (.fai)",
        )

        sequence_dict = _validate_optional_file(
            status.dict,
            "sequence dictionary",
        )

        mmi = _validate_optional_file(
            status.mmi,
            "Minimap2 index",
        )

        bt2_prefix = _validate_bowtie2_prefix(
            status.bt2_prefix,
        )

        if faidx is None:
            raise ReferenceIndexingWrapperError(
                "Reference indexing completed without a FASTA .fai index. "
                "samtools faidx is required for the conventional variant-calling workflow."
            )

        if build_mmi and mmi is None:
            raise ReferenceIndexingWrapperError(
                "build_mmi=True was requested but no Minimap2 .mmi index was produced."
            )

        if build_bt2 and bt2_prefix is None:
            raise ReferenceIndexingWrapperError(
                "build_bt2=True was requested but no complete Bowtie2 index was produced."
            )

        if build_dict and sequence_dict is None:
            print(
                "[WARN] build_dict=True was requested but no sequence dictionary "
                "was produced. The current conventional bcftools workflow does not "
                "require the sequence dictionary, so indexing can continue."
            )

        if not status.ok:
            raise ReferenceIndexingWrapperError(
                "ReferenceManager returned status.ok=False after required index validation."
            )

        self.add_output(
            "reference_index",
            str(reference_dir),
        )

        self.add_output(
            "reference_dir",
            str(reference_dir),
        )

        # Published under its own name: the user's reference_fasta input stays
        # as given, and downstream steps prefer this indexed copy.
        self.add_output(
            "indexed_reference_fasta",
            str(indexed_reference),
        )

        self.add_output(
            "faidx",
            faidx,
        )

        if sequence_dict is not None:
            self.add_output(
                "dict",
                sequence_dict,
            )

        if mmi is not None:
            self.add_output(
                "mmi",
                mmi,
            )

            self.add_output(
                "reference_mmi",
                mmi,
            )

        if bt2_prefix is not None:
            self.add_output(
                "bt2_prefix",
                bt2_prefix,
            )

            self.add_output(
                "reference_bt2",
                bt2_prefix,
            )

        self.result.message = (
            "Reference indexing completed successfully."
        )


def create_step() -> ReferenceIndexingStep:
    return ReferenceIndexingStep()


__all__ = [
    "ReferenceIndexingWrapperError",
    "ReferenceIndexingStep",
    "create_step",
]