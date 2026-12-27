"""
PlantOmicsGWAS Core Pipeline - Read Alignment

Workflow wrapper for:
    plantvarfilter.preanalysis.aligner.Aligner

The alignment implementation itself remains in the Aligner class. This module
only resolves workflow inputs, validates them, invokes the aligner, validates
the produced artifacts, and publishes stable workflow outputs.
"""

from __future__ import annotations

import shlex
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.core.samples import resolve_fastq_samples, run_per_sample
from plantvarfilter.preanalysis.aligner import Aligner


LONG_READ_PLATFORMS = {
    "ont",
    "nanopore",
    "pb",
    "pacbio",
    "hifi",
    "long",
    "longread",
    "longreads",
}

SHORT_READ_PLATFORMS = {
    "illumina",
    "short",
    "shortread",
    "shortreads",
}


class AlignmentWrapperError(RuntimeError):
    """Raised when the alignment workflow wrapper cannot complete safely."""


def _get_config(context: PipelineContext) -> Dict[str, Any]:
    cfg = context.config.get("alignment", {})

    if cfg is None:
        return {}

    if not isinstance(cfg, dict):
        raise ValueError("Configuration section 'alignment' must be a mapping.")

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


def _normalize_platform(value: Any) -> str:
    platform = str(value or "illumina").strip().lower()

    aliases = {
        "nanopore": "ont",
        "longread": "long",
        "longreads": "long",
        "shortread": "short",
        "shortreads": "short",
    }

    platform = aliases.get(platform, platform)

    supported = SHORT_READ_PLATFORMS | LONG_READ_PLATFORMS

    if platform not in supported:
        raise ValueError(
            f"Unsupported sequencing platform: {value}. "
            "Supported values are illumina, short, ont, nanopore, pb, pacbio, hifi, and long."
        )

    return platform


def _is_long_read_platform(platform: str) -> bool:
    return platform in LONG_READ_PLATFORMS


class AlignmentStep(PipelineStep):
    step_id = "alignment"
    name = "Read Alignment"
    description = "Align sequencing reads to the reference genome."
    version = "1.1"

    @staticmethod
    def _list_fastq_files(fastq_dir: Path) -> list[Path]:
        extensions = ("*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz")
        files: list[Path] = []

        for pattern in extensions:
            files.extend(fastq_dir.glob(pattern))

        return sorted(
            {path.resolve() for path in files if path.is_file()},
            key=lambda path: path.name,
        )

    @staticmethod
    def _paired_name_candidates(read1: Path) -> list[str]:
        name = read1.name
        candidates: list[str] = []

        replacements = [
            ("_R1_", "_R2_"),
            ("_R1.", "_R2."),
            ("_R1", "_R2"),
            (".R1.", ".R2."),
            ("-R1-", "-R2-"),
            ("_1_", "_2_"),
            ("_1.", "_2."),
            ("_1", "_2"),
            (".1.", ".2."),
        ]

        for old, new in replacements:
            if old in name:
                candidate = name.replace(old, new, 1)

                if candidate != name:
                    candidates.append(candidate)

        return candidates

    def _find_fastq_input(
        self,
        fastq_dir: Path,
        platform: str,
    ) -> Tuple[str, Optional[str]]:
        if not fastq_dir.exists():
            raise FileNotFoundError(f"FASTQ directory not found: {fastq_dir}")

        if not fastq_dir.is_dir():
            raise NotADirectoryError(f"FASTQ path is not a directory: {fastq_dir}")

        fastq_files = self._list_fastq_files(fastq_dir)

        if not fastq_files:
            raise FileNotFoundError(f"No FASTQ files found in: {fastq_dir}")

        if _is_long_read_platform(platform):
            if len(fastq_files) != 1:
                raise ValueError(
                    "Automatic FASTQ discovery for long-read alignment requires exactly "
                    f"one FASTQ file, but {len(fastq_files)} files were found in {fastq_dir}. "
                    "Provide reads1 explicitly to avoid ambiguous sample selection."
                )

            return str(fastq_files[0]), None

        if len(fastq_files) == 1:
            return str(fastq_files[0]), None

        read1_candidates = [
            path
            for path in fastq_files
            if any(
                token in path.name
                for token in ("_R1_", "_R1.", "_R1", ".R1.", "-R1-", "_1_", "_1.", ".1.")
            )
        ]

        if len(read1_candidates) != 1:
            raise ValueError(
                "Automatic paired-end FASTQ discovery is ambiguous. "
                f"Found {len(fastq_files)} FASTQ files and "
                f"{len(read1_candidates)} possible R1 files in {fastq_dir}. "
                "Provide reads1 and reads2 explicitly."
            )

        reads1 = read1_candidates[0]
        file_by_name = {path.name: path for path in fastq_files}

        reads2_candidates = []

        for candidate_name in self._paired_name_candidates(reads1):
            candidate = file_by_name.get(candidate_name)

            if candidate is not None:
                reads2_candidates.append(candidate)

        reads2_candidates = list(dict.fromkeys(reads2_candidates))

        if len(reads2_candidates) != 1:
            raise ValueError(
                "Could not identify exactly one R2 mate for "
                f"{reads1.name}. Provide reads1 and reads2 explicitly."
            )

        reads2 = reads2_candidates[0]

        remaining = [
            path
            for path in fastq_files
            if path not in {reads1, reads2}
        ]

        if remaining:
            raise ValueError(
                "FASTQ directory contains additional files beyond the detected pair. "
                "Automatic selection could silently choose the wrong sample. "
                "Provide reads1 and reads2 explicitly."
            )

        return str(reads1), str(reads2)

    def _resolve_reads(
        self,
        context: PipelineContext,
        platform: str,
    ) -> Tuple[str, Optional[str]]:
        reads1 = context.get_input("reads1")
        reads2 = context.get_input("reads2")

        if reads1:
            reads1_path = _require_nonempty_file(reads1, "reads1")

            reads2_path: Optional[Path] = None

            if reads2:
                reads2_path = _require_nonempty_file(reads2, "reads2")

            if _is_long_read_platform(platform) and reads2_path is not None:
                raise ValueError(
                    "Long-read alignment accepts one reads input. "
                    "Do not provide reads2 for ONT/PacBio/HiFi/long-read data."
                )

            return str(reads1_path), str(reads2_path) if reads2_path else None

        if reads2:
            raise ValueError("reads2 was provided without reads1.")

        fastq_dir = context.get_input("fastq_dir")

        if not fastq_dir:
            raise ValueError(
                "Missing alignment input. Provide reads1 explicitly or provide fastq_dir."
            )

        fastq_path = Path(str(fastq_dir)).expanduser().resolve()

        return self._find_fastq_input(fastq_path, platform)

    @staticmethod
    def _bowtie2_index_exists(prefix: Path) -> bool:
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

        return all(path.is_file() and path.stat().st_size > 0 for path in small_index) or all(
            path.is_file() and path.stat().st_size > 0 for path in large_index
        )

    def _resolve_reference(
        self,
        context: PipelineContext,
        platform: str,
    ) -> str:
        if _is_long_read_platform(platform):
            reference = (
                context.get_input("mmi")
                or context.get_input("reference_mmi")
                or context.get_input("reference_fasta")
                or context.get_input("reference")
            )

            if not reference:
                raise ValueError(
                    "Missing reference for long-read alignment. "
                    "Provide reference_mmi/mmi or reference_fasta."
                )

            ref_path = Path(str(reference)).expanduser().resolve()

            if not ref_path.is_file():
                raise FileNotFoundError(
                    f"Reference FASTA/MMI not found: {ref_path}"
                )

            if ref_path.stat().st_size <= 0:
                raise ValueError(
                    f"Reference FASTA/MMI is empty: {ref_path}"
                )

            return str(ref_path)

        reference = (
            context.get_input("bt2_prefix")
            or context.get_input("reference_bt2")
            or context.get_input("reference_index")
            or context.get_input("indexed_reference_fasta")
            or context.get_input("reference_fasta")
            or context.get_input("reference")
        )

        if not reference:
            raise ValueError(
                "Missing reference for short-read alignment. "
                "Provide a Bowtie2 index prefix or reference_fasta."
            )

        reference_text = str(reference).strip()
        ref_path = Path(reference_text).expanduser()

        fasta_suffixes = {
            ".fa",
            ".fasta",
            ".fna",
            ".fas",
            ".faa",
        }

        if ref_path.suffix.lower() in fasta_suffixes:
            ref_path = ref_path.resolve()

            if not ref_path.is_file():
                raise FileNotFoundError(
                    f"Reference FASTA not found: {ref_path}"
                )

            if ref_path.stat().st_size <= 0:
                raise ValueError(
                    f"Reference FASTA is empty: {ref_path}"
                )

            return str(ref_path)

        prefix = ref_path.resolve()

        if self._bowtie2_index_exists(prefix):
            return str(prefix)

        if prefix.is_file() and prefix.stat().st_size > 0:
            return str(prefix)

        raise FileNotFoundError(
            "Bowtie2 reference index prefix was not found or is incomplete: "
            f"{prefix}"
        )

    @staticmethod
    def _resolve_read_group(
        context: PipelineContext,
        cfg: Dict[str, Any],
    ) -> Optional[Dict[str, str]]:
        value = context.get_input("read_group")

        if value is None:
            value = cfg.get("read_group")

        if value is None:
            return None

        if not isinstance(value, dict):
            raise ValueError(
                "alignment.read_group must be a mapping such as "
                "{'ID': 'sample1', 'SM': 'sample1', 'PL': 'ILLUMINA'}."
            )

        read_group = {
            str(key).strip(): str(item).strip()
            for key, item in value.items()
            if str(key).strip() and str(item).strip()
        }

        if not read_group:
            return None

        if "ID" not in read_group or "SM" not in read_group:
            raise ValueError(
                "alignment.read_group requires both ID and SM."
            )

        return read_group

    @staticmethod
    def _validate_result_file(
        value: Any,
        label: str,
        required: bool = True,
    ) -> Optional[str]:
        if not value:
            if required:
                raise AlignmentWrapperError(
                    f"Alignment completed without reporting {label}."
                )

            return None

        path = Path(str(value)).expanduser().resolve()

        if not path.is_file():
            raise AlignmentWrapperError(
                f"Alignment completed but {label} was not created: {path}"
            )

        if path.stat().st_size <= 0:
            raise AlignmentWrapperError(
                f"Alignment completed but {label} is empty: {path}"
            )

        return str(path)

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_config(context)

        platform_value = _get_setting(
            context,
            cfg,
            "platform",
            context.get_tool("platform") or "illumina",
        )

        platform = _normalize_platform(platform_value)

        samples = resolve_fastq_samples(
            context,
            long_reads=_is_long_read_platform(platform),
        )

        if samples:
            self._execute_samples(context, cfg, platform, samples)
            return

        reads1, reads2 = self._resolve_reads(
            context,
            platform,
        )

        reference = self._resolve_reference(
            context,
            platform,
        )

        threads_value = context.get_input("threads")

        if threads_value is None:
            threads_value = cfg.get(
                "threads",
                getattr(context, "threads", 1),
            )

        threads = _parse_int(
            threads_value,
            "alignment.threads",
            minimum=1,
        )

        save_sam_value = context.get_input("save_sam")

        if save_sam_value is None:
            save_sam_value = cfg.get(
                "save_sam",
                context.compute.get("save_sam", False),
            )

        save_sam = _parse_bool(
            save_sam_value,
            "alignment.save_sam",
        )

        read_group = self._resolve_read_group(
            context,
            cfg,
        )

        out_prefix = _get_setting(
            context,
            cfg,
            "out_prefix",
            "plantomicsgwas_alignment",
        )

        out_prefix = str(out_prefix).strip()

        if not out_prefix:
            raise ValueError(
                "alignment.out_prefix must not be empty."
            )

        if Path(out_prefix).name != out_prefix:
            raise ValueError(
                "alignment.out_prefix must be a filename prefix, not a path."
            )

        out_dir = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "alignment"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        aligner = Aligner(
            logger=print,
            workspace=str(Path(context.output_dir).expanduser().resolve()),
        )

        try:
            result = aligner.align(
                platform=platform,
                reference=reference,
                reads1=reads1,
                reads2=reads2,
                threads=threads,
                read_group=read_group,
                save_sam=save_sam,
                out_dir=str(out_dir),
                out_prefix=out_prefix,
            )
        except Exception as exc:
            raise AlignmentWrapperError(
                f"Read alignment failed for platform '{platform}'."
            ) from exc

        bam = self._validate_result_file(
            result.bam,
            "sorted BAM",
        )

        bai = self._validate_result_file(
            result.bai,
            "BAM index",
        )

        flagstat = self._validate_result_file(
            result.flagstat,
            "flagstat report",
        )

        sam = self._validate_result_file(
            result.sam,
            "SAM output",
            required=False,
        )

        if save_sam and sam is None:
            raise AlignmentWrapperError(
                "save_sam=True was requested but no SAM file was produced."
            )

        self.add_output(
            "alignment_dir",
            str(out_dir),
        )

        self.add_output(
            "bam",
            bam,
        )

        self.add_output(
            "alignment_bam",
            bam,
        )

        self.add_output(
            "bam_file",
            bam,
        )

        self.add_output(
            "bai",
            bai,
        )

        self.add_output(
            "flagstat",
            flagstat,
        )

        if sam is not None:
            self.add_output(
                "sam",
                sam,
            )

        self.add_output(
            "alignment_tool",
            str(result.tool),
        )

        self.add_output(
            "alignment_platform",
            platform,
        )

        try:
            elapsed = float(result.elapsed_sec)
        except (TypeError, ValueError) as exc:
            raise AlignmentWrapperError(
                "Alignment result contains an invalid elapsed_sec value."
            ) from exc

        cmdline = str(result.cmdline or "").strip()

        if cmdline:
            try:
                self.result.command = shlex.split(cmdline)
            except ValueError:
                self.result.command = [cmdline]

        self.result.message = (
            f"Alignment completed using {result.tool} "
            f"in {elapsed:.2f} seconds."
        )


    def _execute_samples(self, context, cfg, platform, samples) -> None:
        """Align every sample of a multi-sample run to the same reference.

        Each sample gets its own BAM named after it and a read group with
        ID and SM set to the sample name, so variant calling labels the
        genotype columns with the sample names.
        """
        rg_platform = (
            "ONT" if platform in {"ont", "nanopore"}
            else "PACBIO" if _is_long_read_platform(platform)
            else "ILLUMINA"
        )
        runs = run_per_sample(
            self,
            context,
            samples,
            overrides=lambda s: {
                "reads1": s.reads1,
                "reads2": s.reads2,
                "fastq_dir": None,
                "samples_file": None,
                "out_prefix": s.name,
                "read_group": {"ID": s.name, "SM": s.name, "PL": rg_platform},
            },
        )

        bams = [outputs["bam"] for outputs in runs]
        self.add_output("alignment_dir", str(Path(runs[0]["alignment_dir"])))
        self.add_output("alignment_bams", bams)
        self.add_output("alignment_bais", [outputs["bai"] for outputs in runs])
        self.add_output("flagstats", [outputs["flagstat"] for outputs in runs])
        self.add_output("sample_names", [sample.name for sample in samples])
        self.add_output("alignment_tool", str(runs[0]["alignment_tool"]))
        self.add_output("alignment_platform", platform)
        self.result.message = f"Aligned {len(samples)} samples."


def create_step() -> AlignmentStep:
    return AlignmentStep()


__all__ = [
    "AlignmentWrapperError",
    "AlignmentStep",
    "create_step",
]