"""
PlantOmicsGWAS Core Pipeline - FASTQ Quality Control

Workflow wrapper for:
    plantvarfilter.preanalysis.fastq_qc.run_fastq_qc

The FASTQ QC implementation remains inside run_fastq_qc().
This wrapper resolves workflow inputs, validates FASTQ selection,
invokes the QC implementation, validates generated artifacts,
and publishes stable workflow outputs.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional, Tuple

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.core.samples import resolve_fastq_samples, run_per_sample
from plantvarfilter.preanalysis.fastq_qc import run_fastq_qc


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
    "sr",
    "shortread",
    "shortreads",
}


class FastqQCWrapperError(RuntimeError):
    """Raised when the FASTQ-QC workflow wrapper cannot complete safely."""


def _get_config(context: PipelineContext) -> Dict[str, Any]:
    cfg = context.config.get("fastq_qc", {})

    if cfg is None:
        return {}

    if not isinstance(cfg, dict):
        raise ValueError("Configuration section 'fastq_qc' must be a mapping.")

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

    if platform not in SHORT_READ_PLATFORMS | LONG_READ_PLATFORMS:
        raise ValueError(
            f"Unsupported FASTQ QC platform: {value}. "
            "Supported values are illumina, short, sr, ont, nanopore, "
            "pb, pacbio, hifi, and long."
        )

    return platform


def _is_long_read_platform(platform: str) -> bool:
    return platform in LONG_READ_PLATFORMS


def _require_nonempty_file(value: Any, label: str) -> Path:
    if not value:
        raise ValueError(f"Missing required input: {label}")

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {path}")

    return path


def _validate_fastq_file(value: Any, label: str) -> Path:
    path = _require_nonempty_file(value, label)

    name = path.name.lower()

    if not name.endswith((".fastq", ".fq", ".fastq.gz", ".fq.gz")):
        raise ValueError(
            f"{label} is not a supported FASTQ file: {path}. "
            "Expected .fastq, .fq, .fastq.gz, or .fq.gz."
        )

    return path


def _validate_output_file(
    value: Any,
    label: str,
    required: bool = True,
) -> Optional[str]:
    if not value:
        if required:
            raise FastqQCWrapperError(
                f"FASTQ QC completed without reporting {label}."
            )

        return None

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FastqQCWrapperError(
            f"FASTQ QC completed but {label} was not created: {path}"
        )

    if path.stat().st_size <= 0:
        raise FastqQCWrapperError(
            f"FASTQ QC completed but {label} is empty: {path}"
        )

    return str(path)


class FastqQCStep(PipelineStep):
    step_id = "fastq_qc"
    name = "FASTQ Quality Control"
    description = "Run quality control on raw FASTQ reads."
    version = "1.1"

    @staticmethod
    def _list_fastq_files(fastq_dir: Path) -> list[Path]:
        files: list[Path] = []

        for pattern in ("*.fastq", "*.fq", "*.fastq.gz", "*.fq.gz"):
            files.extend(fastq_dir.glob(pattern))

        return sorted(
            {path.resolve() for path in files if path.is_file()},
            key=lambda path: path.name,
        )

    @staticmethod
    def _mate_name_candidates(read1: Path) -> list[str]:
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
            (".1.", ".2."),
        ]

        for old, new in replacements:
            if old in name:
                candidate = name.replace(old, new, 1)

                if candidate != name:
                    candidates.append(candidate)

        return candidates

    def _discover_fastq_input(
        self,
        fastq_dir: Path,
        platform: str,
    ) -> Tuple[str, Optional[str]]:
        if not fastq_dir.exists():
            raise FileNotFoundError(
                f"FASTQ directory not found: {fastq_dir}"
            )

        if not fastq_dir.is_dir():
            raise NotADirectoryError(
                f"FASTQ path is not a directory: {fastq_dir}"
            )

        fastq_files = self._list_fastq_files(fastq_dir)

        if not fastq_files:
            raise FileNotFoundError(
                f"No FASTQ files found in: {fastq_dir}"
            )

        if _is_long_read_platform(platform):
            if len(fastq_files) != 1:
                raise ValueError(
                    "Automatic FASTQ discovery for long-read QC requires exactly "
                    f"one FASTQ file, but {len(fastq_files)} files were found in "
                    f"{fastq_dir}. Provide reads1 explicitly."
                )

            return str(fastq_files[0]), None

        if len(fastq_files) == 1:
            return str(fastq_files[0]), None

        read1_candidates = [
            path
            for path in fastq_files
            if any(
                token in path.name
                for token in (
                    "_R1_",
                    "_R1.",
                    "_R1",
                    ".R1.",
                    "-R1-",
                    "_1_",
                    "_1.",
                    ".1.",
                )
            )
        ]

        if len(read1_candidates) != 1:
            raise ValueError(
                "Automatic FASTQ discovery is ambiguous. "
                f"Found {len(fastq_files)} FASTQ files and "
                f"{len(read1_candidates)} possible R1 files in {fastq_dir}. "
                "Provide reads1 and reads2 explicitly."
            )

        reads1 = read1_candidates[0]
        files_by_name = {
            path.name: path
            for path in fastq_files
        }

        reads2_candidates: list[Path] = []

        for candidate_name in self._mate_name_candidates(reads1):
            candidate = files_by_name.get(candidate_name)

            if candidate is not None:
                reads2_candidates.append(candidate)

        reads2_candidates = list(
            dict.fromkeys(reads2_candidates)
        )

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
                "FASTQ directory contains additional FASTQ files beyond the "
                "detected pair. Automatic selection could mix samples. "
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
            reads1_path = _validate_fastq_file(
                reads1,
                "reads1",
            )

            reads2_path: Optional[Path] = None

            if reads2:
                reads2_path = _validate_fastq_file(
                    reads2,
                    "reads2",
                )

            if _is_long_read_platform(platform) and reads2_path is not None:
                raise ValueError(
                    "Long-read FASTQ QC accepts one reads input. "
                    "Do not provide reads2 for ONT/PacBio/HiFi/long-read data."
                )

            return (
                str(reads1_path),
                str(reads2_path) if reads2_path else None,
            )

        if reads2:
            raise ValueError(
                "reads2 was provided without reads1."
            )

        fastq_dir = context.get_input("fastq_dir")

        if not fastq_dir:
            raise ValueError(
                "Missing FASTQ QC input. Provide reads1 or fastq_dir."
            )

        fastq_dir_path = (
            Path(str(fastq_dir))
            .expanduser()
            .resolve()
        )

        return self._discover_fastq_input(
            fastq_dir_path,
            platform,
        )

    def execute(self, context: PipelineContext) -> None:
        cfg = _get_config(context)

        platform = _normalize_platform(
            _get_setting(
                context,
                cfg,
                "platform",
                "illumina",
            )
        )

        samples = resolve_fastq_samples(
            context,
            long_reads=_is_long_read_platform(platform),
        )

        if samples:
            self._execute_samples(context, samples)
            return

        reads1, reads2 = self._resolve_reads(
            context,
            platform,
        )

        sample_max_value = context.get_input("sample_max")

        if sample_max_value is None:
            sample_max_value = cfg.get(
                "sample_max",
                context.compute.get(
                    "sample_max",
                    1_000_000,
                ),
            )

        sample_max = _parse_int(
            sample_max_value,
            "fastq_qc.sample_max",
            minimum=1,
        )

        use_fastqc_value = context.get_input(
            "use_fastqc_if_available"
        )

        if use_fastqc_value is None:
            use_fastqc_value = cfg.get(
                "use_fastqc_if_available",
                context.compute.get(
                    "use_fastqc_if_available",
                    True,
                ),
            )

        use_fastqc = _parse_bool(
            use_fastqc_value,
            "fastq_qc.use_fastqc_if_available",
        )

        out_dir = (
            Path(context.output_dir)
            .expanduser()
            .resolve()
            / "fastq_qc"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        try:
            report = run_fastq_qc(
                reads1=reads1,
                reads2=reads2,
                platform=platform,
                out_dir=str(out_dir),
                sample_max=sample_max,
                use_fastqc_if_available=use_fastqc,
                logger=print,
            )

        except Exception as exc:
            raise FastqQCWrapperError(
                "FASTQ quality control failed."
            ) from exc

        report_txt = _validate_output_file(
            report.report_txt,
            "FASTQ QC text report",
        )

        details_json = _validate_output_file(
            report.details_json,
            "FASTQ QC details JSON",
        )

        length_hist_png = _validate_output_file(
            report.length_hist_png,
            "read-length histogram",
            required=False,
        )

        gc_hist_png = _validate_output_file(
            report.gc_hist_png,
            "GC histogram",
            required=False,
        )

        per_cycle_q_mean_png = _validate_output_file(
            report.per_cycle_q_mean_png,
            "per-cycle quality plot",
            required=False,
        )

        fastqc_html = _validate_output_file(
            report.fastqc_html,
            "FastQC HTML report",
            required=False,
        )

        if int(report.n_reads) <= 0:
            raise FastqQCWrapperError(
                "FASTQ QC completed but no reads were sampled."
            )

        qc_reports: Dict[str, Any] = {
            "report_txt": report_txt,
            "details_json": details_json,
            "platform": str(report.platform),
            "verdict": str(report.verdict),
            "n_reads": int(report.n_reads),
        }

        if length_hist_png is not None:
            qc_reports["length_hist_png"] = length_hist_png

        if gc_hist_png is not None:
            qc_reports["gc_hist_png"] = gc_hist_png

        if per_cycle_q_mean_png is not None:
            qc_reports["per_cycle_q_mean_png"] = per_cycle_q_mean_png

        if fastqc_html is not None:
            qc_reports["fastqc_html"] = fastqc_html

        self.add_output(
            "qc_reports",
            qc_reports,
        )

        self.add_output(
            "fastq_qc_dir",
            str(out_dir),
        )

        self.add_output(
            "report_txt",
            report_txt,
        )

        self.add_output(
            "details_json",
            details_json,
        )

        if length_hist_png is not None:
            self.add_output(
                "length_hist_png",
                length_hist_png,
            )

        if gc_hist_png is not None:
            self.add_output(
                "gc_hist_png",
                gc_hist_png,
            )

        if per_cycle_q_mean_png is not None:
            self.add_output(
                "per_cycle_q_mean_png",
                per_cycle_q_mean_png,
            )

        if fastqc_html is not None:
            self.add_output(
                "fastqc_html",
                fastqc_html,
            )

        self.add_output(
            "fastq_qc_verdict",
            str(report.verdict),
        )

        self.result.message = (
            f"FASTQ QC completed with verdict: {report.verdict}"
        )


    def _execute_samples(self, context: PipelineContext, samples) -> None:
        """Run FASTQ QC for every sample of a multi-sample run."""
        base = Path(context.output_dir).expanduser().resolve()
        runs = run_per_sample(
            self,
            context,
            samples,
            overrides=lambda s: {
                "reads1": s.reads1,
                "reads2": s.reads2,
                "fastq_dir": None,
                "samples_file": None,
            },
            output_dir=lambda s: base / "fastq_qc" / "samples" / s.name,
        )

        out_dir = base / "fastq_qc"
        summary = out_dir / "fastq_qc_summary.tsv"
        reports: Dict[str, Any] = {}
        with open(summary, "w") as handle:
            handle.write("sample\tverdict\tn_reads\treport_txt\n")
            for sample, outputs in zip(samples, runs):
                report = dict(outputs["qc_reports"])
                reports[sample.name] = report
                handle.write(
                    f"{sample.name}\t{report['verdict']}\t{report['n_reads']}\t"
                    f"{report['report_txt']}\n"
                )

        verdicts = {report["verdict"] for report in reports.values()}
        flagged = sorted(
            name for name, report in reports.items()
            if str(report["verdict"]).upper() not in {"PASS", "OK", "GOOD"}
        )

        self.add_output("qc_reports", reports)
        self.add_output("fastq_qc_dir", str(out_dir))
        self.add_output("fastq_qc_summary", str(summary))
        self.add_output("sample_names", [sample.name for sample in samples])
        self.add_output(
            "fastq_qc_verdict",
            next(iter(verdicts)) if len(verdicts) == 1 else "MIXED",
        )

        if flagged:
            self.warning(
                f"{len(flagged)} of {len(samples)} samples were not marked PASS: "
                + ", ".join(flagged[:10])
                + (" ..." if len(flagged) > 10 else "")
            )

        self.result.message = (
            f"FASTQ QC completed for {len(samples)} samples; summary: {summary}"
        )


def create_step() -> FastqQCStep:
    return FastqQCStep()


__all__ = [
    "FastqQCWrapperError",
    "FastqQCStep",
    "create_step",
]