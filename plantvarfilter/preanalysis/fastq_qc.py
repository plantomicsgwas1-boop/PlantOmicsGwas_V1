# plantvarfilter/preanalysis/fastq_qc.py

from __future__ import annotations

from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Dict, Iterator, List, Mapping, Optional, Tuple
import gzip
import io
import json
import statistics
import subprocess

import matplotlib.pyplot as plt

from plantvarfilter.core.tools import (
    ExternalToolError,
    ToolNotFoundError,
    get_tool_environment,
    resolve_tool,
)


@dataclass
class FastqQCReport:
    """Lightweight summary for FASTQ quality control."""

    platform: str
    n_reads: int
    mean_length: float
    median_length: float
    gc_percent: float
    n_percent: float
    mean_phred: Optional[float]
    per_cycle_q_mean_png: Optional[str]
    length_hist_png: Optional[str]
    gc_hist_png: Optional[str]
    fastqc_html: Optional[str]
    report_txt: str
    verdict: str
    details_json: str

    def to_dict(self) -> Dict:
        return asdict(self)


def _open_text_fastq(path: str) -> io.TextIOBase:
    p = Path(path)

    if p.suffix.lower() == ".gz":
        return io.TextIOWrapper(
            gzip.open(p, "rb"),
            encoding="utf-8",
            errors="replace",
        )

    return open(
        p,
        "r",
        encoding="utf-8",
        errors="replace",
    )


def _iter_fastq_reads(path: str) -> Iterator[Tuple[str, str]]:
    """
    Yield ``(sequence, quality)`` tuples.

    Quality is returned as an empty string when the FASTQ record does not
    contain a quality string matching the sequence length.
    """

    with _open_text_fastq(path) as fh:
        while True:
            header = fh.readline()

            if not header:
                break

            seq_line = fh.readline()
            plus_line = fh.readline()
            qual_line = fh.readline()

            if not seq_line or not plus_line or not qual_line:
                break

            seq = seq_line.strip()
            qual = qual_line.strip()

            if not plus_line.startswith("+"):
                break

            if len(qual) != len(seq):
                qual = ""

            yield seq, qual


def _consume_fastq(
    paths: List[str],
    sample_max: int,
    compute_per_cycle_q: bool = True,
) -> Tuple[
    int,
    List[int],
    int,
    int,
    int,
    List[float],
    Optional[List[float]],
]:
    """
    Stream FASTQ files and collect lightweight quality metrics.

    Returns
    -------
    n_reads
        Number of sampled reads.
    lengths
        Read lengths.
    gc_bases
        Total G/C bases.
    n_bases
        Total N bases.
    total_bases
        Total sampled bases.
    q_values_sample
        Per-read mean PHRED values.
    per_cycle_q_mean
        Mean PHRED value by cycle, when qualities are available.
    """

    try:
        sample_max = int(sample_max)
    except (TypeError, ValueError) as exc:
        raise ValueError("sample_max must be an integer.") from exc

    if sample_max < 1:
        raise ValueError("sample_max must be >= 1.")

    n_reads = 0
    lengths: List[int] = []
    gc_bases = 0
    n_bases = 0
    total_bases = 0
    q_values_sample: List[float] = []

    cycle_q_sum: List[int] = []
    cycle_q_cnt: List[int] = []

    for path in paths:
        for seq, qual in _iter_fastq_reads(path):
            n_reads += 1
            read_length = len(seq)

            lengths.append(read_length)
            total_bases += read_length
            gc_bases += sum(1 for base in seq if base in "GCgc")
            n_bases += seq.count("N") + seq.count("n")

            if qual and read_length > 0:
                q_sum = sum(ord(ch) - 33 for ch in qual)
                q_values_sample.append(q_sum / read_length)

                if compute_per_cycle_q:
                    if len(cycle_q_sum) < read_length:
                        extra = read_length - len(cycle_q_sum)
                        cycle_q_sum.extend([0] * extra)
                        cycle_q_cnt.extend([0] * extra)

                    for index, ch in enumerate(qual):
                        cycle_q_sum[index] += ord(ch) - 33
                        cycle_q_cnt[index] += 1

            if n_reads >= sample_max:
                break

        if n_reads >= sample_max:
            break

    per_cycle_q_mean: Optional[List[float]] = None

    if cycle_q_cnt:
        per_cycle_q_mean = [
            cycle_q_sum[index] / cycle_q_cnt[index]
            if cycle_q_cnt[index]
            else 0.0
            for index in range(len(cycle_q_cnt))
        ]

    return (
        n_reads,
        lengths,
        gc_bases,
        n_bases,
        total_bases,
        q_values_sample,
        per_cycle_q_mean,
    )


def _save_histogram(
    data: List[float],
    out_png: Path,
    title: str,
    xlabel: str,
) -> None:
    if not data:
        return

    out_png.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    plt.figure()
    plt.hist(data, bins=60)
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel("Count")
    plt.tight_layout()
    plt.savefig(out_png)
    plt.close()


def _save_line(
    values: List[float],
    out_png: Path,
    title: str,
    ylabel: str,
    xlabel: str = "Cycle",
) -> None:
    if not values:
        return

    out_png.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    plt.figure()
    plt.plot(
        range(1, len(values) + 1),
        values,
    )
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.tight_layout()
    plt.savefig(out_png)
    plt.close()


def _resolve_fastqc(
    fastqc_bin: Optional[str] = None,
    tools: Optional[Mapping[str, Any]] = None,
) -> Optional[str]:
    """
    Resolve FastQC through the centralized external-tool policy.

    FastQC is optional. If it is not configured or installed, return None.
    Invalid explicit configuration remains a hard error.
    """

    tool_config: Optional[Mapping[str, Any]] = tools

    if fastqc_bin is not None and str(fastqc_bin).strip():
        tool_config = {
            "fastqc": str(fastqc_bin).strip(),
        }

    try:
        path = resolve_tool(
            "fastqc",
            tools=tool_config,
        )

    except ToolNotFoundError:
        return None

    except ExternalToolError:
        raise

    return str(path) if path else None


def _run_fastqc_if_available(
    paths: List[str],
    out_dir: Path,
    logger=print,
    fastqc_bin: Optional[str] = None,
    tools: Optional[Mapping[str, Any]] = None,
) -> Optional[str]:
    """
    Run FastQC when available.

    FastQC remains optional. Absence of FastQC does not cause lightweight
    PlantOmicsGWAS FASTQ QC to fail.
    """

    try:
        fastqc = _resolve_fastqc(
            fastqc_bin=fastqc_bin,
            tools=tools,
        )

    except ExternalToolError as exc:
        raise RuntimeError(
            f"[FQ-QC] Invalid FastQC configuration: {exc}"
        ) from exc

    if not fastqc:
        logger(
            "[FQ-QC] FastQC is unavailable; "
            "continuing with internal FASTQ QC only."
        )
        return None

    cmd = [
        fastqc,
        "--outdir",  # FastQC 0.13 dropped -o; --outdir works in all versions
        str(out_dir),
        "-f",
        "fastq",
        "-q",
        *paths,
    ]

    logger(
        f"[FQ-QC] $ {' '.join(cmd)}"
    )

    try:
        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=get_tool_environment(fastqc),
            check=False,
            shell=False,
        )

    except OSError as exc:
        logger(
            f"[FQ-QC] FastQC could not be executed: {exc}"
        )
        return None

    output = proc.stdout or ""

    if output.strip():
        for line in output.strip().splitlines():
            logger(
                f"[FQ-QC] {line}"
            )

    if proc.returncode != 0:
        logger(
            f"[FQ-QC] FastQC failed with exit code {proc.returncode}."
        )
        return None

    htmls: List[Path] = []

    for input_path in paths:
        input_name = Path(input_path).name

        if input_name.endswith(".gz"):
            input_name = input_name[:-3]

        input_stem = Path(input_name).stem

        candidate = out_dir / f"{input_stem}_fastqc.html"

        if candidate.is_file() and candidate.stat().st_size > 0:
            htmls.append(candidate)

    if not htmls:
        htmls = sorted(
            path
            for path in out_dir.glob("*_fastqc.html")
            if path.is_file() and path.stat().st_size > 0
        )

    return str(htmls[0]) if htmls else None


def _decide_verdict(
    platform: str,
    n_reads: int,
    mean_len: float,
    gc_p: float,
    n_p: float,
    mean_phred: Optional[float],
) -> str:
    """
    Apply the existing lightweight rule-based QC verdict.

    Illumina / short-read:
      - Pass when mean PHRED >= 20, N% < 1 and 50 <= mean length <= 300.
      - Fail for very low sampled read counts, mean PHRED < 15 or N% > 5.

    Long-read:
      - Pass when N% < 5 and mean length >= 1000.
      - Fail for very low sampled read counts or N% > 20.

    These are lightweight QC heuristics, not universal biological filters.
    """

    platform_key = str(platform).strip().lower()

    if platform_key in (
        "illumina",
        "short",
        "sr",
    ):
        if (
            mean_phred is not None
            and mean_phred >= 20.0
            and n_p < 1.0
            and 50 <= mean_len <= 300
        ):
            return "Pass"

        if (
            n_reads < 1000
            or (
                mean_phred is not None
                and mean_phred < 15
            )
            or n_p > 5.0
        ):
            return "Fail"

        return "Warning"

    if (
        n_p < 5.0
        and mean_len >= 1000
    ):
        return "Pass"

    if (
        n_reads < 500
        or n_p > 20.0
    ):
        return "Fail"

    return "Warning"


def run_fastq_qc(
    reads1: str,
    reads2: Optional[str] = None,
    *,
    platform: str = "illumina",
    out_dir: Optional[str] = None,
    sample_max: int = 1_000_000,
    use_fastqc_if_available: bool = True,
    logger=print,
    fastqc_bin: Optional[str] = None,
    tools: Optional[Mapping[str, Any]] = None,
) -> FastqQCReport:
    """
    Perform lightweight FASTQ QC and optionally run FastQC.

    FastQC is optional. When unavailable, the internal QC analysis continues.

    Parameters
    ----------
    reads1
        Primary FASTQ file.
    reads2
        Optional second FASTQ file.
    platform
        Sequencing platform label.
    out_dir
        Output directory.
    sample_max
        Maximum number of reads sampled across supplied FASTQ files.
    use_fastqc_if_available
        Attempt to run FastQC when True.
    logger
        Logging callback.
    fastqc_bin
        Optional explicit FastQC executable path/name.
    tools
        Optional external-tool configuration mapping.

    Returns
    -------
    FastqQCReport
        Lightweight FASTQ QC results and generated artifact paths.
    """

    paths = [
        reads1,
    ]

    if reads2:
        paths.append(
            reads2
        )

    validated_paths: List[str] = []

    for path in paths:
        candidate = Path(
            path
        ).expanduser().resolve()

        if not candidate.exists():
            raise FileNotFoundError(
                f"FASTQ file not found: {candidate}"
            )

        if not candidate.is_file():
            raise ValueError(
                f"FASTQ path is not a regular file: {candidate}"
            )

        if candidate.stat().st_size <= 0:
            raise ValueError(
                f"FASTQ file is empty: {candidate}"
            )

        validated_paths.append(
            str(candidate)
        )

    paths = validated_paths

    out = Path(
        out_dir
        or (
            Path(paths[0]).parent
            / "qc"
        )
    ).expanduser().resolve()

    out.mkdir(
        parents=True,
        exist_ok=True,
    )

    (
        n_reads,
        lengths,
        gc_bases,
        n_bases,
        total_bases,
        q_values_sample,
        per_cycle_q_mean,
    ) = _consume_fastq(
        paths,
        sample_max=sample_max,
        compute_per_cycle_q=True,
    )

    mean_len = (
        statistics.mean(lengths)
        if lengths
        else 0.0
    )

    median_len = (
        statistics.median(lengths)
        if lengths
        else 0.0
    )

    gc_percent = (
        100.0 * gc_bases / total_bases
        if total_bases
        else 0.0
    )

    n_percent = (
        100.0 * n_bases / total_bases
        if total_bases
        else 0.0
    )

    mean_phred = (
        statistics.mean(q_values_sample)
        if q_values_sample
        else None
    )

    len_png: Optional[str] = None
    gc_hist_png: Optional[str] = None
    per_cycle_png: Optional[str] = None

    if lengths:
        len_png_path = out / "length_hist.png"

        _save_histogram(
            [float(value) for value in lengths],
            len_png_path,
            "Read length distribution",
            "Length (bp)",
        )

        if (
            len_png_path.is_file()
            and len_png_path.stat().st_size > 0
        ):
            len_png = str(
                len_png_path
            )

        gc_per_read: List[float] = []

        cap = min(
            len(lengths),
            50_000,
        )

        read_index = 0

        for path in paths:
            for seq, _ in _iter_fastq_reads(path):
                if read_index >= cap:
                    break

                if seq:
                    gc_count = sum(
                        base in "GCgc"
                        for base in seq
                    )

                    gc_per_read.append(
                        100.0
                        * gc_count
                        / len(seq)
                    )

                read_index += 1

            if read_index >= cap:
                break

        gc_png_path = out / "gc_percent_hist.png"

        _save_histogram(
            gc_per_read,
            gc_png_path,
            "Per-read GC% distribution",
            "GC%",
        )

        if (
            gc_png_path.is_file()
            and gc_png_path.stat().st_size > 0
        ):
            gc_hist_png = str(
                gc_png_path
            )

    if per_cycle_q_mean:
        per_cycle_png_path = out / "per_cycle_quality_mean.png"

        _save_line(
            per_cycle_q_mean,
            per_cycle_png_path,
            "Per-cycle mean PHRED",
            "Mean PHRED",
        )

        if (
            per_cycle_png_path.is_file()
            and per_cycle_png_path.stat().st_size > 0
        ):
            per_cycle_png = str(
                per_cycle_png_path
            )

    fastqc_html: Optional[str] = None

    if use_fastqc_if_available:
        fastqc_html = _run_fastqc_if_available(
            paths,
            out,
            logger=logger,
            fastqc_bin=fastqc_bin,
            tools=tools,
        )

    verdict = _decide_verdict(
        platform,
        n_reads,
        mean_len,
        gc_percent,
        n_percent,
        mean_phred,
    )

    txt = out / "fastq_qc_report.txt"

    with open(
        txt,
        "w",
        encoding="utf-8",
    ) as handle:
        handle.write(
            f"Platform: {platform}\n"
        )
        handle.write(
            f"Reads (sampled): {n_reads}\n"
        )
        handle.write(
            f"Mean length: {mean_len:.2f}\n"
        )
        handle.write(
            f"Median length: {median_len:.2f}\n"
        )
        handle.write(
            f"GC% (overall): {gc_percent:.2f}\n"
        )
        handle.write(
            f"N% (overall): {n_percent:.3f}\n"
        )

        if mean_phred is not None:
            handle.write(
                f"Mean PHRED (approx.): {mean_phred:.2f}\n"
            )

        handle.write(
            f"Verdict: {verdict}\n"
        )

        if fastqc_html:
            handle.write(
                f"FastQC: {fastqc_html}\n"
            )

    details = {
        "platform": platform,
        "n_reads": n_reads,
        "mean_length": mean_len,
        "median_length": median_len,
        "gc_percent_overall": gc_percent,
        "n_percent_overall": n_percent,
        "mean_phred": mean_phred,
        "per_cycle_quality_mean": (
            per_cycle_q_mean
            or []
        ),
        "plots": {
            "length_hist": len_png,
            "gc_hist": gc_hist_png,
            "per_cycle_quality_mean": per_cycle_png,
        },
        "fastqc_html": fastqc_html,
    }

    details_json_path = out / "fastq_qc_details.json"

    with open(
        details_json_path,
        "w",
        encoding="utf-8",
    ) as handle:
        json.dump(
            details,
            handle,
            indent=2,
            ensure_ascii=False,
        )

    return FastqQCReport(
        platform=platform,
        n_reads=n_reads,
        mean_length=mean_len,
        median_length=median_len,
        gc_percent=gc_percent,
        n_percent=n_percent,
        mean_phred=mean_phred,
        per_cycle_q_mean_png=per_cycle_png,
        length_hist_png=len_png,
        gc_hist_png=gc_hist_png,
        fastqc_html=fastqc_html,
        report_txt=str(txt),
        verdict=verdict,
        details_json=str(details_json_path),
    )


__all__ = [
    "FastqQCReport",
    "run_fastq_qc",
]