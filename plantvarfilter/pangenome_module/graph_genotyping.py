# plantvarfilter/pangenome_module/graph_genotyping.py

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, List, Mapping, Optional, Sequence, Tuple, Union
import os
import re
import shlex
import shutil
import subprocess
import time


LogFn = Optional[Callable[[str], None]]


class GraphGenotypingError(RuntimeError):
    """Raised when graph-based read mapping or genotyping fails."""


@dataclass(frozen=True)
class GraphSample:
    """
    Sequencing reads for one biological sample.

    read1 may contain single-end reads.
    If read2 is provided, paired-end mapping is used.
    """

    sample_id: str
    read1: str
    read2: Optional[str] = None


@dataclass
class GraphSampleResult:
    sample_id: str
    read1: str
    read2: Optional[str]
    gam: str
    filtered_gam: Optional[str]
    pack: str
    raw_vcf: str
    vcf_gz: str
    elapsed_seconds: float


@dataclass
class GraphGenotypingResult:
    input_graph: str
    mapping_graph: str
    graph_prefix: str
    reference_paths: List[str] = field(default_factory=list)
    snarls: str = ""
    graph_sites_vcf_gz: str = ""
    cohort_vcf_gz: str = ""
    cohort_vcf_index: str = ""
    sample_manifest_tsv: str = ""
    report_txt: str = ""
    log_txt: str = ""
    sample_results: List[GraphSampleResult] = field(default_factory=list)
    vg_version: str = ""
    bcftools_version: str = ""
    elapsed_seconds: float = 0.0


_SAMPLE_ID_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9_.-]*$")


def _emit(log: LogFn, message: str) -> None:
    if log is not None:
        log(message)
    else:
        print(message)


def _require_tool(name: str) -> str:
    path = shutil.which(name)

    if not path:
        raise GraphGenotypingError(
            f"Required external tool was not found in PATH: {name}"
        )

    return str(Path(path).resolve())


def _tool_version(executable: str, candidates: Sequence[Sequence[str]]) -> str:
    for args in candidates:
        try:
            proc = subprocess.run(
                [executable, *args],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                timeout=20,
            )
        except (OSError, subprocess.SubprocessError):
            continue

        if proc.returncode == 0:
            text = (proc.stdout or proc.stderr or "").strip()

            if text:
                return text.splitlines()[0].strip()

    return "unknown"


def _validate_positive_int(value: int, name: str, minimum: int = 1) -> int:
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer.") from exc

    if parsed < minimum:
        raise ValueError(f"{name} must be >= {minimum}; received {parsed}.")

    return parsed


def _validate_nonnegative_int(value: int, name: str) -> int:
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be an integer.") from exc

    if parsed < 0:
        raise ValueError(f"{name} must be >= 0; received {parsed}.")

    return parsed


def _validate_sample_id(sample_id: str) -> str:
    value = str(sample_id).strip()

    if not value:
        raise ValueError("Sample ID must not be empty.")

    if not _SAMPLE_ID_RE.fullmatch(value):
        raise ValueError(
            f"Invalid sample ID '{value}'. "
            "Use letters, digits, underscore, dot, and hyphen only, "
            "and begin with a letter or digit."
        )

    return value


def _validate_read_file(path_value: str, label: str) -> str:
    if not path_value:
        raise ValueError(f"{label} path must not be empty.")

    path = Path(path_value).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} was not found: {path}")

    if path.stat().st_size <= 0:
        raise GraphGenotypingError(f"{label} is empty: {path}")

    name = path.name.lower()
    accepted = (
        ".fastq",
        ".fq",
        ".fastq.gz",
        ".fq.gz",
    )

    if not name.endswith(accepted):
        raise ValueError(
            f"{label} does not have a recognized FASTQ extension: {path}"
        )

    return str(path)


def _normalize_sample(
    sample: Union[GraphSample, Mapping[str, object]],
) -> GraphSample:
    if isinstance(sample, GraphSample):
        sample_id = _validate_sample_id(sample.sample_id)
        read1 = _validate_read_file(sample.read1, f"{sample_id}: read1")
        read2 = (
            _validate_read_file(sample.read2, f"{sample_id}: read2")
            if sample.read2
            else None
        )

        return GraphSample(
            sample_id=sample_id,
            read1=read1,
            read2=read2,
        )

    if isinstance(sample, Mapping):
        sample_id = sample.get("sample_id", sample.get("sample", sample.get("id")))
        read1 = sample.get("read1", sample.get("r1", sample.get("fastq1")))
        read2 = sample.get("read2", sample.get("r2", sample.get("fastq2")))

        if sample_id is None:
            raise ValueError(
                "Sample mapping requires sample_id, sample, or id."
            )

        if read1 is None:
            raise ValueError(
                f"Sample '{sample_id}' requires read1/r1/fastq1."
            )

        normalized_id = _validate_sample_id(str(sample_id))
        normalized_r1 = _validate_read_file(
            str(read1),
            f"{normalized_id}: read1",
        )

        normalized_r2 = None

        if read2 is not None and str(read2).strip():
            normalized_r2 = _validate_read_file(
                str(read2),
                f"{normalized_id}: read2",
            )

        return GraphSample(
            sample_id=normalized_id,
            read1=normalized_r1,
            read2=normalized_r2,
        )

    raise TypeError(
        "Each sample must be a GraphSample or mapping containing "
        "sample_id/read1[/read2]."
    )


def _normalize_samples(
    samples: Sequence[Union[GraphSample, Mapping[str, object]]],
) -> List[GraphSample]:
    if not samples:
        raise ValueError("At least one sequencing sample is required.")

    normalized = [_normalize_sample(sample) for sample in samples]

    seen: set[str] = set()

    for sample in normalized:
        if sample.sample_id in seen:
            raise ValueError(
                f"Duplicate sample ID supplied: {sample.sample_id}"
            )

        seen.add(sample.sample_id)

    return normalized


def load_sample_manifest(path: str) -> List[GraphSample]:
    """
    Load a tab-delimited sample manifest.

    Required columns:
        sample_id
        read1

    Optional:
        read2
    """

    manifest = Path(path).expanduser().resolve()

    if not manifest.is_file():
        raise FileNotFoundError(f"Sample manifest was not found: {manifest}")

    if manifest.stat().st_size <= 0:
        raise GraphGenotypingError(
            f"Sample manifest is empty: {manifest}"
        )

    lines = manifest.read_text(
        encoding="utf-8",
        errors="replace",
    ).splitlines()

    if not lines:
        raise GraphGenotypingError(
            f"Sample manifest contains no records: {manifest}"
        )

    header = [value.strip() for value in lines[0].split("\t")]

    required = {"sample_id", "read1"}

    if not required.issubset(header):
        raise ValueError(
            "Sample manifest must contain tab-delimited columns: "
            "sample_id and read1. read2 is optional."
        )

    indices = {name: header.index(name) for name in header}

    samples: List[GraphSample] = []

    for line_number, line in enumerate(lines[1:], start=2):
        if not line.strip():
            continue

        fields = line.split("\t")

        if len(fields) < len(header):
            fields += [""] * (len(header) - len(fields))

        sample_id = fields[indices["sample_id"]].strip()
        read1 = fields[indices["read1"]].strip()

        read2 = ""

        if "read2" in indices:
            read2 = fields[indices["read2"]].strip()

        try:
            samples.append(
                _normalize_sample(
                    {
                        "sample_id": sample_id,
                        "read1": read1,
                        "read2": read2 or None,
                    }
                )
            )
        except Exception as exc:
            raise GraphGenotypingError(
                f"Invalid sample manifest record at line "
                f"{line_number}: {exc}"
            ) from exc

    return _normalize_samples(samples)


def _validate_graph(path_value: str) -> Path:
    if not path_value:
        raise ValueError("graph_path must not be empty.")

    graph = Path(path_value).expanduser().resolve()

    if not graph.is_file():
        raise FileNotFoundError(f"Pangenome graph was not found: {graph}")

    if graph.stat().st_size <= 0:
        raise GraphGenotypingError(
            f"Pangenome graph is empty: {graph}"
        )

    lower = graph.name.lower()

    if not (
        lower.endswith(".gfa")
        or lower.endswith(".vg")
        or lower.endswith(".gbz")
    ):
        raise ValueError(
            "graph_path must be a GFA, VG, or GBZ graph."
        )

    return graph


def _normalize_reference_paths(
    reference_paths: Sequence[str],
) -> List[str]:
    if not reference_paths:
        raise ValueError(
            "reference_paths must contain at least one explicit backbone/"
            "reference path. Graph calling must not guess which graph paths "
            "define VCF coordinates."
        )

    result: List[str] = []
    seen: set[str] = set()

    for path in reference_paths:
        value = str(path).strip()

        if not value:
            raise ValueError(
                "reference_paths contains an empty path name."
            )

        if value in seen:
            raise ValueError(
                f"Duplicate reference path supplied: {value}"
            )

        seen.add(value)
        result.append(value)

    return result


def _format_command(cmd: Sequence[str]) -> str:
    return shlex.join([str(value) for value in cmd])


def _tmp_path(path: Path) -> Path:
    return path.with_name(
        f".{path.name}.tmp.{os.getpid()}.{time.time_ns()}"
    )


def _safe_remove(path: Path) -> None:
    try:
        path.unlink(missing_ok=True)
    except OSError:
        pass


def _tail(path: Path, lines: int = 80) -> str:
    if not path.exists():
        return ""

    try:
        content = path.read_text(
            encoding="utf-8",
            errors="replace",
        ).splitlines()
    except OSError:
        return ""

    return "\n".join(content[-lines:])


def _append_log_header(
    log_path: Path,
    cmd: Sequence[str],
    cwd: Optional[Path],
) -> None:
    with log_path.open("a", encoding="utf-8") as handle:
        handle.write("\n" + "=" * 110 + "\n")
        handle.write(
            f"TIME: {time.strftime('%Y-%m-%d %H:%M:%S')}\n"
        )
        handle.write(
            f"CWD: {str(cwd) if cwd else '<none>'}\n"
        )
        handle.write(
            f"CMD: {_format_command(cmd)}\n"
        )
        handle.write("-" * 110 + "\n")


def _run_command(
    cmd: Sequence[str],
    log_path: Path,
    cwd: Optional[Path] = None,
    log: LogFn = None,
) -> None:
    command = [str(value) for value in cmd]

    if not command:
        raise ValueError("Cannot execute an empty command.")

    _emit(log, f"[GRAPH] RUN: {_format_command(command)}")
    _append_log_header(log_path, command, cwd)

    with log_path.open("a", encoding="utf-8") as stderr_handle:
        try:
            proc = subprocess.run(
                command,
                cwd=str(cwd) if cwd else None,
                stdout=stderr_handle,
                stderr=stderr_handle,
            )
        except OSError as exc:
            raise GraphGenotypingError(
                f"Failed to execute command:\n"
                f"{_format_command(command)}\n{exc}"
            ) from exc

    if proc.returncode != 0:
        tail = _tail(log_path)

        raise GraphGenotypingError(
            f"Command failed with exit code {proc.returncode}:\n"
            f"{_format_command(command)}\n"
            f"See log: {log_path}\n"
            f"--- log tail ---\n{tail}\n"
            f"--- end log tail ---"
        )


def _run_to_file(
    cmd: Sequence[str],
    output_path: Path,
    log_path: Path,
    cwd: Optional[Path] = None,
    log: LogFn = None,
) -> None:
    command = [str(value) for value in cmd]

    if not command:
        raise ValueError("Cannot execute an empty command.")

    output_path.parent.mkdir(parents=True, exist_ok=True)

    temporary = _tmp_path(output_path)
    _safe_remove(temporary)

    _emit(
        log,
        f"[GRAPH] RUN: {_format_command(command)} "
        f"> {output_path}",
    )

    _append_log_header(log_path, command, cwd)

    try:
        with temporary.open("wb") as stdout_handle, log_path.open(
            "a",
            encoding="utf-8",
        ) as stderr_handle:
            proc = subprocess.run(
                command,
                cwd=str(cwd) if cwd else None,
                stdout=stdout_handle,
                stderr=stderr_handle,
            )
    except OSError as exc:
        _safe_remove(temporary)

        raise GraphGenotypingError(
            f"Failed to execute command:\n"
            f"{_format_command(command)}\n{exc}"
        ) from exc

    if proc.returncode != 0:
        _safe_remove(temporary)

        tail = _tail(log_path)

        raise GraphGenotypingError(
            f"Command failed with exit code {proc.returncode}:\n"
            f"{_format_command(command)}\n"
            f"See log: {log_path}\n"
            f"--- log tail ---\n{tail}\n"
            f"--- end log tail ---"
        )

    if not temporary.exists() or temporary.stat().st_size <= 0:
        _safe_remove(temporary)

        raise GraphGenotypingError(
            f"Command produced no usable output:\n"
            f"{_format_command(command)}"
        )

    os.replace(temporary, output_path)


def _capture_command(
    cmd: Sequence[str],
    log_path: Path,
) -> str:
    command = [str(value) for value in cmd]

    _append_log_header(log_path, command, None)

    try:
        proc = subprocess.run(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise GraphGenotypingError(
            f"Failed to execute command: "
            f"{_format_command(command)}: {exc}"
        ) from exc

    with log_path.open("a", encoding="utf-8") as handle:
        if proc.stdout:
            handle.write(proc.stdout)
            if not proc.stdout.endswith("\n"):
                handle.write("\n")

        if proc.stderr:
            handle.write(proc.stderr)
            if not proc.stderr.endswith("\n"):
                handle.write("\n")

    if proc.returncode != 0:
        raise GraphGenotypingError(
            f"Command failed with exit code {proc.returncode}: "
            f"{_format_command(command)}"
        )

    return proc.stdout


def _validate_nonempty_file(path: Path, description: str) -> None:
    if not path.is_file():
        raise GraphGenotypingError(
            f"{description} was not created: {path}"
        )

    if path.stat().st_size <= 0:
        raise GraphGenotypingError(
            f"{description} is empty: {path}"
        )


def _find_autoindex_gbz(prefix: Path) -> Path:
    preferred = Path(f"{prefix}.giraffe.gbz")

    if preferred.is_file() and preferred.stat().st_size > 0:
        return preferred.resolve()

    candidates = sorted(
        [
            path.resolve()
            for path in prefix.parent.glob(
                f"{prefix.name}*.gbz"
            )
            if path.is_file() and path.stat().st_size > 0
        ]
    )

    if len(candidates) == 1:
        return candidates[0]

    if not candidates:
        raise GraphGenotypingError(
            "vg autoindex completed but no GBZ graph/index was found "
            f"for prefix: {prefix}"
        )

    raise GraphGenotypingError(
        "Multiple GBZ files were produced and the mapping graph is "
        "ambiguous: "
        + ", ".join(map(str, candidates))
    )


def _prepare_mapping_graph(
    graph: Path,
    prefix: Path,
    vg: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> Path:
    if graph.name.lower().endswith(".gbz"):
        _emit(
            log,
            f"[GRAPH] Existing GBZ supplied; autoindex conversion "
            f"is not required: {graph}",
        )
        return graph

    if not graph.name.lower().endswith(".gfa"):
        raise GraphGenotypingError(
            "Automatic short-read Giraffe indexing in this module "
            "currently accepts GFA or prebuilt GBZ input. "
            "Convert VG to a suitable GFA/GBZ before graph genotyping."
        )

    cmd = [
        vg,
        "autoindex",
        "--workflow",
        "sr-giraffe",
        "--gfa",
        str(graph),
        "--prefix",
        str(prefix),
        "--threads",
        str(threads),
    ]

    _emit(
        log,
        "[GRAPH] Preparing short-read Giraffe indexes with vg autoindex.",
    )

    _run_command(
        cmd=cmd,
        log_path=log_path,
        cwd=prefix.parent,
        log=log,
    )

    mapping_graph = _find_autoindex_gbz(prefix)
    _validate_nonempty_file(
        mapping_graph,
        "Giraffe GBZ graph",
    )

    return mapping_graph


def _list_graph_paths(
    graph: Path,
    vg: str,
    log_path: Path,
) -> List[str]:
    output = _capture_command(
        [
            vg,
            "paths",
            "--list",
            "-x",
            str(graph),
        ],
        log_path,
    )

    return [
        line.strip()
        for line in output.splitlines()
        if line.strip()
    ]


def _validate_reference_paths_in_graph(
    graph: Path,
    reference_paths: Sequence[str],
    vg: str,
    log_path: Path,
) -> List[str]:
    graph_paths = _list_graph_paths(
        graph=graph,
        vg=vg,
        log_path=log_path,
    )

    if not graph_paths:
        raise GraphGenotypingError(
            f"No named graph paths were found in mapping graph: {graph}"
        )

    available = set(graph_paths)

    missing = [
        path
        for path in reference_paths
        if path not in available
    ]

    if missing:
        preview = ", ".join(graph_paths[:30])

        raise GraphGenotypingError(
            "One or more requested reference paths are absent from "
            f"the mapping graph: {', '.join(missing)}.\n"
            f"Available graph paths include: {preview}"
        )

    return graph_paths


def _reference_path_args(
    reference_paths: Sequence[str],
) -> List[str]:
    args: List[str] = []

    for path in reference_paths:
        args.extend(["-p", path])

    return args


def _build_snarls(
    graph: Path,
    output_path: Path,
    vg: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> None:
    _emit(
        log,
        "[GRAPH] Computing graph snarls once for consistent "
        "site decomposition across all samples.",
    )

    _run_to_file(
        [
            vg,
            "snarls",
            "-t",
            str(threads),
            str(graph),
        ],
        output_path=output_path,
        log_path=log_path,
        log=log,
    )

    _validate_nonempty_file(
        output_path,
        "Snarl decomposition",
    )


def _build_graph_sites_vcf(
    graph: Path,
    snarls: Path,
    reference_paths: Sequence[str],
    raw_vcf: Path,
    vcf_gz: Path,
    vg: str,
    bcftools: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> None:
    cmd = [
        vg,
        "deconstruct",
        *(_reference_path_args(reference_paths)),
        "-r",
        str(snarls),
        str(graph),
    ]

    _emit(
        log,
        "[GRAPH] Deconstructing graph variation relative to the "
        "explicit backbone/reference paths.",
    )

    _run_to_file(
        cmd,
        output_path=raw_vcf,
        log_path=log_path,
        log=log,
    )

    _validate_vcf_structure(
        raw_vcf,
        bcftools=bcftools,
        log_path=log_path,
    )

    _sort_compress_index_vcf(
        raw_vcf=raw_vcf,
        output_vcf_gz=vcf_gz,
        bcftools=bcftools,
        threads=threads,
        log_path=log_path,
        log=log,
    )


def _map_sample(
    sample: GraphSample,
    graph: Path,
    output_gam: Path,
    vg: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> None:
    cmd = [
        vg,
        "giraffe",
        "-Z",
        str(graph),
        "-f",
        sample.read1,
    ]

    if sample.read2:
        cmd.extend(
            [
                "-f",
                sample.read2,
            ]
        )

    cmd.extend(
        [
            "-t",
            str(threads),
        ]
    )

    _emit(
        log,
        f"[GRAPH][{sample.sample_id}] Mapping "
        f"{'paired-end' if sample.read2 else 'single-end'} "
        "short reads with vg giraffe.",
    )

    _run_to_file(
        cmd,
        output_path=output_gam,
        log_path=log_path,
        log=log,
    )


def _filter_gam(
    input_gam: Path,
    output_gam: Path,
    min_mapq: int,
    vg: str,
    log_path: Path,
    log: LogFn,
) -> None:
    if min_mapq <= 0:
        raise ValueError(
            "_filter_gam should only be called when min_mapq > 0."
        )

    _emit(
        log,
        f"[GRAPH] Filtering GAM alignments at MAPQ >= {min_mapq}.",
    )

    _run_to_file(
        [
            vg,
            "filter",
            "-q",
            str(min_mapq),
            str(input_gam),
        ],
        output_path=output_gam,
        log_path=log_path,
        log=log,
    )


def _build_pack(
    graph: Path,
    gam: Path,
    pack_path: Path,
    vg: str,
    threads: int,
    min_base_quality: int,
    log_path: Path,
    log: LogFn,
) -> None:
    cmd = [
        vg,
        "pack",
        "-x",
        str(graph),
        "-g",
        str(gam),
        "-o",
        str(pack_path),
        "-t",
        str(threads),
    ]

    if min_base_quality > 0:
        cmd.extend(
            [
                "-Q",
                str(min_base_quality),
            ]
        )

    _emit(
        log,
        "[GRAPH] Building graph coverage pack from mapped reads.",
    )

    _run_command(
        cmd=cmd,
        log_path=log_path,
        log=log,
    )

    _validate_nonempty_file(
        pack_path,
        "VG coverage pack",
    )


def _call_sample(
    sample_id: str,
    graph: Path,
    snarls: Path,
    graph_sites_vcf_gz: Path,
    reference_paths: Sequence[str],
    pack_path: Path,
    raw_vcf: Path,
    vg: str,
    threads: int,
    ploidy: int,
    log_path: Path,
    log: LogFn,
) -> None:
    cmd = [
        vg,
        "call",
        "-k",
        str(pack_path),
        "-r",
        str(snarls),
        "-s",
        sample_id,
        "-d",
        str(ploidy),
        "-t",
        str(threads),
        *(_reference_path_args(reference_paths)),
        "-v",
        str(graph_sites_vcf_gz),
        str(graph),
    ]

    _emit(
        log,
        f"[GRAPH][{sample_id}] Genotyping the common graph-defined "
        "site set with vg call.",
    )

    _run_to_file(
        cmd,
        output_path=raw_vcf,
        log_path=log_path,
        log=log,
    )


def _validate_vcf_structure(
    vcf_path: Path,
    bcftools: str,
    log_path: Path,
) -> None:
    _validate_nonempty_file(
        vcf_path,
        "VCF",
    )

    _capture_command(
        [
            bcftools,
            "view",
            "-h",
            str(vcf_path),
        ],
        log_path,
    )


def _sort_compress_index_vcf(
    raw_vcf: Path,
    output_vcf_gz: Path,
    bcftools: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> Path:
    temporary = _tmp_path(output_vcf_gz)

    _safe_remove(temporary)

    cmd = [
        bcftools,
        "sort",
        "--threads",
        str(threads),
        "-Oz",
        "-o",
        str(temporary),
        str(raw_vcf),
    ]

    _emit(
        log,
        f"[GRAPH] Sorting and bgzip-compressing VCF: {output_vcf_gz}",
    )

    _run_command(
        cmd=cmd,
        log_path=log_path,
        log=log,
    )

    _validate_nonempty_file(
        temporary,
        "Compressed VCF",
    )

    os.replace(
        temporary,
        output_vcf_gz,
    )

    _run_command(
        [
            bcftools,
            "index",
            "--force",
            "--tbi",
            str(output_vcf_gz),
        ],
        log_path=log_path,
        log=log,
    )

    index_path = Path(
        str(output_vcf_gz) + ".tbi"
    )

    _validate_nonempty_file(
        index_path,
        "VCF tabix index",
    )

    return index_path


def _query_vcf_samples(
    vcf_path: Path,
    bcftools: str,
    log_path: Path,
) -> List[str]:
    output = _capture_command(
        [
            bcftools,
            "query",
            "-l",
            str(vcf_path),
        ],
        log_path,
    )

    return [
        line.strip()
        for line in output.splitlines()
        if line.strip()
    ]


def _validate_single_sample_vcf(
    vcf_path: Path,
    expected_sample: str,
    bcftools: str,
    log_path: Path,
) -> None:
    samples = _query_vcf_samples(
        vcf_path=vcf_path,
        bcftools=bcftools,
        log_path=log_path,
    )

    if samples != [expected_sample]:
        raise GraphGenotypingError(
            f"Graph-genotyped VCF for '{expected_sample}' contains "
            f"unexpected sample columns: {samples}"
        )


def _merge_sample_vcfs(
    sample_vcfs: Sequence[Path],
    output_vcf_gz: Path,
    expected_samples: Sequence[str],
    bcftools: str,
    threads: int,
    log_path: Path,
    log: LogFn,
) -> Path:
    if not sample_vcfs:
        raise ValueError("No sample VCF files were supplied for cohort merge.")

    temporary = _tmp_path(output_vcf_gz)
    _safe_remove(temporary)

    cmd = [
        bcftools,
        "merge",
        "--merge",
        "all",
        "--threads",
        str(threads),
        "-Oz",
        "-o",
        str(temporary),
        *[str(path) for path in sample_vcfs],
    ]

    _emit(
        log,
        "[GRAPH] Combining per-sample genotype columns into one "
        "multi-sample cohort VCF.",
    )

    _run_command(
        cmd=cmd,
        log_path=log_path,
        log=log,
    )

    _validate_nonempty_file(
        temporary,
        "Merged cohort VCF",
    )

    os.replace(
        temporary,
        output_vcf_gz,
    )

    _run_command(
        [
            bcftools,
            "index",
            "--force",
            "--tbi",
            str(output_vcf_gz),
        ],
        log_path=log_path,
        log=log,
    )

    index_path = Path(
        str(output_vcf_gz) + ".tbi"
    )

    _validate_nonempty_file(
        index_path,
        "Cohort VCF tabix index",
    )

    observed = _query_vcf_samples(
        vcf_path=output_vcf_gz,
        bcftools=bcftools,
        log_path=log_path,
    )

    expected = list(expected_samples)

    if observed != expected:
        if set(observed) != set(expected):
            raise GraphGenotypingError(
                "Merged cohort VCF sample set does not match the "
                f"input cohort. Expected={expected}; observed={observed}"
            )

        raise GraphGenotypingError(
            "Merged cohort VCF contains the correct samples but in an "
            f"unexpected order. Expected={expected}; observed={observed}"
        )

    return index_path


def _count_vcf_records(
    vcf_path: Path,
    bcftools: str,
    log_path: Path,
) -> int:
    command = [
        bcftools,
        "view",
        "-H",
        str(vcf_path),
    ]

    _append_log_header(
        log_path,
        command,
        None,
    )

    try:
        proc = subprocess.Popen(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
    except OSError as exc:
        raise GraphGenotypingError(
            f"Failed to count VCF records: {exc}"
        ) from exc

    count = 0

    assert proc.stdout is not None

    for _ in proc.stdout:
        count += 1

    stderr = proc.stderr.read() if proc.stderr else ""
    return_code = proc.wait()

    if stderr:
        with log_path.open(
            "a",
            encoding="utf-8",
        ) as handle:
            handle.write(stderr)

            if not stderr.endswith("\n"):
                handle.write("\n")

    if return_code != 0:
        raise GraphGenotypingError(
            f"bcftools failed while counting records in {vcf_path}."
        )

    return count


def _write_sample_manifest(
    path: Path,
    samples: Sequence[GraphSample],
) -> None:
    temporary = _tmp_path(path)

    try:
        with temporary.open(
            "w",
            encoding="utf-8",
        ) as handle:
            handle.write(
                "sample_id\tread1\tread2\tlayout\n"
            )

            for sample in samples:
                handle.write(
                    f"{sample.sample_id}\t"
                    f"{sample.read1}\t"
                    f"{sample.read2 or ''}\t"
                    f"{'paired' if sample.read2 else 'single'}\n"
                )

        os.replace(
            temporary,
            path,
        )

    except Exception:
        _safe_remove(temporary)
        raise


def _write_report(
    report_path: Path,
    input_graph: Path,
    mapping_graph: Path,
    reference_paths: Sequence[str],
    graph_paths_count: int,
    graph_sites_vcf: Path,
    graph_site_count: int,
    cohort_vcf: Path,
    samples: Sequence[GraphSample],
    sample_results: Sequence[GraphSampleResult],
    min_mapq: int,
    min_base_quality: int,
    ploidy: int,
    threads: int,
    vg_version: str,
    bcftools_version: str,
    manifest_path: Path,
    log_path: Path,
    elapsed_seconds: float,
) -> None:
    temporary = _tmp_path(report_path)

    try:
        with temporary.open(
            "w",
            encoding="utf-8",
        ) as handle:
            handle.write(
                "PlantOmicsGWAS - Graph Genotyping Report\n"
            )
            handle.write(
                "=" * 72 + "\n\n"
            )

            handle.write(
                "SCIENTIFIC SCOPE\n"
            )
            handle.write(
                "----------------\n"
            )
            handle.write(
                "This module maps sequencing reads to a pangenome graph "
                "and genotypes graph-defined variation.\n"
            )
            handle.write(
                "It does not perform PanGWAS directly. The resulting "
                "multi-sample VCF is intended for downstream variant-PAV "
                "or genotype-based analyses.\n"
            )
            handle.write(
                "All samples are genotyped against the same graph, "
                "reference path set, snarl decomposition, and "
                "graph-defined variant site set.\n\n"
            )

            handle.write(
                "GRAPH\n"
            )
            handle.write(
                "-----\n"
            )
            handle.write(
                f"Input graph: {input_graph}\n"
            )
            handle.write(
                f"Mapping/calling graph: {mapping_graph}\n"
            )
            handle.write(
                f"Named graph paths: {graph_paths_count}\n"
            )
            handle.write(
                "Reference paths:\n"
            )

            for reference in reference_paths:
                handle.write(
                    f"  - {reference}\n"
                )

            handle.write(
                f"Graph-defined sites VCF: {graph_sites_vcf}\n"
            )
            handle.write(
                f"Graph-defined site count: {graph_site_count}\n\n"
            )

            handle.write(
                "COHORT\n"
            )
            handle.write(
                "------\n"
            )
            handle.write(
                f"Samples: {len(samples)}\n"
            )
            handle.write(
                f"Sample manifest: {manifest_path}\n"
            )
            handle.write(
                f"Cohort VCF: {cohort_vcf}\n"
            )
            handle.write(
                f"Ploidy: {ploidy}\n"
            )
            handle.write(
                f"Minimum mapping quality: {min_mapq}\n"
            )
            handle.write(
                f"Minimum base quality for pack: "
                f"{min_base_quality}\n\n"
            )

            handle.write(
                "PER-SAMPLE OUTPUTS\n"
            )
            handle.write(
                "------------------\n"
            )

            for result in sample_results:
                handle.write(
                    f"{result.sample_id}\n"
                )
                handle.write(
                    f"  GAM: {result.gam}\n"
                )

                if result.filtered_gam:
                    handle.write(
                        f"  Filtered GAM: {result.filtered_gam}\n"
                    )

                handle.write(
                    f"  Pack: {result.pack}\n"
                )
                handle.write(
                    f"  VCF: {result.vcf_gz}\n"
                )
                handle.write(
                    f"  Elapsed seconds: "
                    f"{result.elapsed_seconds:.3f}\n"
                )

            handle.write(
                "\nSOFTWARE\n"
            )
            handle.write(
                "--------\n"
            )
            handle.write(
                f"vg version: {vg_version}\n"
            )
            handle.write(
                f"bcftools version: {bcftools_version}\n"
            )
            handle.write(
                f"Threads: {threads}\n\n"
            )

            handle.write(
                "PROVENANCE / INTERPRETATION\n"
            )
            handle.write(
                "---------------------------\n"
            )
            handle.write(
                "The final VCF is a cohort representation of "
                "sample genotypes obtained from a common graph-based "
                "site definition. Combining sample columns here must "
                "not be described as independent de novo per-sample "
                "variant discovery followed by naive locus merging.\n"
            )
            handle.write(
                "Graph-derived VCF output may subsequently be converted "
                "to binary variant presence/absence representation by "
                "VariantPAVBuilder for PanGWAS.\n\n"
            )

            handle.write(
                "RUNTIME\n"
            )
            handle.write(
                "-------\n"
            )
            handle.write(
                f"Elapsed seconds: {elapsed_seconds:.3f}\n"
            )
            handle.write(
                f"Log: {log_path}\n"
            )

        os.replace(
            temporary,
            report_path,
        )

    except Exception:
        _safe_remove(temporary)
        raise


def genotype_pangenome_graph(
    graph_path: str,
    samples: Sequence[Union[GraphSample, Mapping[str, object]]],
    output_dir: str,
    reference_paths: Sequence[str],
    threads: int = 8,
    min_mapq: int = 0,
    min_base_quality: int = 0,
    ploidy: int = 2,
    keep_raw_gam: bool = True,
    keep_raw_vcf: bool = False,
    logger: LogFn = None,
) -> GraphGenotypingResult:
    """
    Map short-read sequencing data to a pangenome graph and genotype
    graph-defined variants using vg.

    Workflow
    --------
    GFA/GBZ
        -> vg autoindex --workflow sr-giraffe (for GFA)
        -> common GBZ mapping graph
        -> validate explicit reference path(s)
        -> vg snarls
        -> vg deconstruct
        -> common graph-defined site VCF

    For each biological sample:
        FASTQ
        -> vg giraffe
        -> optional vg filter
        -> vg pack
        -> vg call against the common graph/site definition
        -> sorted/indexed single-sample VCF

    Finally:
        single-sample genotype VCFs
        -> bcftools merge
        -> multi-sample cohort VCF

    Important
    ---------
    This module is intentionally restricted to short-read Giraffe
    mapping. Long-read graph mapping requires different indexing and
    mapping presets and should be implemented as a separate validated
    pathway rather than silently reusing short-read parameters.

    reference_paths must explicitly identify the graph path(s) defining
    VCF coordinates. The function will not guess the reference path.
    """

    start_time = time.time()

    threads = _validate_positive_int(
        threads,
        "threads",
        minimum=1,
    )

    min_mapq = _validate_nonnegative_int(
        min_mapq,
        "min_mapq",
    )

    min_base_quality = _validate_nonnegative_int(
        min_base_quality,
        "min_base_quality",
    )

    ploidy = _validate_positive_int(
        ploidy,
        "ploidy",
        minimum=1,
    )

    if ploidy not in {1, 2}:
        raise ValueError(
            "vg call currently supports ploidy 1 or 2 in this pathway."
        )

    graph = _validate_graph(
        graph_path
    )

    cohort_samples = _normalize_samples(
        samples
    )

    references = _normalize_reference_paths(
        reference_paths
    )

    out_dir = Path(
        output_dir
    ).expanduser().resolve()

    out_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    sample_dir = out_dir / "samples"
    sample_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    index_dir = out_dir / "graph_index"
    index_dir.mkdir(
        parents=True,
        exist_ok=True,
    )

    log_path = out_dir / "graph_genotyping.log"
    report_path = out_dir / "graph_genotyping_report.txt"
    manifest_path = out_dir / "graph_genotyping_samples.tsv"

    snarls_path = out_dir / "graph.snarls"
    graph_sites_raw = out_dir / "graph_sites.raw.vcf"
    graph_sites_vcf_gz = out_dir / "graph_sites.vcf.gz"
    cohort_vcf_gz = out_dir / "graph_genotypes.vcf.gz"

    log_path.write_text(
        "",
        encoding="utf-8",
    )

    vg = _require_tool(
        "vg"
    )

    bcftools = _require_tool(
        "bcftools"
    )

    vg_version = _tool_version(
        vg,
        [
            ["version", "-s"],
            ["version"],
            ["--version"],
        ],
    )

    bcftools_version = _tool_version(
        bcftools,
        [
            ["--version"],
        ],
    )

    _emit(
        logger,
        "[GRAPH] Graph genotyping started.",
    )
    _emit(
        logger,
        f"[GRAPH] Input graph: {graph}",
    )
    _emit(
        logger,
        f"[GRAPH] Samples: {len(cohort_samples)}",
    )
    _emit(
        logger,
        f"[GRAPH] Reference paths: {', '.join(references)}",
    )
    _emit(
        logger,
        f"[GRAPH] vg: {vg_version}",
    )
    _emit(
        logger,
        f"[GRAPH] bcftools: {bcftools_version}",
    )

    _write_sample_manifest(
        manifest_path,
        cohort_samples,
    )

    graph_prefix = index_dir / "pangenome"

    mapping_graph = _prepare_mapping_graph(
        graph=graph,
        prefix=graph_prefix,
        vg=vg,
        threads=threads,
        log_path=log_path,
        log=logger,
    )

    graph_paths = _validate_reference_paths_in_graph(
        graph=mapping_graph,
        reference_paths=references,
        vg=vg,
        log_path=log_path,
    )

    _emit(
        logger,
        f"[GRAPH] Mapping graph contains {len(graph_paths)} "
        "named paths.",
    )

    _build_snarls(
        graph=mapping_graph,
        output_path=snarls_path,
        vg=vg,
        threads=threads,
        log_path=log_path,
        log=logger,
    )

    _build_graph_sites_vcf(
        graph=mapping_graph,
        snarls=snarls_path,
        reference_paths=references,
        raw_vcf=graph_sites_raw,
        vcf_gz=graph_sites_vcf_gz,
        vg=vg,
        bcftools=bcftools,
        threads=threads,
        log_path=log_path,
        log=logger,
    )

    graph_site_count = _count_vcf_records(
        graph_sites_vcf_gz,
        bcftools=bcftools,
        log_path=log_path,
    )

    if graph_site_count == 0:
        raise GraphGenotypingError(
            "No graph-defined variant sites were obtained from "
            "vg deconstruct. Check the graph structure, reference "
            "path selection, and pangenome construction."
        )

    _emit(
        logger,
        f"[GRAPH] Graph-defined variant sites: "
        f"{graph_site_count:,}",
    )

    sample_results: List[GraphSampleResult] = []
    sample_vcfs: List[Path] = []

    for index, sample in enumerate(
        cohort_samples,
        start=1,
    ):
        sample_start = time.time()

        _emit(
            logger,
            f"[GRAPH] Sample {index}/{len(cohort_samples)}: "
            f"{sample.sample_id}",
        )

        sample_output_dir = (
            sample_dir / sample.sample_id
        )

        sample_output_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        gam_path = (
            sample_output_dir
            / f"{sample.sample_id}.gam"
        )

        filtered_gam_path = (
            sample_output_dir
            / f"{sample.sample_id}.filtered.gam"
        )

        pack_path = (
            sample_output_dir
            / f"{sample.sample_id}.pack"
        )

        raw_vcf = (
            sample_output_dir
            / f"{sample.sample_id}.raw.vcf"
        )

        vcf_gz = (
            sample_output_dir
            / f"{sample.sample_id}.vcf.gz"
        )

        _map_sample(
            sample=sample,
            graph=mapping_graph,
            output_gam=gam_path,
            vg=vg,
            threads=threads,
            log_path=log_path,
            log=logger,
        )

        _validate_nonempty_file(
            gam_path,
            f"GAM for sample {sample.sample_id}",
        )

        gam_for_pack = gam_path
        filtered_result: Optional[str] = None

        if min_mapq > 0:
            _filter_gam(
                input_gam=gam_path,
                output_gam=filtered_gam_path,
                min_mapq=min_mapq,
                vg=vg,
                log_path=log_path,
                log=logger,
            )

            _validate_nonempty_file(
                filtered_gam_path,
                f"Filtered GAM for sample "
                f"{sample.sample_id}",
            )

            gam_for_pack = filtered_gam_path
            filtered_result = str(
                filtered_gam_path
            )

        _build_pack(
            graph=mapping_graph,
            gam=gam_for_pack,
            pack_path=pack_path,
            vg=vg,
            threads=threads,
            min_base_quality=min_base_quality,
            log_path=log_path,
            log=logger,
        )

        _call_sample(
            sample_id=sample.sample_id,
            graph=mapping_graph,
            snarls=snarls_path,
            graph_sites_vcf_gz=graph_sites_vcf_gz,
            reference_paths=references,
            pack_path=pack_path,
            raw_vcf=raw_vcf,
            vg=vg,
            threads=threads,
            ploidy=ploidy,
            log_path=log_path,
            log=logger,
        )

        _validate_vcf_structure(
            raw_vcf,
            bcftools=bcftools,
            log_path=log_path,
        )

        _sort_compress_index_vcf(
            raw_vcf=raw_vcf,
            output_vcf_gz=vcf_gz,
            bcftools=bcftools,
            threads=threads,
            log_path=log_path,
            log=logger,
        )

        _validate_single_sample_vcf(
            vcf_path=vcf_gz,
            expected_sample=sample.sample_id,
            bcftools=bcftools,
            log_path=log_path,
        )

        if not keep_raw_vcf:
            _safe_remove(
                raw_vcf
            )

        if not keep_raw_gam:
            _safe_remove(
                gam_path
            )

            if min_mapq > 0:
                _safe_remove(
                    filtered_gam_path
                )

        sample_elapsed = (
            time.time()
            - sample_start
        )

        sample_results.append(
            GraphSampleResult(
                sample_id=sample.sample_id,
                read1=sample.read1,
                read2=sample.read2,
                gam=str(gam_path),
                filtered_gam=filtered_result,
                pack=str(pack_path),
                raw_vcf=str(raw_vcf),
                vcf_gz=str(vcf_gz),
                elapsed_seconds=sample_elapsed,
            )
        )

        sample_vcfs.append(
            vcf_gz
        )

        _emit(
            logger,
            f"[GRAPH][{sample.sample_id}] Completed in "
            f"{sample_elapsed:.2f} seconds.",
        )

    cohort_index = _merge_sample_vcfs(
        sample_vcfs=sample_vcfs,
        output_vcf_gz=cohort_vcf_gz,
        expected_samples=[
            sample.sample_id
            for sample in cohort_samples
        ],
        bcftools=bcftools,
        threads=threads,
        log_path=log_path,
        log=logger,
    )

    cohort_site_count = _count_vcf_records(
        cohort_vcf_gz,
        bcftools=bcftools,
        log_path=log_path,
    )

    if cohort_site_count == 0:
        raise GraphGenotypingError(
            "The final cohort VCF contains no variant records."
        )

    if cohort_site_count != graph_site_count:
        _emit(
            logger,
            "[GRAPH][WARNING] Cohort VCF record count differs from "
            "the initial graph-site VCF. This may occur when vg call "
            "does not emit every graph-defined site for every sample. "
            "Missing sample/site observations must remain missing and "
            "must not be silently converted to reference genotypes.",
        )

    elapsed_seconds = (
        time.time()
        - start_time
    )

    _write_report(
        report_path=report_path,
        input_graph=graph,
        mapping_graph=mapping_graph,
        reference_paths=references,
        graph_paths_count=len(graph_paths),
        graph_sites_vcf=graph_sites_vcf_gz,
        graph_site_count=graph_site_count,
        cohort_vcf=cohort_vcf_gz,
        samples=cohort_samples,
        sample_results=sample_results,
        min_mapq=min_mapq,
        min_base_quality=min_base_quality,
        ploidy=ploidy,
        threads=threads,
        vg_version=vg_version,
        bcftools_version=bcftools_version,
        manifest_path=manifest_path,
        log_path=log_path,
        elapsed_seconds=elapsed_seconds,
    )

    if not keep_raw_vcf:
        _safe_remove(
            graph_sites_raw
        )

    _emit(
        logger,
        f"[GRAPH] Graph genotyping completed in "
        f"{elapsed_seconds:.2f} seconds.",
    )
    _emit(
        logger,
        f"[GRAPH] Final cohort VCF: {cohort_vcf_gz}",
    )

    return GraphGenotypingResult(
        input_graph=str(graph),
        mapping_graph=str(mapping_graph),
        graph_prefix=str(graph_prefix),
        reference_paths=list(references),
        snarls=str(snarls_path),
        graph_sites_vcf_gz=str(graph_sites_vcf_gz),
        cohort_vcf_gz=str(cohort_vcf_gz),
        cohort_vcf_index=str(cohort_index),
        sample_manifest_tsv=str(manifest_path),
        report_txt=str(report_path),
        log_txt=str(log_path),
        sample_results=sample_results,
        vg_version=vg_version,
        bcftools_version=bcftools_version,
        elapsed_seconds=elapsed_seconds,
    )


__all__ = [
    "GraphGenotypingError",
    "GraphSample",
    "GraphSampleResult",
    "GraphGenotypingResult",
    "load_sample_manifest",
    "genotype_pangenome_graph",
]