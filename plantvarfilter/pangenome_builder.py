# plantvarfilter/pangenome_builder.py

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Sequence, TextIO, Tuple, Union
import gzip
import os
import re
import shlex
import shutil
import subprocess
import time


FASTA_EXTS = (".fa", ".fasta", ".fna", ".fas")


class PangenomeBuildError(RuntimeError):
    """Raised when pangenome graph construction fails."""


@dataclass(frozen=True)
class AssemblyStats:
    path: str
    sample_id: str
    sequence_count: int
    total_bases: int
    file_size_bytes: int


@dataclass(frozen=True)
class GFAStats:
    header_records: int = 0
    segment_records: int = 0
    link_records: int = 0
    path_records: int = 0
    walk_records: int = 0
    known_segment_bases: int = 0


@dataclass
class PangenomeBuildResult:
    pangenome_gfa: Optional[str] = None
    pangenome_vg: Optional[str] = None
    pangenome_vg_gz: Optional[str] = None
    pangenome_fasta: Optional[str] = None

    report_txt: str = ""
    log_txt: str = ""
    manifest_tsv: str = ""

    backbone: Optional[str] = None
    backbone_sample_id: Optional[str] = None

    inputs_used: List[str] = field(default_factory=list)
    renamed_inputs: List[str] = field(default_factory=list)
    included_files: List[str] = field(default_factory=list)
    skipped_files: List[str] = field(default_factory=list)

    total_sequences_written: int = 0
    total_bases_written: int = 0
    total_sequences_included: int = 0
    total_bases_included: int = 0

    gfa_segments: int = 0
    gfa_links: int = 0
    gfa_paths: int = 0
    gfa_walks: int = 0
    gfa_known_segment_bases: int = 0

    minigraph_version: str = ""
    vg_version: str = ""

    elapsed_seconds: float = 0.0


def _log(logger: Optional[Callable[[str], None]], message: str) -> None:
    if logger is not None:
        logger(message)
    else:
        print(message)


def _require_tool(tool: str) -> str:
    resolved = shutil.which(tool)
    if not resolved:
        raise PangenomeBuildError(f"Required external tool was not found in PATH: {tool}")
    return str(Path(resolved).resolve())


def _tool_version(tool_path: str, tool_name: str) -> str:
    commands: List[List[str]] = []

    if tool_name == "vg":
        commands.extend([
            [tool_path, "version", "-s"],
            [tool_path, "version"],
            [tool_path, "--version"],
        ])
    else:
        commands.extend([
            [tool_path, "--version"],
            [tool_path, "-V"],
        ])

    for cmd in commands:
        try:
            proc = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, timeout=15)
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
        raise ValueError(f"{name} must be an integer, got {value!r}.") from exc

    if parsed < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {parsed}.")

    return parsed


def _validate_mode(mode: str) -> str:
    value = str(mode).strip().lower()

    if value not in {"full", "fast"}:
        raise ValueError(f"Unsupported pangenome build mode '{mode}'. Allowed values are: full, fast.")

    return value


def _validate_minigraph_preset(preset: str) -> str:
    value = str(preset).strip()

    if not value:
        raise ValueError("minigraph_preset must not be empty.")

    if not re.fullmatch(r"[A-Za-z0-9_.-]+", value):
        raise ValueError(
            "minigraph_preset contains unsupported characters. "
            "Use a valid Minigraph preset name such as 'ggs'."
        )

    return value


def _strip_fasta_suffix(path: Path) -> str:
    name = path.name

    if name.lower().endswith(".gz"):
        name = name[:-3]

    lower = name.lower()

    for extension in FASTA_EXTS:
        if lower.endswith(extension):
            return name[:-len(extension)]

    return Path(name).stem


def _sample_id_from_path(path: Path) -> str:
    raw = _strip_fasta_suffix(path).strip()

    if not raw:
        raise ValueError(f"Could not derive a sample ID from FASTA path: {path}")

    sample_id = re.sub(r"[^A-Za-z0-9_.-]+", "_", raw).strip("._-")

    if not sample_id:
        raise ValueError(f"Could not derive a valid sample ID from FASTA path: {path}")

    return sample_id


def _is_fasta_path(path: Path) -> bool:
    name = path.name.lower()

    if name.endswith(".gz"):
        name = name[:-3]

    return any(name.endswith(ext) for ext in FASTA_EXTS)


def _is_fasta(path: Path) -> bool:
    return path.is_file() and _is_fasta_path(path)


def _open_fasta_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")

    return path.open("r", encoding="utf-8", errors="replace")


def _list_fastas_in_dir(directory: Path) -> List[Path]:
    return sorted(
        [path.resolve() for path in directory.iterdir() if _is_fasta(path)],
        key=lambda path: path.name.lower(),
    )


def _resolve_assemblies_input(assemblies_input: Union[str, Sequence[str]]) -> List[Path]:
    if isinstance(assemblies_input, (list, tuple)):
        if not assemblies_input:
            raise ValueError("assemblies_input list is empty.")

        paths = [Path(value).expanduser().resolve() for value in assemblies_input]

    elif isinstance(assemblies_input, str):
        candidate = Path(assemblies_input).expanduser().resolve()

        if not candidate.exists():
            raise FileNotFoundError(f"Assemblies input was not found: {candidate}")

        if candidate.is_dir():
            paths = _list_fastas_in_dir(candidate)

            if not paths:
                raise ValueError(f"No FASTA files were found in directory: {candidate}")

        elif candidate.is_file():
            paths = [candidate]

        else:
            raise ValueError(f"Unsupported assemblies_input: {assemblies_input}")

    else:
        raise TypeError("assemblies_input must be a directory path, FASTA path, or sequence of FASTA paths.")

    resolved: List[Path] = []
    seen: set[str] = set()

    for path in paths:
        if not path.exists():
            raise FileNotFoundError(f"FASTA file was not found: {path}")

        if not path.is_file():
            raise ValueError(f"Assembly input is not a regular file: {path}")

        if not _is_fasta_path(path):
            raise ValueError(
                f"Unsupported assembly file extension: {path}. "
                f"Supported FASTA extensions are {', '.join(FASTA_EXTS)} with optional .gz compression."
            )

        if path.stat().st_size <= 0:
            raise ValueError(f"Assembly FASTA is empty: {path}")

        key = os.path.normcase(str(path.resolve()))

        if key in seen:
            raise ValueError(f"Duplicate assembly FASTA was supplied: {path}")

        seen.add(key)
        resolved.append(path.resolve())

    if len(resolved) < 2:
        raise ValueError("At least two distinct assembly FASTA files are required to build a pangenome graph.")

    return resolved


def _inspect_fasta(path: Path) -> AssemblyStats:
    sequence_count = 0
    total_bases = 0
    current_identifier: Optional[str] = None
    identifiers: set[str] = set()

    try:
        with _open_fasta_text(path) as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                line = raw_line.strip()

                if not line:
                    continue

                if line.startswith(">"):
                    header = line[1:].strip()

                    if not header:
                        raise ValueError(f"Empty FASTA header in {path} at line {line_number}.")

                    identifier = header.split()[0]

                    if not identifier:
                        raise ValueError(f"Invalid FASTA header in {path} at line {line_number}.")

                    if identifier in identifiers:
                        raise ValueError(
                            f"Duplicate sequence identifier '{identifier}' in FASTA {path}. "
                            "Sequence identifiers must be unique within each assembly."
                        )

                    identifiers.add(identifier)
                    current_identifier = identifier
                    sequence_count += 1
                    continue

                if current_identifier is None:
                    raise ValueError(
                        f"Sequence data appeared before the first FASTA header in {path} at line {line_number}."
                    )

                sequence = "".join(line.split())

                if not sequence:
                    continue

                if any(ord(character) < 33 for character in sequence):
                    raise ValueError(f"Invalid control character in FASTA sequence at {path}:{line_number}.")

                total_bases += len(sequence)

    except OSError as exc:
        raise PangenomeBuildError(f"Could not read FASTA file {path}: {exc}") from exc

    if sequence_count == 0:
        raise ValueError(f"No FASTA records were found in assembly: {path}")

    if total_bases == 0:
        raise ValueError(f"Assembly FASTA contains no sequence bases: {path}")

    return AssemblyStats(
        path=str(path),
        sample_id=_sample_id_from_path(path),
        sequence_count=sequence_count,
        total_bases=total_bases,
        file_size_bytes=path.stat().st_size,
    )


def _inspect_assemblies(paths: Sequence[Path], logger: Optional[Callable[[str], None]]) -> Dict[Path, AssemblyStats]:
    result: Dict[Path, AssemblyStats] = {}
    sample_ids: Dict[str, Path] = {}

    for index, path in enumerate(paths, start=1):
        _log(logger, f"[PAN] Inspecting assembly {index}/{len(paths)}: {path}")

        stats = _inspect_fasta(path)

        if stats.sample_id in sample_ids:
            other = sample_ids[stats.sample_id]
            raise ValueError(
                f"Duplicate derived sample ID '{stats.sample_id}' for assemblies:\n"
                f"  {other}\n"
                f"  {path}\n"
                "Rename one of the assembly files so sample provenance remains unambiguous."
            )

        sample_ids[stats.sample_id] = path
        result[path] = stats

        _log(
            logger,
            f"[PAN] Assembly stats: sample={stats.sample_id}, "
            f"sequences={stats.sequence_count}, bases={stats.total_bases:,}",
        )

    return result


def _resolve_explicit_backbone(backbone: str, inputs: Sequence[Path]) -> Path:
    requested = Path(backbone).expanduser().resolve()

    for path in inputs:
        if path == requested:
            return path

    raise ValueError(
        f"Explicit backbone is not present among the supplied assemblies: {requested}"
    )


def _pick_backbone(
    paths: Sequence[Path],
    stats: Dict[Path, AssemblyStats],
    strategy: str = "largest",
    explicit_backbone: Optional[str] = None,
) -> Path:
    if not paths:
        raise ValueError("No FASTA inputs were provided.")

    if explicit_backbone:
        return _resolve_explicit_backbone(explicit_backbone, paths)

    strategy_value = str(strategy).strip().lower()

    if strategy_value in {"first", "input_order"}:
        return paths[0]

    if strategy_value in {"largest", "biggest", "max_size", "largest_assembly"}:
        return max(
            paths,
            key=lambda path: (
                stats[path].total_bases,
                stats[path].sequence_count,
                path.name.lower(),
            ),
        )

    raise ValueError(
        f"Unsupported backbone_strategy '{strategy}'. "
        "Allowed values are: largest, first."
    )


def _select_assemblies(
    inputs: Sequence[Path],
    stats: Dict[Path, AssemblyStats],
    backbone: Path,
    mode: str,
    subset_n: int,
) -> Tuple[List[Path], List[Path]]:
    if mode == "full" or len(inputs) <= subset_n:
        return list(inputs), []

    others = [path for path in inputs if path != backbone]

    ranked = sorted(
        others,
        key=lambda path: (
            -stats[path].total_bases,
            -stats[path].sequence_count,
            path.name.lower(),
        ),
    )

    selected = [backbone] + ranked[: subset_n - 1]
    selected_set = set(selected)
    skipped = [path for path in inputs if path not in selected_set]

    return selected, skipped


def _format_command(cmd: Sequence[str]) -> str:
    return shlex.join([str(value) for value in cmd])


def _tail_text(path: Path, n_lines: int = 80) -> str:
    if not path.exists():
        return ""

    try:
        lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    except OSError:
        return ""

    return "\n".join(lines[-n_lines:])


def _rc_human(return_code: int) -> str:
    if return_code == 0:
        return "0 (success)"

    if return_code < 0:
        return f"{return_code} (terminated by signal {abs(return_code)})"

    return f"{return_code} (non-zero exit code)"


def _likely_oom(return_code: int, log_tail: str) -> bool:
    if return_code in {-9, 137}:
        return True

    text = (log_tail or "").lower()

    indicators = (
        "out of memory",
        "oom",
        "killed process",
        "cannot allocate memory",
        "std::bad_alloc",
    )

    return any(indicator in text for indicator in indicators)


def _temporary_output_path(final_path: Path) -> Path:
    return final_path.with_name(
        f".{final_path.name}.tmp.{os.getpid()}.{time.time_ns()}"
    )


def _safe_remove(path: Path) -> None:
    try:
        path.unlink(missing_ok=True)
    except OSError:
        pass


def _run_cmd_capture(
    cmd: Sequence[str],
    log_file: Path,
    stdout_to_file: Path,
    cwd: Optional[Path] = None,
    logger: Optional[Callable[[str], None]] = None,
    use_time_v: bool = True,
) -> None:
    command = [str(value) for value in cmd]

    if not command:
        raise ValueError("Cannot execute an empty command.")

    log_file.parent.mkdir(parents=True, exist_ok=True)
    stdout_to_file.parent.mkdir(parents=True, exist_ok=True)

    temporary_output = _temporary_output_path(stdout_to_file)
    _safe_remove(temporary_output)

    actual_command = list(command)

    time_binary = Path("/usr/bin/time")

    if use_time_v and time_binary.exists() and os.access(time_binary, os.X_OK):
        actual_command = [str(time_binary), "-v", *command]

    start_timestamp = time.strftime("%Y-%m-%d %H:%M:%S")

    _log(logger, f"[PAN] RUN: {_format_command(command)}")
    _log(logger, f"[PAN] Output: {stdout_to_file}")
    _log(logger, f"[PAN] Log: {log_file}")

    try:
        with log_file.open("a", encoding="utf-8") as log_handle, temporary_output.open("wb") as output_handle:
            log_handle.write("\n" + "=" * 110 + "\n")
            log_handle.write(f"START: {start_timestamp}\n")
            log_handle.write(f"CWD: {str(cwd) if cwd else '<none>'}\n")
            log_handle.write(f"CMD: {_format_command(command)}\n")
            if actual_command != command:
                log_handle.write(f"EXEC: {_format_command(actual_command)}\n")
            log_handle.write("-" * 110 + "\n")
            log_handle.flush()

            try:
                proc = subprocess.run(
                    actual_command,
                    cwd=str(cwd) if cwd else None,
                    stdout=output_handle,
                    stderr=log_handle,
                )
            except OSError as exc:
                _safe_remove(temporary_output)
                raise PangenomeBuildError(
                    f"Failed to execute command: {_format_command(command)}\n{exc}"
                ) from exc

            end_timestamp = time.strftime("%Y-%m-%d %H:%M:%S")

            log_handle.write("-" * 110 + "\n")
            log_handle.write(f"END: {end_timestamp}\n")
            log_handle.write(f"EXIT_CODE: {proc.returncode}\n")
            log_handle.write(f"EXIT_HUMAN: {_rc_human(proc.returncode)}\n")
            log_handle.flush()

    except Exception:
        _safe_remove(temporary_output)
        raise

    _log(logger, f"[PAN] EXIT: {_rc_human(proc.returncode)}")

    if proc.returncode != 0:
        _safe_remove(temporary_output)

        tail = _tail_text(log_file, n_lines=80)

        if tail:
            _log(logger, "[PAN] --- command log tail ---")
            for line in tail.splitlines():
                _log(logger, line)
            _log(logger, "[PAN] --- end command log tail ---")

        if _likely_oom(proc.returncode, tail):
            _log(
                logger,
                "[PAN][OOM] The command appears to have been terminated because of insufficient memory. "
                "Reduce concurrent resource use or allocate more RAM/swap. Thread count alone does not "
                "guarantee proportional memory reduction for all graph-building operations.",
            )

        raise PangenomeBuildError(
            f"Command failed with {_rc_human(proc.returncode)}:\n"
            f"{_format_command(command)}\n"
            f"See log: {log_file}"
        )

    if not temporary_output.exists():
        raise PangenomeBuildError(
            f"Command completed without creating the expected output: {stdout_to_file}"
        )

    if temporary_output.stat().st_size <= 0:
        _safe_remove(temporary_output)
        raise PangenomeBuildError(
            f"Command completed but produced an empty output: {stdout_to_file}"
        )

    os.replace(temporary_output, stdout_to_file)

    _log(
        logger,
        f"[PAN] Output completed atomically: {stdout_to_file} "
        f"(size={stdout_to_file.stat().st_size:,} bytes)",
    )


def _inspect_gfa(path: Path) -> GFAStats:
    if not path.exists() or not path.is_file():
        raise PangenomeBuildError(f"GFA output was not found: {path}")

    if path.stat().st_size <= 0:
        raise PangenomeBuildError(f"GFA output is empty: {path}")

    header_records = 0
    segment_records = 0
    link_records = 0
    path_records = 0
    walk_records = 0
    known_segment_bases = 0
    segment_ids: set[str] = set()

    try:
        with path.open("r", encoding="utf-8", errors="replace") as handle:
            for line_number, raw_line in enumerate(handle, start=1):
                if not raw_line.strip():
                    continue

                fields = raw_line.rstrip("\n\r").split("\t")

                if not fields:
                    continue

                record_type = fields[0]

                if record_type == "H":
                    header_records += 1

                elif record_type == "S":
                    if len(fields) < 3:
                        raise PangenomeBuildError(
                            f"Malformed GFA segment record at {path}:{line_number}"
                        )

                    segment_id = fields[1]

                    if not segment_id:
                        raise PangenomeBuildError(
                            f"Empty GFA segment identifier at {path}:{line_number}"
                        )

                    if segment_id in segment_ids:
                        raise PangenomeBuildError(
                            f"Duplicate GFA segment identifier '{segment_id}' at {path}:{line_number}"
                        )

                    segment_ids.add(segment_id)
                    segment_records += 1

                    sequence = fields[2]

                    if sequence != "*":
                        known_segment_bases += len(sequence)
                    else:
                        for tag in fields[3:]:
                            if tag.startswith("LN:i:"):
                                try:
                                    known_segment_bases += int(tag[5:])
                                except ValueError:
                                    pass
                                break

                elif record_type == "L":
                    link_records += 1

                elif record_type == "P":
                    path_records += 1

                elif record_type == "W":
                    walk_records += 1

    except OSError as exc:
        raise PangenomeBuildError(f"Could not inspect GFA output {path}: {exc}") from exc

    if segment_records == 0:
        raise PangenomeBuildError(
            f"GFA output contains no segment records and is therefore not a usable sequence graph: {path}"
        )

    return GFAStats(
        header_records=header_records,
        segment_records=segment_records,
        link_records=link_records,
        path_records=path_records,
        walk_records=walk_records,
        known_segment_bases=known_segment_bases,
    )


def _write_manifest(
    manifest_path: Path,
    selected: Sequence[Path],
    skipped: Sequence[Path],
    backbone: Path,
    stats: Dict[Path, AssemblyStats],
) -> None:
    temporary = _temporary_output_path(manifest_path)

    try:
        with temporary.open("w", encoding="utf-8") as handle:
            handle.write(
                "sample_id\trole\tselected\tsequence_count\ttotal_bases\tfile_size_bytes\tassembly_path\n"
            )

            selected_set = set(selected)

            ordered_paths = list(selected) + [path for path in skipped if path not in selected_set]

            for path in ordered_paths:
                assembly = stats[path]

                if path == backbone:
                    role = "backbone"
                elif path in selected_set:
                    role = "query_assembly"
                else:
                    role = "skipped"

                handle.write(
                    f"{assembly.sample_id}\t"
                    f"{role}\t"
                    f"{1 if path in selected_set else 0}\t"
                    f"{assembly.sequence_count}\t"
                    f"{assembly.total_bases}\t"
                    f"{assembly.file_size_bytes}\t"
                    f"{path}\n"
                )

        os.replace(temporary, manifest_path)

    except Exception:
        _safe_remove(temporary)
        raise


def _gzip_file_atomic(source: Path, destination: Path) -> None:
    if not source.exists() or source.stat().st_size <= 0:
        raise PangenomeBuildError(f"Cannot gzip missing or empty VG file: {source}")

    temporary = _temporary_output_path(destination)

    try:
        with source.open("rb") as input_handle, gzip.open(temporary, "wb", compresslevel=6) as output_handle:
            shutil.copyfileobj(input_handle, output_handle, length=1024 * 1024)

        if not temporary.exists() or temporary.stat().st_size <= 0:
            raise PangenomeBuildError(f"Compression produced an empty file: {destination}")

        os.replace(temporary, destination)

    except Exception:
        _safe_remove(temporary)
        raise


def _write_report(
    report_path: Path,
    assemblies_input: Union[str, Sequence[str]],
    output_dir: Path,
    mode: str,
    subset_n: int,
    threads: int,
    minigraph_preset: str,
    backbone_strategy: str,
    backbone: Path,
    selected: Sequence[Path],
    skipped: Sequence[Path],
    stats: Dict[Path, AssemblyStats],
    gfa_path: Path,
    vg_path: Optional[Path],
    vg_gz_path: Optional[Path],
    gfa_stats: GFAStats,
    manifest_path: Path,
    log_path: Path,
    minigraph_path: str,
    minigraph_version: str,
    vg_tool_path: str,
    vg_version: str,
    elapsed_seconds: float,
) -> None:
    temporary = _temporary_output_path(report_path)

    selected_sequences = sum(stats[path].sequence_count for path in selected)
    selected_bases = sum(stats[path].total_bases for path in selected)

    try:
        with temporary.open("w", encoding="utf-8") as handle:
            handle.write("PlantOmicsGWAS - Assembly-based Pangenome Graph Build Report\n")
            handle.write("=" * 72 + "\n")
            handle.write("\n")

            handle.write("BUILD SCOPE\n")
            handle.write("-----------\n")
            handle.write("This module constructs an assembly-based sequence graph from multiple genome assemblies.\n")
            handle.write("It does NOT perform graph read mapping, graph genotyping, variant calling, or association testing.\n")
            handle.write("The GFA/VG graph therefore must not be interpreted by itself as an association-ready genotype matrix.\n")
            handle.write("\n")

            handle.write("INPUTS\n")
            handle.write("------\n")
            handle.write(f"Assemblies input: {assemblies_input}\n")
            handle.write(f"Assemblies discovered: {len(stats)}\n")
            handle.write(f"Assemblies selected: {len(selected)}\n")
            handle.write(f"Assemblies skipped: {len(skipped)}\n")
            handle.write(f"Selected FASTA sequences: {selected_sequences}\n")
            handle.write(f"Selected assembly bases: {selected_bases}\n")
            handle.write(f"Manifest: {manifest_path}\n")
            handle.write("\n")

            handle.write("GRAPH BUILD PARAMETERS\n")
            handle.write("----------------------\n")
            handle.write(f"Mode: {mode}\n")
            handle.write(f"Fast-mode subset_n: {subset_n}\n")
            handle.write(f"Threads: {threads}\n")
            handle.write(f"Minigraph preset: {minigraph_preset}\n")
            handle.write(f"Backbone strategy: {backbone_strategy}\n")
            handle.write(f"Backbone assembly: {backbone}\n")
            handle.write(f"Backbone sample ID: {stats[backbone].sample_id}\n")

            if mode == "fast" and skipped:
                handle.write(
                    "Fast-mode selection rule: the backbone is retained and the remaining assemblies are ranked "
                    "by total assembled sequence length. This is a computational subset heuristic, not a "
                    "diversity-aware biological sampling strategy.\n"
                )

            handle.write("\n")

            handle.write("SOFTWARE\n")
            handle.write("--------\n")
            handle.write(f"Minigraph executable: {minigraph_path}\n")
            handle.write(f"Minigraph version: {minigraph_version}\n")
            handle.write(f"VG executable: {vg_tool_path}\n")
            handle.write(f"VG version: {vg_version}\n")
            handle.write("\n")

            handle.write("GRAPH OUTPUTS\n")
            handle.write("-------------\n")
            handle.write(f"GFA: {gfa_path}\n")
            handle.write(f"GFA size bytes: {gfa_path.stat().st_size if gfa_path.exists() else 0}\n")
            handle.write(f"GFA segment records: {gfa_stats.segment_records}\n")
            handle.write(f"GFA link records: {gfa_stats.link_records}\n")
            handle.write(f"GFA path records: {gfa_stats.path_records}\n")
            handle.write(f"GFA walk records: {gfa_stats.walk_records}\n")
            handle.write(f"GFA known segment bases: {gfa_stats.known_segment_bases}\n")

            if vg_path is not None:
                handle.write(f"VG: {vg_path}\n")
                handle.write(f"VG size bytes: {vg_path.stat().st_size if vg_path.exists() else 0}\n")

            if vg_gz_path is not None:
                handle.write(f"VG.GZ: {vg_gz_path}\n")
                handle.write(f"VG.GZ size bytes: {vg_gz_path.stat().st_size if vg_gz_path.exists() else 0}\n")

            handle.write(f"Log: {log_path}\n")
            handle.write("\n")

            handle.write("RUNTIME\n")
            handle.write("-------\n")
            handle.write(f"Elapsed seconds: {elapsed_seconds:.3f}\n")

        os.replace(temporary, report_path)

    except Exception:
        _safe_remove(temporary)
        raise


def build_pangenome_graph(
    assemblies_input: Union[str, List[str]],
    output_dir: str,
    mode: str = "full",
    subset_n: int = 25,
    threads: int = 8,
    minigraph_preset: str = "ggs",
    backbone_strategy: str = "largest",
    logger: Optional[Callable[[str], None]] = None,
    vg_gzip_only: bool = False,
    backbone: Optional[str] = None,
) -> PangenomeBuildResult:
    """
    Construct an assembly-based pangenome sequence graph.

    Scientific scope
    ----------------
    This function integrates multiple assembled genomes using Minigraph and
    converts the resulting GFA graph to VG format.

    The function performs graph construction only. It does not perform graph
    indexing for read mapping, sample-level graph genotyping, graph-based
    variant calling, genotype matrix construction, PAV construction, or GWAS.

    Parameters
    ----------
    assemblies_input
        Directory containing assembly FASTA files, one FASTA path, or an
        explicit list of FASTA paths. At least two distinct assemblies are
        required.

    output_dir
        Directory in which graph outputs, manifest, report, and logs are stored.

    mode
        "full" uses all assemblies.
        "fast" retains the selected backbone and up to subset_n total assemblies.
        Fast-mode selection ranks non-backbone assemblies by total assembled
        sequence length. This is a computational heuristic rather than a
        diversity-aware biological selection method.

    subset_n
        Maximum number of assemblies used in fast mode. Must be at least two.

    threads
        Number of threads passed to Minigraph.

    minigraph_preset
        Minigraph graph-construction preset. Default: "ggs".

    backbone_strategy
        "largest" selects the assembly containing the greatest number of FASTA
        sequence bases. "first" selects the first supplied assembly.

    logger
        Optional logging callback.

    vg_gzip_only
        If True, the VG output is gzip-compressed after successful conversion
        and the uncompressed VG file is removed.

    backbone
        Optional explicit backbone FASTA path. If supplied, it overrides
        backbone_strategy and must be one of the supplied assemblies.

    Returns
    -------
    PangenomeBuildResult
        Paths, graph statistics, provenance information, software versions,
        selected assemblies, and runtime metadata.
    """

    start_time = time.time()

    validated_mode = _validate_mode(mode)
    validated_threads = _validate_positive_int(threads, "threads", minimum=1)
    validated_subset_n = _validate_positive_int(subset_n, "subset_n", minimum=2)
    validated_preset = _validate_minigraph_preset(minigraph_preset)

    output_path = Path(output_dir).expanduser().resolve()
    output_path.mkdir(parents=True, exist_ok=True)

    if not output_path.is_dir():
        raise PangenomeBuildError(f"Output path is not a directory: {output_path}")

    minigraph_path = _require_tool("minigraph")
    vg_path = _require_tool("vg")

    minigraph_version = _tool_version(minigraph_path, "minigraph")
    vg_version = _tool_version(vg_path, "vg")

    log_path = output_path / "pangenome_graph.log"
    report_path = output_path / "pangenome_graph_report.txt"
    manifest_path = output_path / "pangenome_assemblies.tsv"
    gfa_path = output_path / "pangenome.gfa"
    raw_vg_path = output_path / "pangenome.vg"
    compressed_vg_path = output_path / "pangenome.vg.gz"

    log_path.write_text("", encoding="utf-8")

    _log(logger, "[PAN] Assembly-based pangenome graph construction started.")
    _log(logger, f"[PAN] Minigraph: {minigraph_path}")
    _log(logger, f"[PAN] Minigraph version: {minigraph_version}")
    _log(logger, f"[PAN] VG: {vg_path}")
    _log(logger, f"[PAN] VG version: {vg_version}")
    _log(logger, f"[PAN] Output directory: {output_path}")
    _log(logger, f"[PAN] Mode: {validated_mode}")
    _log(logger, f"[PAN] Threads: {validated_threads}")
    _log(logger, f"[PAN] Minigraph preset: {validated_preset}")

    inputs = _resolve_assemblies_input(assemblies_input)

    _log(logger, f"[PAN] Distinct assembly FASTA files discovered: {len(inputs)}")

    assembly_stats = _inspect_assemblies(inputs, logger)

    selected_backbone = _pick_backbone(
        paths=inputs,
        stats=assembly_stats,
        strategy=backbone_strategy,
        explicit_backbone=backbone,
    )

    selected, skipped = _select_assemblies(
        inputs=inputs,
        stats=assembly_stats,
        backbone=selected_backbone,
        mode=validated_mode,
        subset_n=validated_subset_n,
    )

    if len(selected) < 2:
        raise PangenomeBuildError(
            "Pangenome graph construction requires at least two selected assemblies."
        )

    query_assemblies = [path for path in selected if path != selected_backbone]

    if not query_assemblies:
        raise PangenomeBuildError(
            "No non-backbone query assemblies remain after assembly selection."
        )

    _log(
        logger,
        f"[PAN] Backbone: {selected_backbone} "
        f"(sample={assembly_stats[selected_backbone].sample_id}, "
        f"bases={assembly_stats[selected_backbone].total_bases:,})",
    )

    _log(logger, f"[PAN] Query assemblies: {len(query_assemblies)}")
    _log(logger, f"[PAN] Skipped assemblies: {len(skipped)}")

    if validated_mode == "fast" and skipped:
        _log(
            logger,
            "[PAN] FAST mode uses assembly span for computational subsetting. "
            "This is not a diversity-aware biological sampling procedure.",
        )

    _write_manifest(
        manifest_path=manifest_path,
        selected=selected,
        skipped=skipped,
        backbone=selected_backbone,
        stats=assembly_stats,
    )

    minigraph_cmd = [
        minigraph_path,
        "-c",
        "-x",
        validated_preset,
        "-t",
        str(validated_threads),
        str(selected_backbone),
        *[str(path) for path in query_assemblies],
    ]

    _log(logger, f"[PAN] Step 1/2: Minigraph assembly integration -> {gfa_path}")

    _run_cmd_capture(
        cmd=minigraph_cmd,
        log_file=log_path,
        stdout_to_file=gfa_path,
        logger=logger,
        use_time_v=True,
    )

    gfa_stats = _inspect_gfa(gfa_path)

    _log(
        logger,
        f"[PAN] GFA validation passed: "
        f"segments={gfa_stats.segment_records:,}, "
        f"links={gfa_stats.link_records:,}, "
        f"paths={gfa_stats.path_records:,}, "
        f"walks={gfa_stats.walk_records:,}, "
        f"known_segment_bases={gfa_stats.known_segment_bases:,}",
    )

    vg_cmd = [
        vg_path,
        "convert",
        "-g",
        "-p",
        str(gfa_path),
    ]

    _log(logger, f"[PAN] Step 2/2: VG conversion -> {raw_vg_path}")

    _run_cmd_capture(
        cmd=vg_cmd,
        log_file=log_path,
        stdout_to_file=raw_vg_path,
        logger=logger,
        use_time_v=True,
    )

    if not raw_vg_path.exists() or not raw_vg_path.is_file() or raw_vg_path.stat().st_size <= 0:
        raise PangenomeBuildError(
            f"VG conversion completed without a valid non-empty VG output: {raw_vg_path}"
        )

    final_vg_path: Path
    result_vg_gz: Optional[str] = None

    if vg_gzip_only:
        _log(logger, f"[PAN] Compressing VG atomically -> {compressed_vg_path}")

        _gzip_file_atomic(
            source=raw_vg_path,
            destination=compressed_vg_path,
        )

        if not compressed_vg_path.exists() or compressed_vg_path.stat().st_size <= 0:
            raise PangenomeBuildError(
                f"Compressed VG output is missing or empty: {compressed_vg_path}"
            )

        try:
            raw_vg_path.unlink()
        except OSError as exc:
            raise PangenomeBuildError(
                f"Compressed VG was produced but the uncompressed VG could not be removed: {raw_vg_path}"
            ) from exc

        final_vg_path = compressed_vg_path
        result_vg_gz = str(compressed_vg_path)

    else:
        _safe_remove(compressed_vg_path)
        final_vg_path = raw_vg_path

    elapsed_seconds = time.time() - start_time

    selected_sequences = sum(assembly_stats[path].sequence_count for path in selected)
    selected_bases = sum(assembly_stats[path].total_bases for path in selected)

    _write_report(
        report_path=report_path,
        assemblies_input=assemblies_input,
        output_dir=output_path,
        mode=validated_mode,
        subset_n=validated_subset_n,
        threads=validated_threads,
        minigraph_preset=validated_preset,
        backbone_strategy="explicit" if backbone else str(backbone_strategy),
        backbone=selected_backbone,
        selected=selected,
        skipped=skipped,
        stats=assembly_stats,
        gfa_path=gfa_path,
        vg_path=None if vg_gzip_only else raw_vg_path,
        vg_gz_path=compressed_vg_path if vg_gzip_only else None,
        gfa_stats=gfa_stats,
        manifest_path=manifest_path,
        log_path=log_path,
        minigraph_path=minigraph_path,
        minigraph_version=minigraph_version,
        vg_tool_path=vg_path,
        vg_version=vg_version,
        elapsed_seconds=elapsed_seconds,
    )

    _log(logger, f"[PAN] Pangenome graph construction completed in {elapsed_seconds:.2f} seconds.")
    _log(logger, f"[PAN] GFA: {gfa_path}")
    _log(logger, f"[PAN] VG: {final_vg_path}")
    _log(logger, f"[PAN] Manifest: {manifest_path}")
    _log(logger, f"[PAN] Report: {report_path}")

    return PangenomeBuildResult(
        pangenome_gfa=str(gfa_path),
        pangenome_vg=str(final_vg_path),
        pangenome_vg_gz=result_vg_gz,
        pangenome_fasta=None,
        report_txt=str(report_path),
        log_txt=str(log_path),
        manifest_tsv=str(manifest_path),
        backbone=str(selected_backbone),
        backbone_sample_id=assembly_stats[selected_backbone].sample_id,
        inputs_used=[str(path) for path in selected],
        renamed_inputs=[],
        included_files=[str(path) for path in selected],
        skipped_files=[str(path) for path in skipped],
        total_sequences_written=selected_sequences,
        total_bases_written=selected_bases,
        total_sequences_included=selected_sequences,
        total_bases_included=selected_bases,
        gfa_segments=gfa_stats.segment_records,
        gfa_links=gfa_stats.link_records,
        gfa_paths=gfa_stats.path_records,
        gfa_walks=gfa_stats.walk_records,
        gfa_known_segment_bases=gfa_stats.known_segment_bases,
        minigraph_version=minigraph_version,
        vg_version=vg_version,
        elapsed_seconds=elapsed_seconds,
    )


__all__ = [
    "AssemblyStats",
    "GFAStats",
    "PangenomeBuildError",
    "PangenomeBuildResult",
    "build_pangenome_graph",
]