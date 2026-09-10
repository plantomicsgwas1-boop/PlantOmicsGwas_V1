# samtools_utils.py

from __future__ import annotations

import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, Mapping, Optional, Sequence

from plantvarfilter.core.tools import (
    ExternalToolError,
    get_tool_environment,
    require_tool,
)


LogFn = Callable[[str], None]


class SamtoolsError(RuntimeError):
    """Exception raised for samtools-related failures."""


def _resolve_executable(
    explicit_path: Optional[str] = None,
    tools: Optional[Mapping[str, Any]] = None,
) -> str:
    """
    Resolve samtools through the centralized PlantOmicsGWAS tool policy.

    Resolution order:
      1) explicit executable passed directly
      2) config["tools"]
      3) system PATH
      4) supported bundled executable
    """
    tool_config: Optional[Mapping[str, Any]] = tools

    if explicit_path is not None and str(explicit_path).strip():
        tool_config = {
            "samtools": str(explicit_path).strip(),
        }

    try:
        return require_tool(
            "samtools",
            tools=tool_config,
        )
    except ExternalToolError as exc:
        raise SamtoolsError(str(exc)) from exc


def _emit(
    log: Optional[LogFn],
    message: str,
) -> None:
    if log is None:
        return

    try:
        log(message)
    except Exception:
        pass


def _run(
    cmd: Sequence[str],
    log: Optional[LogFn] = None,
    cwd: Optional[str] = None,
) -> str:
    """
    Run a command safely and return combined stdout/stderr text.

    Any non-zero return code is treated as failure.
    """
    command = [str(item) for item in cmd]

    if not command:
        raise SamtoolsError(
            "Cannot execute an empty command."
        )

    _emit(
        log,
        "[CMD] " + " ".join(command),
    )

    try:
        proc = subprocess.run(
            command,
            cwd=cwd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=get_tool_environment(command[0]),
            check=False,
            shell=False,
        )
    except OSError as exc:
        raise SamtoolsError(
            f"Could not execute command:\n"
            f"{' '.join(command)}\n"
            f"{exc}"
        ) from exc

    output = proc.stdout or ""

    if output.strip():
        for line in output.strip().splitlines():
            _emit(
                log,
                line,
            )

    if proc.returncode != 0:
        raise SamtoolsError(
            f"Command failed with exit code {proc.returncode}:\n"
            f"{' '.join(command)}\n"
            f"{output.strip()}"
        )

    return output


def _run_to_file(
    cmd: Sequence[str],
    out_path: str,
    log: Optional[LogFn] = None,
    cwd: Optional[str] = None,
) -> None:
    """
    Run a command and write stdout atomically to a text file.
    """
    command = [str(item) for item in cmd]

    if not command:
        raise SamtoolsError(
            "Cannot execute an empty command."
        )

    output_path = Path(out_path).expanduser().resolve()
    output_path.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    tmp_path = Path(
        str(output_path) + ".tmp"
    )

    _emit(
        log,
        "[CMD] "
        + " ".join(command)
        + f" > {output_path}",
    )

    try:
        with open(
            tmp_path,
            "w",
            encoding="utf-8",
            newline="",
        ) as handle:
            proc = subprocess.run(
                command,
                cwd=cwd,
                stdout=handle,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(command[0]),
                check=False,
                shell=False,
            )

        stderr = proc.stderr or ""

        if stderr.strip():
            for line in stderr.strip().splitlines():
                _emit(
                    log,
                    line,
                )

        if proc.returncode != 0:
            raise SamtoolsError(
                f"Command failed with exit code {proc.returncode}:\n"
                f"{' '.join(command)}\n"
                f"{stderr.strip()}"
            )

        os.replace(
            tmp_path,
            output_path,
        )

    finally:
        if tmp_path.exists():
            try:
                tmp_path.unlink()
            except OSError:
                pass


@dataclass
class PreprocessOutputs:
    final_bam: str
    bai: Optional[str]
    stats_files: Dict[str, str]


class Samtools:
    """
    High-level wrapper around samtools.

    Supports BAM/SAM/CRAM preprocessing, duplicate marking,
    indexing and common QC/statistics commands.
    """

    def __init__(
        self,
        exe: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.exe = _resolve_executable(
            explicit_path=exe,
            tools=tools,
        )

    # ------------------------------------------------------------------
    # Binary / version
    # ------------------------------------------------------------------

    def version(self) -> str:
        """
        Return the first line of ``samtools --version`` output.
        """
        try:
            output = _run(
                [
                    self.exe,
                    "--version",
                ]
            )
        except SamtoolsError as exc:
            return f"samtools (unknown): {exc}"

        lines = [
            line.strip()
            for line in output.splitlines()
            if line.strip()
        ]

        if not lines:
            return "samtools (unknown)"

        return lines[0]

    # ------------------------------------------------------------------
    # Basic operations
    # ------------------------------------------------------------------

    def sort_name(
        self,
        in_bam: str,
        out_bam: str,
        threads: int = 4,
        log: Optional[LogFn] = None,
    ) -> None:
        threads = self._validate_threads(
            threads
        )

        self._validate_input_file(
            in_bam,
            "Input BAM",
        )

        self._prepare_output_parent(
            out_bam
        )

        _run(
            [
                self.exe,
                "sort",
                "-n",
                "-@",
                str(threads),
                "-o",
                out_bam,
                in_bam,
            ],
            log=log,
        )

        self._validate_output_file(
            out_bam,
            "Name-sorted BAM",
        )

    def sort_coord(
        self,
        in_bam: str,
        out_bam: str,
        threads: int = 4,
        tmpdir: Optional[str] = None,
        log: Optional[LogFn] = None,
    ) -> None:
        threads = self._validate_threads(
            threads
        )

        self._validate_input_file(
            in_bam,
            "Input BAM",
        )

        self._prepare_output_parent(
            out_bam
        )

        args = [
            self.exe,
            "sort",
            "-@",
            str(threads),
        ]

        if tmpdir:
            tmp_directory = Path(
                tmpdir
            ).expanduser().resolve()

            tmp_directory.mkdir(
                parents=True,
                exist_ok=True,
            )

            args += [
                "-T",
                str(
                    tmp_directory
                    / "samtools_sort_tmp"
                ),
            ]

        args += [
            "-o",
            out_bam,
            in_bam,
        ]

        _run(
            args,
            log=log,
        )

        self._validate_output_file(
            out_bam,
            "Coordinate-sorted BAM",
        )

    def fixmate(
        self,
        in_bam_namesorted: str,
        out_bam: str,
        add_ms_tag: bool = True,
        log: Optional[LogFn] = None,
    ) -> None:
        self._validate_input_file(
            in_bam_namesorted,
            "Name-sorted BAM",
        )

        self._prepare_output_parent(
            out_bam
        )

        args = [
            self.exe,
            "fixmate",
        ]

        if add_ms_tag:
            args.append(
                "-m"
            )

        args += [
            in_bam_namesorted,
            out_bam,
        ]

        _run(
            args,
            log=log,
        )

        self._validate_output_file(
            out_bam,
            "Fixmate BAM",
        )

    def markdup(
        self,
        in_bam_coordsorted: str,
        out_bam: str,
        threads: int = 4,
        remove_dups: bool = False,
        stats_file: Optional[str] = None,
        log: Optional[LogFn] = None,
    ) -> None:
        threads = self._validate_threads(
            threads
        )

        self._validate_input_file(
            in_bam_coordsorted,
            "Coordinate-sorted BAM",
        )

        self._prepare_output_parent(
            out_bam
        )

        args = [
            self.exe,
            "markdup",
            "-@",
            str(threads),
        ]

        if remove_dups:
            args.append(
                "-r"
            )

        if stats_file:
            self._prepare_output_parent(
                stats_file
            )

            args += [
                "-f",
                stats_file,
            ]

        args += [
            in_bam_coordsorted,
            out_bam,
        ]

        _run(
            args,
            log=log,
        )

        self._validate_output_file(
            out_bam,
            "Duplicate-marked BAM",
        )

    def index(
        self,
        bam: str,
        threads: int = 2,
        log: Optional[LogFn] = None,
    ) -> str:
        threads = self._validate_threads(
            threads
        )

        bam = self._validate_input_file(
            bam,
            "BAM",
        )

        _run(
            [
                self.exe,
                "index",
                "-@",
                str(threads),
                bam,
            ],
            log=log,
        )

        candidates = [
            bam + ".bai",
            os.path.splitext(bam)[0] + ".bai",
        ]

        for candidate in candidates:
            if (
                os.path.isfile(candidate)
                and os.path.getsize(candidate) > 0
            ):
                return candidate

        raise SamtoolsError(
            "samtools index completed successfully but no BAM index "
            f"was found for: {bam}"
        )

    # ------------------------------------------------------------------
    # QC helpers
    # ------------------------------------------------------------------

    def flagstat(
        self,
        bam: str,
        out_txt: str,
        log: Optional[LogFn] = None,
    ) -> None:
        bam = self._validate_input_file(
            bam,
            "BAM",
        )

        _run_to_file(
            [
                self.exe,
                "flagstat",
                bam,
            ],
            out_txt,
            log=log,
        )

        self._validate_output_file(
            out_txt,
            "flagstat output",
            allow_empty=True,
        )

    def stats(
        self,
        bam: str,
        out_txt: str,
        log: Optional[LogFn] = None,
    ) -> None:
        bam = self._validate_input_file(
            bam,
            "BAM",
        )

        _run_to_file(
            [
                self.exe,
                "stats",
                bam,
            ],
            out_txt,
            log=log,
        )

        self._validate_output_file(
            out_txt,
            "samtools stats output",
            allow_empty=True,
        )

    def idxstats(
        self,
        bam: str,
        out_txt: str,
        log: Optional[LogFn] = None,
    ) -> None:
        bam = self._validate_input_file(
            bam,
            "BAM",
        )

        _run_to_file(
            [
                self.exe,
                "idxstats",
                bam,
            ],
            out_txt,
            log=log,
        )

        self._validate_output_file(
            out_txt,
            "samtools idxstats output",
            allow_empty=True,
        )

    def depth_all(
        self,
        bam: str,
        out_txt: str,
        max_depth: Optional[int] = None,
        log: Optional[LogFn] = None,
    ) -> None:
        bam = self._validate_input_file(
            bam,
            "BAM",
        )

        args = [
            self.exe,
            "depth",
            "-a",
        ]

        if max_depth is not None:
            max_depth = int(
                max_depth
            )

            if max_depth < 0:
                raise SamtoolsError(
                    "max_depth must be >= 0."
                )

            args += [
                "-d",
                str(max_depth),
            ]

        args.append(
            bam
        )

        _run_to_file(
            args,
            out_txt,
            log=log,
        )

        self._validate_output_file(
            out_txt,
            "samtools depth output",
            allow_empty=True,
        )

    # ------------------------------------------------------------------
    # Validation helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _validate_threads(
        threads: int,
    ) -> int:
        try:
            threads = int(
                threads
            )
        except (TypeError, ValueError) as exc:
            raise SamtoolsError(
                "threads must be an integer."
            ) from exc

        if threads < 1:
            raise SamtoolsError(
                "threads must be >= 1."
            )

        return threads

    @staticmethod
    def _validate_input_file(
        path: str,
        description: str,
    ) -> str:
        resolved = Path(
            path
        ).expanduser().resolve()

        if not resolved.is_file():
            raise SamtoolsError(
                f"{description} not found: {resolved}"
            )

        if resolved.stat().st_size == 0:
            raise SamtoolsError(
                f"{description} is empty: {resolved}"
            )

        return str(
            resolved
        )

    @staticmethod
    def _prepare_output_parent(
        path: str,
    ) -> None:
        output = Path(
            path
        ).expanduser().resolve()

        output.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

    @staticmethod
    def _validate_output_file(
        path: str,
        description: str,
        allow_empty: bool = False,
    ) -> str:
        resolved = Path(
            path
        ).expanduser().resolve()

        if not resolved.is_file():
            raise SamtoolsError(
                f"{description} was not created: {resolved}"
            )

        if (
            not allow_empty
            and resolved.stat().st_size == 0
        ):
            raise SamtoolsError(
                f"{description} is empty: {resolved}"
            )

        return str(
            resolved
        )

    # ------------------------------------------------------------------
    # High-level preprocessing pipeline
    # ------------------------------------------------------------------

    def preprocess(
        self,
        input_path: str,
        out_prefix: Optional[str] = None,
        threads: int = 4,
        remove_dups: bool = False,
        compute_stats: bool = True,
        log: Optional[LogFn] = None,
        keep_temps: bool = False,
    ) -> PreprocessOutputs:
        """
        Pipeline:

          0) SAM/CRAM -> BAM if required
          1) name sort
          2) fixmate -m
          3) coordinate sort
          4) markdup [-r]
          5) index
          6) optional flagstat/stats/idxstats/depth
        """
        threads = self._validate_threads(
            threads
        )

        input_path = self._validate_input_file(
            input_path,
            "Input alignment file",
        )

        input_file = Path(
            input_path
        )

        workdir = input_file.parent

        stem = input_file.name

        lower_name = stem.lower()

        if lower_name.endswith(".bam"):
            stem = stem[:-4]
        elif lower_name.endswith(".sam"):
            stem = stem[:-4]
        elif lower_name.endswith(".cram"):
            stem = stem[:-5]
        else:
            raise SamtoolsError(
                f"Unsupported input extension: {input_file.suffix}"
            )

        if out_prefix is None or not str(out_prefix).strip():
            base_path = workdir / f"{stem}.sm"

        else:
            requested_prefix = Path(
                str(out_prefix)
            ).expanduser()

            if requested_prefix.is_absolute():
                base_path = requested_prefix.resolve()
            else:
                base_path = (
                    workdir
                    / requested_prefix
                ).resolve()

        base_path.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        base = str(
            base_path
        )

        tmpdir = tempfile.mkdtemp(
            prefix="samtools_",
            dir=str(base_path.parent),
        )

        temporary_files = []

        try:
            # ----------------------------------------------------------
            # STEP 0
            # Ensure BAM input
            # ----------------------------------------------------------

            ext = input_file.suffix.lower()

            start_bam = base + ".start.bam"

            if ext == ".bam":
                if (
                    os.path.realpath(input_path)
                    != os.path.realpath(start_bam)
                ):
                    shutil.copyfile(
                        input_path,
                        start_bam,
                    )
                else:
                    raise SamtoolsError(
                        "Intermediate BAM path would overwrite the input BAM."
                    )

            elif ext == ".sam":
                _run(
                    [
                        self.exe,
                        "view",
                        "-b",
                        "-o",
                        start_bam,
                        input_path,
                    ],
                    log=log,
                )

            elif ext == ".cram":
                _run(
                    [
                        self.exe,
                        "view",
                        "-b",
                        "-o",
                        start_bam,
                        input_path,
                    ],
                    log=log,
                )

            else:
                raise SamtoolsError(
                    f"Unsupported input extension: {ext}"
                )

            self._validate_output_file(
                start_bam,
                "Initial BAM",
            )

            temporary_files.append(
                start_bam
            )

            ns_bam = base + ".namesort.bam"
            fx_bam = base + ".fixmate.bam"
            cs_bam = base + ".coordsort.bam"
            dd_bam = base + ".dedup.bam"
            md_stats = base + ".markdup.txt"

            temporary_files.extend(
                [
                    ns_bam,
                    fx_bam,
                    cs_bam,
                ]
            )

            # ----------------------------------------------------------
            # STEP 1
            # Name sort
            # ----------------------------------------------------------

            self.sort_name(
                start_bam,
                ns_bam,
                threads=threads,
                log=log,
            )

            # ----------------------------------------------------------
            # STEP 2
            # Fixmate
            # ----------------------------------------------------------

            self.fixmate(
                ns_bam,
                fx_bam,
                add_ms_tag=True,
                log=log,
            )

            # ----------------------------------------------------------
            # STEP 3
            # Coordinate sort
            # ----------------------------------------------------------

            self.sort_coord(
                fx_bam,
                cs_bam,
                threads=threads,
                tmpdir=tmpdir,
                log=log,
            )

            # ----------------------------------------------------------
            # STEP 4
            # Mark/remove duplicates
            # ----------------------------------------------------------

            self.markdup(
                cs_bam,
                dd_bam,
                threads=threads,
                remove_dups=remove_dups,
                stats_file=md_stats,
                log=log,
            )

            self._validate_output_file(
                dd_bam,
                "Final duplicate-processed BAM",
            )

            # ----------------------------------------------------------
            # STEP 5
            # BAM index
            # ----------------------------------------------------------

            bai = self.index(
                dd_bam,
                threads=max(
                    1,
                    threads // 2,
                ),
                log=log,
            )

            # ----------------------------------------------------------
            # STEP 6
            # QC/statistics
            # ----------------------------------------------------------

            stats_files: Dict[str, str] = {}

            if (
                os.path.isfile(md_stats)
                and os.path.getsize(md_stats) > 0
            ):
                stats_files["markdup"] = md_stats

            if compute_stats:
                flagstat_path = base + ".flagstat.txt"
                stats_path = base + ".stats.txt"
                idxstats_path = base + ".idxstats.txt"
                depth_path = base + ".depth.txt"

                self.flagstat(
                    dd_bam,
                    flagstat_path,
                    log=log,
                )

                self.stats(
                    dd_bam,
                    stats_path,
                    log=log,
                )

                self.idxstats(
                    dd_bam,
                    idxstats_path,
                    log=log,
                )

                self.depth_all(
                    dd_bam,
                    depth_path,
                    log=log,
                )

                stats_files.update(
                    {
                        "flagstat": flagstat_path,
                        "stats": stats_path,
                        "idxstats": idxstats_path,
                        "depth": depth_path,
                    }
                )

            # ----------------------------------------------------------
            # Cleanup
            # ----------------------------------------------------------

            if not keep_temps:
                for temporary_path in temporary_files:
                    try:
                        if os.path.exists(
                            temporary_path
                        ):
                            os.remove(
                                temporary_path
                            )
                    except OSError:
                        pass

            return PreprocessOutputs(
                final_bam=dd_bam,
                bai=bai,
                stats_files=stats_files,
            )

        finally:
            try:
                shutil.rmtree(
                    tmpdir,
                    ignore_errors=True,
                )
            except OSError:
                pass


__all__ = [
    "Samtools",
    "SamtoolsError",
    "PreprocessOutputs",
]