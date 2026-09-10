# plantvarfilter/preanalysis/aligner.py

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple
import os
import shlex
import subprocess
import time

from plantvarfilter.core.tools import (
    ExternalToolError,
    get_tool_environment,
    require_tool,
    resolve_tool,
)


@dataclass
class AlignmentResult:
    tool: str
    sam: Optional[str]
    bam: str
    bai: str
    flagstat: str
    elapsed_sec: float
    cmdline: str


class AlignmentError(RuntimeError):
    """Raised when read alignment or alignment post-processing fails."""


class Aligner:
    SHORT_READ_PLATFORMS = {
        "illumina",
        "short",
        "short-read",
        "short_reads",
        "shortreads",
        "pe",
        "paired",
        "paired-end",
        "paired_end",
        "se",
        "single",
        "single-end",
        "single_end",
    }

    ONT_PLATFORMS = {
        "ont",
        "nanopore",
        "oxford-nanopore",
        "oxford_nanopore",
    }

    PACBIO_PLATFORMS = {
        "pb",
        "pacbio",
        "pacbio-clr",
        "pacbio_clr",
        "clr",
    }

    HIFI_PLATFORMS = {
        "hifi",
        "pacbio-hifi",
        "pacbio_hifi",
        "ccs",
    }

    def __init__(
        self,
        logger=print,
        workspace: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.log = logger
        self.workspace = Path(workspace or os.getcwd()).resolve()
        self.workspace.mkdir(parents=True, exist_ok=True)
        self._tools = tools

        self._paths: Dict[str, Optional[str]] = {
            "samtools": self._tool_path("samtools", required=True),
            "minimap2": self._tool_path("minimap2"),
            "bowtie2": self._tool_path("bowtie2"),
            "bowtie2-build": self._tool_path("bowtie2-build"),
        }

        self._samtools_bin = str(self._paths["samtools"])

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def align(
        self,
        platform: str,
        reference: str,
        reads1: str,
        reads2: Optional[str] = None,
        *,
        threads: int = 8,
        read_group: Optional[Dict[str, str]] = None,
        save_sam: bool = False,
        out_dir: Optional[str] = None,
        out_prefix: Optional[str] = None,
    ) -> AlignmentResult:
        """
        Align sequencing reads using the aligner appropriate for the platform.

        Short-read platforms use Bowtie2.
        Oxford Nanopore, PacBio CLR, and PacBio HiFi reads use Minimap2.

        Parameters
        ----------
        platform
            Sequencing platform or platform alias.
        reference
            Reference FASTA, Minimap2 .mmi index, or Bowtie2 index prefix.
        reads1
            First read file or long-read file.
        reads2
            Optional second file for paired-end short reads.
        threads
            Number of threads.
        read_group
            Optional read-group dictionary. If supplied, ID and SM are required.
        save_sam
            Preserve the SAM file instead of streaming alignment directly to
            sorted BAM.
        out_dir
            Output directory.
        out_prefix
            Output filename prefix.
        """

        platform_key = self._normalize_platform(platform)
        threads = self._validate_threads(threads)

        self._require_nonempty_file(reads1, "reads1")

        if reads2:
            self._require_nonempty_file(reads2, "reads2")

        read_group = self._validate_read_group(read_group)

        if platform_key == "ont":
            if reads2:
                raise AlignmentError(
                    "Oxford Nanopore alignment accepts one logical long-read "
                    "input in this API. Combine multiple ONT files upstream "
                    "or call minimap2() directly with multiple read files."
                )

            return self.minimap2(
                reference_mmi_or_fasta=reference,
                reads=[reads1],
                preset="map-ont",
                threads=threads,
                read_group=read_group,
                save_sam=save_sam,
                out_dir=out_dir,
                out_prefix=out_prefix,
            )

        if platform_key == "pacbio":
            if reads2:
                raise AlignmentError(
                    "PacBio CLR alignment accepts one logical long-read input "
                    "in this API. Combine multiple PacBio files upstream "
                    "or call minimap2() directly."
                )

            return self.minimap2(
                reference_mmi_or_fasta=reference,
                reads=[reads1],
                preset="map-pb",
                threads=threads,
                read_group=read_group,
                save_sam=save_sam,
                out_dir=out_dir,
                out_prefix=out_prefix,
            )

        if platform_key == "hifi":
            if reads2:
                raise AlignmentError(
                    "PacBio HiFi alignment accepts one logical long-read input "
                    "in this API. Combine multiple HiFi files upstream "
                    "or call minimap2() directly."
                )

            return self.minimap2(
                reference_mmi_or_fasta=reference,
                reads=[reads1],
                preset="map-hifi",
                threads=threads,
                read_group=read_group,
                save_sam=save_sam,
                out_dir=out_dir,
                out_prefix=out_prefix,
            )

        return self.bowtie2(
            reference_or_prefix=reference,
            reads1=reads1,
            reads2=reads2,
            threads=threads,
            read_group=read_group,
            very_sensitive=True,
            save_sam=save_sam,
            out_dir=out_dir,
            out_prefix=out_prefix,
        )

    def minimap2(
        self,
        reference_mmi_or_fasta: str,
        reads: Sequence[str],
        *,
        preset: str = "map-ont",
        threads: int = 8,
        read_group: Optional[Dict[str, str]] = None,
        save_sam: bool = False,
        mark_duplicates: bool = False,
        out_dir: Optional[str] = None,
        out_prefix: Optional[str] = None,
        extra_args: Optional[Sequence[str]] = None,
    ) -> AlignmentResult:
        """
        Align long reads with Minimap2 and produce a coordinate-sorted BAM.

        Duplicate marking is intentionally not performed in this alignment
        layer. It belongs to the downstream BAM-processing stage.
        """

        if mark_duplicates:
            raise AlignmentError(
                "Duplicate marking is not performed by the alignment module. "
                "Run duplicate processing in the downstream BAM-processing step."
            )

        minimap2_bin = self._paths["minimap2"]

        if not minimap2_bin:
            raise AlignmentError(
                "minimap2 could not be resolved. Configure it under "
                "config['tools'] or install it on PATH."
            )

        threads = self._validate_threads(threads)
        preset = self._validate_minimap2_preset(preset)
        read_group = self._validate_read_group(read_group)
        reads = self._validate_read_files(reads)

        out = self._prepare_output_dir(out_dir)

        reference_index = self._ensure_minimap2_reference(
            reference_mmi_or_fasta,
            out,
            threads=threads,
        )

        prefix = self._validate_output_prefix(
            out_prefix or "aln.minimap2"
        )

        sam_path = out / f"{prefix}.sam"
        bam_path = out / f"{prefix}.sorted.bam"
        bai_path = Path(str(bam_path) + ".bai")
        flagstat_path = out / f"{prefix}.flagstat.txt"

        rg_args: List[str] = []

        if read_group:
            rg_string = "@RG" + "".join(
                f"\\t{key}:{value}"
                for key, value in self._ordered_read_group_items(read_group)
            )

            rg_args = [
                "-R",
                rg_string,
            ]

        align_cmd: List[str] = [
            str(minimap2_bin),
            "-t",
            str(threads),
            "-ax",
            preset,
            str(reference_index),
            *reads,
            *rg_args,
        ]

        if extra_args:
            align_cmd.extend(
                str(arg)
                for arg in extra_args
            )

        t0 = time.time()

        self.log(
            f"[ALN] Minimap2 command: {self._format_command(align_cmd)}"
        )

        if save_sam:
            self._run_command_to_file(
                align_cmd,
                sam_path,
                stderr_label="minimap2",
            )

            self._sam_to_sorted_bam(
                sam_path=str(sam_path),
                bam_out=str(bam_path),
                threads=threads,
            )

            self._require_nonempty_file(
                str(sam_path),
                "Minimap2 SAM output",
            )

        else:
            self._stream_alignment_to_sorted_bam(
                align_cmd=align_cmd,
                bam_out=str(bam_path),
                threads=threads,
            )

        self._index_bam(
            str(bam_path)
        )

        self._flagstat(
            str(bam_path),
            str(flagstat_path),
        )

        self._validate_alignment_outputs(
            bam_path=bam_path,
            bai_path=bai_path,
            flagstat_path=flagstat_path,
        )

        return AlignmentResult(
            tool="minimap2",
            sam=str(sam_path) if save_sam else None,
            bam=str(bam_path),
            bai=str(bai_path),
            flagstat=str(flagstat_path),
            elapsed_sec=time.time() - t0,
            cmdline=self._format_command(align_cmd),
        )

    def bowtie2(
        self,
        reference_or_prefix: str,
        reads1: str,
        reads2: Optional[str] = None,
        *,
        threads: int = 8,
        read_group: Optional[Dict[str, str]] = None,
        very_sensitive: bool = True,
        save_sam: bool = False,
        mark_duplicates: bool = False,
        out_dir: Optional[str] = None,
        out_prefix: Optional[str] = None,
        extra_args: Optional[Sequence[str]] = None,
    ) -> AlignmentResult:
        """
        Align short reads with Bowtie2 and produce a coordinate-sorted BAM.

        ``reference_or_prefix`` may be either a FASTA file or an existing
        Bowtie2 index prefix.

        Duplicate marking is intentionally delegated to BAM processing.
        """

        if mark_duplicates:
            raise AlignmentError(
                "Duplicate marking is not performed by the alignment module. "
                "Run duplicate processing in the downstream BAM-processing step."
            )

        bowtie2_bin = self._paths["bowtie2"]

        if not bowtie2_bin:
            raise AlignmentError(
                "bowtie2 could not be resolved. Configure it under "
                "config['tools'] or install it on PATH."
            )

        threads = self._validate_threads(
            threads
        )

        self._require_nonempty_file(
            reads1,
            "Bowtie2 reads1",
        )

        if reads2:
            self._require_nonempty_file(
                reads2,
                "Bowtie2 reads2",
            )

        read_group = self._validate_read_group(
            read_group
        )

        out = self._prepare_output_dir(
            out_dir
        )

        bt2_prefix = self._ensure_bowtie2_reference(
            reference_or_prefix,
            out,
        )

        prefix = self._validate_output_prefix(
            out_prefix or "aln.bowtie2"
        )

        sam_path = out / f"{prefix}.sam"
        bam_path = out / f"{prefix}.sorted.bam"
        bai_path = Path(str(bam_path) + ".bai")
        flagstat_path = out / f"{prefix}.flagstat.txt"

        align_cmd: List[str] = [
            str(bowtie2_bin),
            "-p",
            str(threads),
            "-x",
            bt2_prefix,
        ]

        if very_sensitive:
            align_cmd.append(
                "--very-sensitive"
            )

        if read_group:
            align_cmd.extend(
                [
                    "--rg-id",
                    read_group["ID"],
                ]
            )

            for key in (
                "SM",
                "LB",
                "PL",
                "PU",
            ):
                if key in read_group:
                    align_cmd.extend(
                        [
                            "--rg",
                            f"{key}:{read_group[key]}",
                        ]
                    )

        if reads2:
            align_cmd.extend(
                [
                    "-1",
                    reads1,
                    "-2",
                    reads2,
                ]
            )

        else:
            align_cmd.extend(
                [
                    "-U",
                    reads1,
                ]
            )

        if extra_args:
            align_cmd.extend(
                str(arg)
                for arg in extra_args
            )

        t0 = time.time()

        self.log(
            f"[ALN] Bowtie2 command: {self._format_command(align_cmd)}"
        )

        if save_sam:
            sam_cmd = [
                *align_cmd,
                "-S",
                str(sam_path),
            ]

            self._run(
                sam_cmd,
                label="bowtie2",
            )

            self._require_nonempty_file(
                str(sam_path),
                "Bowtie2 SAM output",
            )

            self._sam_to_sorted_bam(
                sam_path=str(sam_path),
                bam_out=str(bam_path),
                threads=threads,
            )

        else:
            self._stream_alignment_to_sorted_bam(
                align_cmd=align_cmd,
                bam_out=str(bam_path),
                threads=threads,
            )

        self._index_bam(
            str(bam_path)
        )

        self._flagstat(
            str(bam_path),
            str(flagstat_path),
        )

        self._validate_alignment_outputs(
            bam_path=bam_path,
            bai_path=bai_path,
            flagstat_path=flagstat_path,
        )

        return AlignmentResult(
            tool="bowtie2",
            sam=str(sam_path) if save_sam else None,
            bam=str(bam_path),
            bai=str(bai_path),
            flagstat=str(flagstat_path),
            elapsed_sec=time.time() - t0,
            cmdline=self._format_command(align_cmd),
        )

    # ------------------------------------------------------------------
    # Reference / index management
    # ------------------------------------------------------------------

    def _ensure_minimap2_reference(
        self,
        reference_mmi_or_fasta: str,
        out_dir: Path,
        *,
        threads: int,
    ) -> Path:
        """
        Return a usable Minimap2 reference index.

        Existing .mmi files are reused. FASTA input is indexed with
        ``minimap2 -d``.
        """

        ref = Path(
            reference_mmi_or_fasta
        ).expanduser().resolve()

        if ref.suffix.lower() == ".mmi":
            self._require_nonempty_file(
                str(ref),
                "Minimap2 index",
            )

            return ref

        self._require_nonempty_file(
            str(ref),
            "Reference FASTA",
        )

        minimap2_bin = self._paths["minimap2"]

        if not minimap2_bin:
            raise AlignmentError(
                "minimap2 is required to build a .mmi index."
            )

        index_dir = out_dir / "indices"

        index_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        index_path = index_dir / f"{ref.stem}.mmi"

        if self._is_nonempty_file(index_path):
            return index_path

        cmd = [
            str(minimap2_bin),
            "-t",
            str(threads),
            "-d",
            str(index_path),
            str(ref),
        ]

        self.log(
            f"[ALN] Building Minimap2 index: "
            f"{self._format_command(cmd)}"
        )

        self._run(
            cmd,
            label="minimap2 index",
        )

        self._require_nonempty_file(
            str(index_path),
            "Generated Minimap2 index",
        )

        return index_path

    def _ensure_bowtie2_reference(
        self,
        reference_or_prefix: str,
        out_dir: Path,
    ) -> str:
        """
        Resolve or build a Bowtie2 index.

        If ``reference_or_prefix`` is an existing FASTA file, the index is
        built under the alignment output directory.

        Otherwise the argument is treated as an existing Bowtie2 index prefix.
        """

        candidate = Path(
            reference_or_prefix
        ).expanduser()

        if candidate.exists() and candidate.is_file():
            candidate = candidate.resolve()

            if self._looks_like_fasta(candidate):
                self._require_nonempty_file(
                    str(candidate),
                    "Reference FASTA",
                )

                bowtie2_build_bin = self._paths["bowtie2-build"]

                if not bowtie2_build_bin:
                    raise AlignmentError(
                        "bowtie2-build could not be resolved, so a Bowtie2 "
                        "index cannot be created from the supplied FASTA."
                    )

                index_dir = out_dir / "indices"

                index_dir.mkdir(
                    parents=True,
                    exist_ok=True,
                )

                prefix = index_dir / candidate.stem

                if self._bowtie2_index_exists(
                    str(prefix)
                ):
                    return str(prefix)

                cmd = [
                    str(bowtie2_build_bin),
                    str(candidate),
                    str(prefix),
                ]

                self.log(
                    f"[ALN] Building Bowtie2 index: "
                    f"{self._format_command(cmd)}"
                )

                self._run(
                    cmd,
                    label="bowtie2-build",
                )

                if not self._bowtie2_index_exists(
                    str(prefix)
                ):
                    raise AlignmentError(
                        "bowtie2-build completed without producing a complete "
                        f"index set for prefix: {prefix}"
                    )

                return str(prefix)

        prefix = str(
            candidate.resolve()
            if candidate.is_absolute()
            else Path(reference_or_prefix).expanduser()
        )

        if not self._bowtie2_index_exists(prefix):
            raise AlignmentError(
                "Bowtie2 reference input is neither a valid FASTA file nor "
                f"a complete Bowtie2 index prefix: {reference_or_prefix}"
            )

        return prefix

    def _bowtie2_index_exists(
        self,
        prefix: str,
    ) -> bool:
        small_index = [
            f"{prefix}.1.bt2",
            f"{prefix}.2.bt2",
            f"{prefix}.3.bt2",
            f"{prefix}.4.bt2",
            f"{prefix}.rev.1.bt2",
            f"{prefix}.rev.2.bt2",
        ]

        large_index = [
            f"{prefix}.1.bt2l",
            f"{prefix}.2.bt2l",
            f"{prefix}.3.bt2l",
            f"{prefix}.4.bt2l",
            f"{prefix}.rev.1.bt2l",
            f"{prefix}.rev.2.bt2l",
        ]

        return (
            self._all_nonempty_files(small_index)
            or self._all_nonempty_files(large_index)
        )

    # ------------------------------------------------------------------
    # Alignment execution
    # ------------------------------------------------------------------

    def _stream_alignment_to_sorted_bam(
        self,
        align_cmd: Sequence[str],
        bam_out: str,
        threads: int = 8,
    ) -> None:
        """
        Stream aligner SAM output directly into ``samtools sort``.

        No shell pipeline is used, so failures from both processes are checked
        explicitly.
        """

        threads = self._validate_threads(
            threads
        )

        sort_cmd = [
            self._samtools_bin,
            "sort",
            "-@",
            str(threads),
            "-o",
            bam_out,
            "-",
        ]

        self.log(
            f"[ALN] Streaming pipeline: "
            f"{self._format_command(align_cmd)} | "
            f"{self._format_command(sort_cmd)}"
        )

        try:
            align_proc = subprocess.Popen(
                list(align_cmd),
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=get_tool_environment(str(align_cmd[0])),
                shell=False,
            )
        except OSError as exc:
            raise AlignmentError(
                "Failed to start aligner command:\n"
                f"{self._format_command(align_cmd)}\n"
                f"{exc}"
            ) from exc

        if align_proc.stdout is None:
            align_proc.kill()

            raise AlignmentError(
                "Failed to open aligner stdout pipe."
            )

        try:
            sort_proc = subprocess.Popen(
                sort_cmd,
                stdin=align_proc.stdout,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                env=get_tool_environment(sort_cmd[0]),
                shell=False,
            )

        except OSError as exc:
            align_proc.stdout.close()
            align_proc.kill()
            align_proc.wait()

            raise AlignmentError(
                "Failed to start samtools sort:\n"
                f"{self._format_command(sort_cmd)}\n"
                f"{exc}"
            ) from exc

        align_proc.stdout.close()

        sort_stdout, sort_stderr = sort_proc.communicate()

        align_stderr = (
            align_proc.stderr.read()
            if align_proc.stderr
            else b""
        )

        align_returncode = align_proc.wait()

        align_error = self._decode_process_output(
            align_stderr
        )

        sort_output = self._decode_process_output(
            sort_stdout
        )

        sort_error = self._decode_process_output(
            sort_stderr
        )

        if align_error:
            self.log(
                "[ALN] aligner stderr:\n"
                + self._truncate_text(align_error)
            )

        if sort_output:
            self.log(
                "[ALN] samtools sort stdout:\n"
                + self._truncate_text(sort_output)
            )

        if sort_error:
            self.log(
                "[ALN] samtools sort stderr:\n"
                + self._truncate_text(sort_error)
            )

        if (
            align_returncode != 0
            or sort_proc.returncode != 0
        ):
            self._safe_remove(
                bam_out
            )

            parts = [
                "Alignment streaming pipeline failed.",
                f"Aligner return code: {align_returncode}",
                f"samtools sort return code: {sort_proc.returncode}",
                f"Aligner command: {self._format_command(align_cmd)}",
                f"Sort command: {self._format_command(sort_cmd)}",
            ]

            if align_error:
                parts.append(
                    "Aligner stderr:\n"
                    + self._truncate_text(align_error)
                )

            if sort_error:
                parts.append(
                    "samtools sort stderr:\n"
                    + self._truncate_text(sort_error)
                )

            raise AlignmentError(
                "\n".join(parts)
            )

        self._require_nonempty_file(
            bam_out,
            "Sorted BAM output",
        )

    def _sam_to_sorted_bam(
        self,
        sam_path: str,
        bam_out: str,
        threads: int = 8,
    ) -> None:
        """
        Sort a SAM file directly into a coordinate-sorted BAM.

        No intermediate unsorted BAM is created.
        """

        threads = self._validate_threads(
            threads
        )

        self._require_nonempty_file(
            sam_path,
            "SAM input",
        )

        cmd = [
            self._samtools_bin,
            "sort",
            "-@",
            str(threads),
            "-o",
            bam_out,
            sam_path,
        ]

        self._run(
            cmd,
            label="samtools sort",
        )

        self._require_nonempty_file(
            bam_out,
            "Sorted BAM output",
        )

    def _index_bam(
        self,
        bam_path: str,
    ) -> None:
        self._require_nonempty_file(
            bam_path,
            "BAM input for indexing",
        )

        bai_path = f"{bam_path}.bai"

        self._safe_remove(
            bai_path
        )

        cmd = [
            self._samtools_bin,
            "index",
            bam_path,
        ]

        self._run(
            cmd,
            label="samtools index",
        )

        self._require_nonempty_file(
            bai_path,
            "BAM index",
        )

    def _flagstat(
        self,
        bam_path: str,
        out_txt: str,
    ) -> None:
        self._require_nonempty_file(
            bam_path,
            "BAM input for flagstat",
        )

        cmd = [
            self._samtools_bin,
            "flagstat",
            bam_path,
        ]

        self.log(
            f"[ALN] RUN: {self._format_command(cmd)}"
        )

        out_path = Path(
            out_txt
        )

        out_path.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        try:
            with out_path.open(
                "w",
                encoding="utf-8",
            ) as handle:
                proc = subprocess.run(
                    cmd,
                    stdout=handle,
                    stderr=subprocess.PIPE,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                    env=get_tool_environment(cmd[0]),
                    check=False,
                    shell=False,
                )

        except OSError as exc:
            self._safe_remove(
                out_path
            )

            raise AlignmentError(
                "Could not execute samtools flagstat:\n"
                f"{self._format_command(cmd)}\n"
                f"{exc}"
            ) from exc

        if proc.stderr:
            self.log(
                "[ALN] samtools flagstat stderr:\n"
                + self._truncate_text(proc.stderr)
            )

        if proc.returncode != 0:
            self._safe_remove(
                out_path
            )

            raise AlignmentError(
                f"samtools flagstat failed with return code "
                f"{proc.returncode}: {self._format_command(cmd)}\n"
                f"{self._truncate_text(proc.stderr or '')}"
            )

        self._require_nonempty_file(
            str(out_path),
            "samtools flagstat output",
        )

    # ------------------------------------------------------------------
    # Generic command helpers
    # ------------------------------------------------------------------

    def _run(
        self,
        cmd: Sequence[str],
        *,
        label: str = "command",
    ) -> subprocess.CompletedProcess:
        command = [
            str(value)
            for value in cmd
        ]

        if not command:
            raise AlignmentError(
                "Cannot execute an empty command."
            )

        self.log(
            f"[ALN] RUN: {self._format_command(command)}"
        )

        try:
            proc = subprocess.run(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(command[0]),
                check=False,
                shell=False,
            )

        except OSError as exc:
            raise AlignmentError(
                f"Could not execute {label}:\n"
                f"{self._format_command(command)}\n"
                f"{exc}"
            ) from exc

        if proc.stdout:
            self.log(
                f"[ALN] {label} stdout:\n"
                + self._truncate_text(proc.stdout)
            )

        if proc.stderr:
            self.log(
                f"[ALN] {label} stderr:\n"
                + self._truncate_text(proc.stderr)
            )

        if proc.returncode != 0:
            parts = [
                f"{label} failed with return code {proc.returncode}.",
                f"Command: {self._format_command(command)}",
            ]

            if proc.stdout:
                parts.append(
                    "STDOUT:\n"
                    + self._truncate_text(proc.stdout)
                )

            if proc.stderr:
                parts.append(
                    "STDERR:\n"
                    + self._truncate_text(proc.stderr)
                )

            raise AlignmentError(
                "\n".join(parts)
            )

        return proc

    def _run_command_to_file(
        self,
        cmd: Sequence[str],
        output_path: Path,
        *,
        stderr_label: str,
    ) -> None:
        command = [
            str(value)
            for value in cmd
        ]

        if not command:
            raise AlignmentError(
                "Cannot execute an empty command."
            )

        output_path.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        self.log(
            f"[ALN] RUN: {self._format_command(command)} "
            f"> {shlex.quote(str(output_path))}"
        )

        try:
            with output_path.open(
                "wb"
            ) as handle:
                proc = subprocess.run(
                    command,
                    stdout=handle,
                    stderr=subprocess.PIPE,
                    env=get_tool_environment(command[0]),
                    check=False,
                    shell=False,
                )

        except OSError as exc:
            self._safe_remove(
                output_path
            )

            raise AlignmentError(
                f"Could not execute {stderr_label}:\n"
                f"{self._format_command(command)}\n"
                f"{exc}"
            ) from exc

        stderr_text = self._decode_process_output(
            proc.stderr
        )

        if stderr_text:
            self.log(
                f"[ALN] {stderr_label} stderr:\n"
                + self._truncate_text(stderr_text)
            )

        if proc.returncode != 0:
            self._safe_remove(
                output_path
            )

            raise AlignmentError(
                f"{stderr_label} failed with return code "
                f"{proc.returncode}: "
                f"{self._format_command(command)}\n"
                f"{self._truncate_text(stderr_text)}"
            )

        self._require_nonempty_file(
            str(output_path),
            f"{stderr_label} output",
        )

    # ------------------------------------------------------------------
    # Validation helpers
    # ------------------------------------------------------------------

    def _normalize_platform(
        self,
        platform: str,
    ) -> str:
        if not isinstance(platform, str) or not platform.strip():
            raise AlignmentError(
                "platform must be a non-empty string."
            )

        value = platform.strip().lower()

        if value in self.SHORT_READ_PLATFORMS:
            return "short"

        if value in self.ONT_PLATFORMS:
            return "ont"

        if value in self.PACBIO_PLATFORMS:
            return "pacbio"

        if value in self.HIFI_PLATFORMS:
            return "hifi"

        accepted = sorted(
            self.SHORT_READ_PLATFORMS
            | self.ONT_PLATFORMS
            | self.PACBIO_PLATFORMS
            | self.HIFI_PLATFORMS
        )

        raise AlignmentError(
            f"Unsupported sequencing platform '{platform}'. "
            f"Accepted aliases include: {', '.join(accepted)}"
        )

    def _validate_minimap2_preset(
        self,
        preset: str,
    ) -> str:
        allowed = {
            "map-ont",
            "map-pb",
            "map-hifi",
        }

        value = str(
            preset
        ).strip()

        if value not in allowed:
            raise AlignmentError(
                f"Unsupported Minimap2 preset '{preset}'. "
                f"Allowed presets: {', '.join(sorted(allowed))}"
            )

        return value

    def _validate_threads(
        self,
        threads: int,
    ) -> int:
        try:
            value = int(
                threads
            )

        except (
            TypeError,
            ValueError,
        ) as exc:
            raise AlignmentError(
                f"threads must be a positive integer, got {threads!r}."
            ) from exc

        if value < 1:
            raise AlignmentError(
                f"threads must be >= 1, got {value}."
            )

        return value

    def _validate_read_files(
        self,
        reads: Sequence[str],
    ) -> List[str]:
        if isinstance(
            reads,
            (
                str,
                bytes,
            ),
        ):
            raise AlignmentError(
                "reads must be a sequence of file paths, not a single string."
            )

        result = [
            str(path)
            for path in reads
            if str(path).strip()
        ]

        if not result:
            raise AlignmentError(
                "At least one read file is required."
            )

        for index, path in enumerate(
            result,
            start=1,
        ):
            self._require_nonempty_file(
                path,
                f"read file {index}",
            )

        return result

    def _validate_read_group(
        self,
        read_group: Optional[Dict[str, str]],
    ) -> Optional[Dict[str, str]]:
        if read_group is None:
            return None

        if not isinstance(
            read_group,
            dict,
        ):
            raise AlignmentError(
                "read_group must be a dictionary when provided."
            )

        cleaned: Dict[str, str] = {}

        for key, value in read_group.items():
            key_text = str(
                key
            ).strip().upper()

            value_text = str(
                value
            ).strip()

            if not key_text:
                raise AlignmentError(
                    "read_group contains an empty field name."
                )

            if not value_text:
                raise AlignmentError(
                    f"read_group field '{key_text}' cannot be empty."
                )

            if (
                "\t" in value_text
                or "\n" in value_text
                or "\r" in value_text
            ):
                raise AlignmentError(
                    f"read_group field '{key_text}' contains invalid "
                    "tab or newline characters."
                )

            cleaned[key_text] = value_text

        for required_key in (
            "ID",
            "SM",
        ):
            if required_key not in cleaned:
                raise AlignmentError(
                    f"read_group requires field '{required_key}'."
                )

        return cleaned

    def _ordered_read_group_items(
        self,
        read_group: Dict[str, str],
    ) -> List[Tuple[str, str]]:
        preferred_order = [
            "ID",
            "SM",
            "LB",
            "PL",
            "PU",
            "CN",
            "DS",
        ]

        items: List[Tuple[str, str]] = []

        for key in preferred_order:
            if key in read_group:
                items.append(
                    (
                        key,
                        read_group[key],
                    )
                )

        for key in sorted(
            read_group
        ):
            if key not in preferred_order:
                items.append(
                    (
                        key,
                        read_group[key],
                    )
                )

        return items

    def _validate_output_prefix(
        self,
        prefix: str,
    ) -> str:
        value = str(
            prefix
        ).strip()

        if not value:
            raise AlignmentError(
                "out_prefix must be a non-empty string."
            )

        if Path(value).name != value:
            raise AlignmentError(
                "out_prefix must be a filename prefix only, not a path."
            )

        if value in {
            ".",
            "..",
        }:
            raise AlignmentError(
                "Invalid out_prefix."
            )

        return value

    def _validate_alignment_outputs(
        self,
        *,
        bam_path: Path,
        bai_path: Path,
        flagstat_path: Path,
    ) -> None:
        self._require_nonempty_file(
            str(bam_path),
            "Final sorted BAM",
        )

        self._require_nonempty_file(
            str(bai_path),
            "Final BAM index",
        )

        self._require_nonempty_file(
            str(flagstat_path),
            "Final flagstat report",
        )

    # ------------------------------------------------------------------
    # Filesystem / utility helpers
    # ------------------------------------------------------------------

    def _prepare_output_dir(
        self,
        out_dir: Optional[str],
    ) -> Path:
        out = Path(
            out_dir
            or (
                self.workspace
                / "alignment"
            )
        ).expanduser().resolve()

        out.mkdir(
            parents=True,
            exist_ok=True,
        )

        return out

    def _tool_path(
        self,
        name: str,
        required: bool = False,
    ) -> Optional[str]:
        try:
            if required:
                path = require_tool(
                    name,
                    tools=self._tools,
                )

            else:
                path = resolve_tool(
                    name,
                    tools=self._tools,
                )

        except ExternalToolError as exc:
            raise AlignmentError(
                f"Failed while resolving external tool '{name}': {exc}"
            ) from exc

        return (
            str(path)
            if path
            else None
        )

    def _require_nonempty_file(
        self,
        path: str,
        label: str,
    ) -> Path:
        candidate = Path(
            path
        ).expanduser()

        if not candidate.exists():
            raise AlignmentError(
                f"{label} does not exist: {candidate}"
            )

        if not candidate.is_file():
            raise AlignmentError(
                f"{label} is not a regular file: {candidate}"
            )

        if candidate.stat().st_size <= 0:
            raise AlignmentError(
                f"{label} is empty: {candidate}"
            )

        return candidate.resolve()

    def _is_nonempty_file(
        self,
        path: Path,
    ) -> bool:
        try:
            return (
                path.exists()
                and path.is_file()
                and path.stat().st_size > 0
            )

        except OSError:
            return False

    def _all_nonempty_files(
        self,
        paths: Iterable[str],
    ) -> bool:
        return all(
            self._is_nonempty_file(
                Path(path).expanduser()
            )
            for path in paths
        )

    def _looks_like_fasta(
        self,
        path: Path,
    ) -> bool:
        suffixes = [
            suffix.lower()
            for suffix in path.suffixes
        ]

        if not suffixes:
            return False

        compressed = suffixes[-1] in {
            ".gz",
            ".bgz",
            ".bz2",
            ".xz",
        }

        fasta_suffix = (
            suffixes[-2]
            if compressed and len(suffixes) >= 2
            else suffixes[-1]
        )

        return fasta_suffix in {
            ".fa",
            ".fasta",
            ".fna",
            ".fas",
        }

    def _safe_remove(
        self,
        path,
    ) -> None:
        try:
            Path(
                path
            ).unlink(
                missing_ok=True
            )

        except OSError:
            pass

    def _format_command(
        self,
        cmd: Sequence[str],
    ) -> str:
        return " ".join(
            shlex.quote(
                str(value)
            )
            for value in cmd
        )

    def _decode_process_output(
        self,
        value,
    ) -> str:
        if value is None:
            return ""

        if isinstance(
            value,
            bytes,
        ):
            return value.decode(
                "utf-8",
                errors="replace",
            ).strip()

        return str(
            value
        ).strip()

    def _truncate_text(
        self,
        text: str,
        limit: int = 8000,
    ) -> str:
        value = str(
            text
        )

        if len(value) <= limit:
            return value

        return (
            value[:4000]
            + "\n...[truncated]...\n"
            + value[-4000:]
        )


__all__ = [
    "Aligner",
    "AlignmentResult",
    "AlignmentError",
]