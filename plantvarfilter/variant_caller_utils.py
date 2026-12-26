# variant_caller_utils.py

from __future__ import annotations

import os
import subprocess
import tempfile
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Tuple, Union

try:
    from .bcftools_utils import BCFtools
except ImportError:
    from bcftools_utils import BCFtools

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


LogFn = Callable[[str], None]


class VariantCallerError(RuntimeError):
    """Raised when variant calling or related validation fails."""


def _resolve_exe(name: str, explicit_path: Optional[str] = None, tools: Optional[Mapping[str, Any]] = None) -> str:
    """Resolve an executable through the centralized external-tool resolver."""
    tool_config: Optional[Mapping[str, Any]] = tools
    if explicit_path is not None and str(explicit_path).strip():
        tool_config = {name: str(explicit_path).strip()}
    try:
        return require_tool(name, tools=tool_config)
    except ExternalToolError as exc:
        raise VariantCallerError(str(exc)) from exc


class VariantCaller:
    """
    Variant caller based on:

        bcftools mpileup | bcftools call

    Multiple alignment files are supplied simultaneously to bcftools mpileup,
    enabling multi-sample variant calling rather than merging independently
    generated single-sample VCF files.
    """

    def __init__(
        self,
        bcftools_bin: Optional[str] = None,
        bgzip_bin: Optional[str] = None,
        tabix_bin: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self._tools = tools
        self.bcftools = _resolve_exe("bcftools", bcftools_bin, tools)
        self.bgzip = _resolve_exe("bgzip", bgzip_bin, tools)
        self.tabix = _resolve_exe("tabix", tabix_bin, tools)
        self.last_split: Optional[Dict[str, str]] = None

    # ------------------------------------------------------------------
    # Generic command runner
    # ------------------------------------------------------------------

    def _run(self, cmd: List[str], log: LogFn) -> None:
        """
        Run a command and raise VariantCallerError on failure.
        """
        log("[CMD] " + " ".join(cmd))

        try:
            result = subprocess.run(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(cmd[0]),
                check=False,
                shell=False,
            )
        except OSError as exc:
            raise VariantCallerError(
                f"Could not execute command: {' '.join(cmd)}\n{exc}"
            ) from exc

        output = result.stdout or ""

        if output.strip():
            for line in output.strip().splitlines():
                log(line)

        if result.returncode != 0:
            raise VariantCallerError(
                f"Command failed with exit code {result.returncode}: "
                f"{' '.join(cmd)}"
            )

    # ------------------------------------------------------------------
    # Validation helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _validate_numeric_parameters(
        threads: int,
        min_baseq: int,
        min_mapq: int,
        ploidy: int,
    ) -> None:
        if threads < 1:
            raise VariantCallerError(
                f"threads must be >= 1, received: {threads}"
            )

        if not 0 <= min_baseq <= 60:
            raise VariantCallerError(
                f"min_baseq must be between 0 and 60, received: {min_baseq}"
            )

        if not 0 <= min_mapq <= 60:
            raise VariantCallerError(
                f"min_mapq must be between 0 and 60, received: {min_mapq}"
            )

        if ploidy < 1:
            raise VariantCallerError(
                f"ploidy must be >= 1, received: {ploidy}"
            )

    @staticmethod
    def _validate_reference(ref_fasta: str) -> str:
        ref_path = Path(ref_fasta).expanduser().resolve()

        if not ref_path.is_file():
            raise VariantCallerError(
                f"Reference FASTA not found: {ref_path}"
            )

        fai_path = Path(str(ref_path) + ".fai")

        if not fai_path.is_file():
            raise VariantCallerError(
                "Reference FASTA index was not found.\n"
                f"Expected: {fai_path}\n"
                "Create it with: samtools faidx <reference.fasta>"
            )

        return str(ref_path)

    @staticmethod
    def _find_bam_index(alignment_path: str) -> Optional[str]:
        """
        Return an existing BAM/CRAM index path if found.

        Supported BAM index conventions:
            sample.bam.bai
            sample.bai

        Supported CRAM index conventions:
            sample.cram.crai
            sample.crai
        """
        path = Path(alignment_path)

        suffix = path.suffix.lower()

        if suffix == ".bam":
            candidates = [
                Path(str(path) + ".bai"),
                path.with_suffix(".bai"),
            ]
        elif suffix == ".cram":
            candidates = [
                Path(str(path) + ".crai"),
                path.with_suffix(".crai"),
            ]
        else:
            candidates = []

        for candidate in candidates:
            if candidate.is_file():
                return str(candidate)

        return None

    @classmethod
    def _validate_alignment_file(cls, alignment_path: str) -> str:
        path = Path(alignment_path).expanduser().resolve()

        if not path.is_file():
            raise VariantCallerError(
                f"Alignment file not found: {path}"
            )

        if path.suffix.lower() not in {".bam", ".cram"}:
            raise VariantCallerError(
                "Unsupported alignment file type: "
                f"{path}\nExpected BAM or CRAM."
            )

        index_path = cls._find_bam_index(str(path))

        if not index_path:
            expected = (
                f"{path}.bai or {path.with_suffix('.bai')}"
                if path.suffix.lower() == ".bam"
                else f"{path}.crai or {path.with_suffix('.crai')}"
            )

            raise VariantCallerError(
                f"Alignment index not found for: {path}\n"
                f"Expected: {expected}"
            )

        return str(path)

    @staticmethod
    def _read_alignment_list(list_path: str) -> List[str]:
        """
        Read a BAM/CRAM list file.

        Relative paths are interpreted relative to the directory containing
        the list file.
        """
        list_file = Path(list_path).expanduser().resolve()

        if not list_file.is_file():
            raise VariantCallerError(
                f"Alignment list file not found: {list_file}"
            )

        base_dir = list_file.parent
        alignments: List[str] = []

        try:
            with list_file.open("r", encoding="utf-8") as handle:
                for line_number, raw_line in enumerate(handle, start=1):
                    line = raw_line.strip()

                    if not line or line.startswith("#"):
                        continue

                    path = Path(line).expanduser()

                    if not path.is_absolute():
                        path = base_dir / path

                    alignments.append(str(path.resolve()))

        except OSError as exc:
            raise VariantCallerError(
                f"Could not read alignment list: {list_file}\n{exc}"
            ) from exc

        if not alignments:
            raise VariantCallerError(
                f"Alignment list contains no BAM/CRAM files: {list_file}"
            )

        return alignments

    @classmethod
    def _normalize_alignment_inputs(
        cls,
        bams: Union[List[str], Tuple[str, ...], str],
    ) -> List[str]:
        """
        Normalize supported input forms into a validated list of alignment files.

        Accepted:
            ["sample1.bam", "sample2.bam"]
            ("sample1.bam", "sample2.bam")
            "sample1.bam"
            "bam_files.list"
        """
        if isinstance(bams, (list, tuple)):
            raw_alignments = [str(item) for item in bams]

        elif isinstance(bams, str):
            input_path = Path(bams).expanduser()

            if not input_path.exists():
                raise VariantCallerError(
                    f"Alignment input not found: {input_path}"
                )

            suffix = input_path.suffix.lower()

            if suffix in {".bam", ".cram"}:
                raw_alignments = [str(input_path)]
            else:
                raw_alignments = cls._read_alignment_list(
                    str(input_path)
                )

        else:
            raise VariantCallerError(
                "bams must be a BAM/CRAM path, an alignment-list path, "
                "or a list/tuple of BAM/CRAM files."
            )

        if not raw_alignments:
            raise VariantCallerError("No alignment files were provided.")

        validated: List[str] = []

        for alignment in raw_alignments:
            validated.append(
                cls._validate_alignment_file(alignment)
            )

        # Prevent accidentally supplying the exact same alignment twice.
        unique_alignments: List[str] = []
        seen = set()

        for alignment in validated:
            real_path = os.path.realpath(alignment)

            if real_path in seen:
                raise VariantCallerError(
                    "Duplicate alignment file supplied more than once: "
                    f"{alignment}"
                )

            seen.add(real_path)
            unique_alignments.append(alignment)

        return unique_alignments

    @staticmethod
    def _validate_regions_bed(
        regions_bed: Optional[str],
    ) -> Optional[str]:
        if not regions_bed:
            return None

        region_path = Path(regions_bed).expanduser().resolve()

        if not region_path.is_file():
            raise VariantCallerError(
                f"Regions file not found: {region_path}"
            )

        if region_path.stat().st_size == 0:
            raise VariantCallerError(
                f"Regions file is empty: {region_path}"
            )

        return str(region_path)

    # ------------------------------------------------------------------
    # Output helpers
    # ------------------------------------------------------------------

    def _validate_output_vcf(
        self,
        vcf_gz: str,
        log: LogFn,
    ) -> None:
        """
        Basic integrity validation of the generated VCF.
        """
        path = Path(vcf_gz)

        if not path.is_file():
            raise VariantCallerError(
                f"bcftools completed but output VCF was not created: {path}"
            )

        if path.stat().st_size == 0:
            raise VariantCallerError(
                f"Generated VCF is empty: {path}"
            )

        self._run(
            [
                self.bcftools,
                "view",
                "-h",
                str(path),
            ],
            log,
        )

    def _log_output_samples(
        self,
        vcf_gz: str,
        log: LogFn,
    ) -> None:
        """
        Report the samples present in the final VCF.
        """
        cmd = [
            self.bcftools,
            "query",
            "-l",
            vcf_gz,
        ]

        try:
            result = subprocess.run(
                cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(cmd[0]),
                check=False,
                shell=False,
            )
        except OSError as exc:
            log(
                "WARN: Could not query VCF sample names: "
                f"{exc}"
            )
            return

        if result.returncode != 0:
            stderr = (result.stderr or "").strip()

            log(
                "WARN: Could not query VCF sample names."
                + (f" {stderr}" if stderr else "")
            )
            return

        samples = [
            line.strip()
            for line in (result.stdout or "").splitlines()
            if line.strip()
        ]

        log(
            f"VCF samples detected: {len(samples)}"
        )

        if samples:
            preview_limit = 10
            preview = ", ".join(samples[:preview_limit])

            if len(samples) > preview_limit:
                preview += ", ..."

            log(
                f"VCF sample IDs: {preview}"
            )

        if len(samples) != len(set(samples)):
            raise VariantCallerError(
                "Duplicate sample IDs detected in generated VCF."
            )

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def get_last_split(self) -> Optional[Dict[str, str]]:
        return self.last_split

    def call_bcftools(
        self,
        bams: Union[List[str], Tuple[str, ...], str],
        ref_fasta: str,
        out_prefix: Optional[str] = None,
        regions_bed: Optional[str] = None,
        threads: int = 8,
        min_baseq: int = 13,
        min_mapq: int = 20,
        ploidy: int = 2,
        log: LogFn = print,
        split_after_calling: bool = False,
    ) -> Tuple[str, str]:
        """
        Perform variant calling with bcftools.

        For multiple BAM/CRAM files all inputs are passed together to
        bcftools mpileup and then piped into a single bcftools call process.

        This is a multi-sample calling workflow and does not merge
        independently generated per-sample VCF files.
        """

        # --------------------------------------------------------------
        # Normalize/validate parameters
        # --------------------------------------------------------------

        try:
            threads = int(threads)
            min_baseq = int(min_baseq)
            min_mapq = int(min_mapq)
            ploidy = int(ploidy)
        except (TypeError, ValueError) as exc:
            raise VariantCallerError(
                "threads, min_baseq, min_mapq, and ploidy "
                "must be integers."
            ) from exc

        self._validate_numeric_parameters(
            threads=threads,
            min_baseq=min_baseq,
            min_mapq=min_mapq,
            ploidy=ploidy,
        )

        reference = self._validate_reference(ref_fasta)

        alignments = self._normalize_alignment_inputs(bams)

        validated_regions = self._validate_regions_bed(
            regions_bed
        )

        # --------------------------------------------------------------
        # Determine output directory
        # --------------------------------------------------------------

        if out_prefix:
            output_prefix = str(
                Path(out_prefix).expanduser().resolve()
            )
        else:
            first_alignment_dir = Path(alignments[0]).parent
            output_prefix = str(
                first_alignment_dir / "calls"
            )

        vcf_gz = f"{output_prefix}.vcf.gz"

        output_dir = Path(vcf_gz).parent
        output_dir.mkdir(parents=True, exist_ok=True)

        # Remove stale output from a previous failed run.
        for stale_path in [
            Path(vcf_gz),
            Path(vcf_gz + ".tbi"),
            Path(vcf_gz + ".csi"),
        ]:
            if stale_path.exists():
                try:
                    stale_path.unlink()
                except OSError as exc:
                    raise VariantCallerError(
                        f"Could not remove existing output: "
                        f"{stale_path}\n{exc}"
                    ) from exc

        # --------------------------------------------------------------
        # Logging/provenance
        # --------------------------------------------------------------

        alignment_count = len(alignments)

        if alignment_count == 1:
            log(
                "Variant calling mode: single-sample"
            )
        else:
            log(
                "Variant calling mode: multi-sample joint calling "
                f"({alignment_count} alignment files)"
            )

        log(
            f"Reference FASTA: {reference}"
        )
        log(
            f"Ploidy: {ploidy}"
        )
        log(
            f"Minimum mapping quality: {min_mapq}"
        )
        log(
            f"Minimum base quality: {min_baseq}"
        )
        log(
            f"Threads: {threads}"
        )

        if validated_regions:
            log(
                f"Restricted regions: {validated_regions}"
            )

        # --------------------------------------------------------------
        # Build temporary BAM list when there is more than one input
        # --------------------------------------------------------------

        temporary_bam_list: Optional[str] = None

        try:
            if alignment_count > 1:
                fd, temporary_bam_list = tempfile.mkstemp(
                    prefix="plantomicsgwas_bamlist_",
                    suffix=".txt",
                    dir=str(output_dir),
                    text=True,
                )

                os.close(fd)

                try:
                    with open(
                        temporary_bam_list,
                        "w",
                        encoding="utf-8",
                    ) as handle:
                        for alignment in alignments:
                            handle.write(alignment + "\n")

                except OSError as exc:
                    raise VariantCallerError(
                        "Could not create temporary alignment list: "
                        f"{temporary_bam_list}\n{exc}"
                    ) from exc

            # ----------------------------------------------------------
            # Build bcftools mpileup command
            # ----------------------------------------------------------

            mpileup_cmd: List[str] = [
                self.bcftools,
                "mpileup",
                "-Ou",
                "-f",
                reference,
                "-q",
                str(min_mapq),
                "-Q",
                str(min_baseq),
                "-a",
                "FORMAT/AD,FORMAT/DP",
            ]

            if threads > 1:
                mpileup_cmd += [
                    "--threads",
                    str(threads),
                ]

            if validated_regions:
                mpileup_cmd += [
                    "-R",
                    validated_regions,
                ]

            if temporary_bam_list:
                mpileup_cmd += [
                    "-b",
                    temporary_bam_list,
                ]
            else:
                mpileup_cmd.append(
                    alignments[0]
                )

            # ----------------------------------------------------------
            # Build bcftools call command
            # ----------------------------------------------------------

            # FORMAT/GQ is not written by bcftools call unless requested;
            # it is needed for genotype-quality masking in vcf-prep.
            call_cmd: List[str] = [
                self.bcftools,
                "call",
                "-m",
                "-v",
                "-a",
                "FORMAT/GQ",
                "--ploidy",
                str(ploidy),
                "-Oz",
                "-o",
                vcf_gz,
            ]

            log(
                "[PIPELINE] "
                + " ".join(mpileup_cmd)
                + " | "
                + " ".join(call_cmd)
            )

            # ----------------------------------------------------------
            # Execute pipeline safely
            #
            # mpileup stderr is written to a temporary file rather than
            # PIPE to avoid deadlocks if stderr becomes large.
            # ----------------------------------------------------------

            with tempfile.TemporaryFile() as mpileup_stderr_file:

                try:
                    p1 = subprocess.Popen(
                        mpileup_cmd,
                        stdout=subprocess.PIPE,
                        stderr=mpileup_stderr_file,
                        env=get_tool_environment(self.bcftools),
                        shell=False,
                    )
                except OSError as exc:
                    raise VariantCallerError(
                        "Failed to start bcftools mpileup:\n"
                        f"{exc}"
                    ) from exc

                if p1.stdout is None:
                    try:
                        p1.terminate()
                    except Exception:
                        pass

                    raise VariantCallerError(
                        "Could not open stdout pipe from "
                        "bcftools mpileup."
                    )

                try:
                    p2 = subprocess.Popen(
                        call_cmd,
                        stdin=p1.stdout,
                        stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE,
                        env=get_tool_environment(self.bcftools),
                        shell=False,
                    )
                except OSError as exc:
                    p1.stdout.close()

                    try:
                        p1.terminate()
                        p1.wait()
                    except Exception:
                        pass

                    raise VariantCallerError(
                        "Failed to start bcftools call:\n"
                        f"{exc}"
                    ) from exc

                # Parent must close its copy of p1.stdout so SIGPIPE is
                # delivered correctly if the downstream process exits.
                p1.stdout.close()

                call_stdout, call_stderr = p2.communicate()

                mpileup_returncode = p1.wait()
                call_returncode = p2.returncode

                mpileup_stderr_file.seek(0)
                mpileup_stderr = (
                    mpileup_stderr_file
                    .read()
                    .decode(
                        "utf-8",
                        errors="replace",
                    )
                )

                call_stdout_text = (
                    call_stdout or b""
                ).decode(
                    "utf-8",
                    errors="replace",
                )

                call_stderr_text = (
                    call_stderr or b""
                ).decode(
                    "utf-8",
                    errors="replace",
                )

            # ----------------------------------------------------------
            # Log command output
            # ----------------------------------------------------------

            if mpileup_stderr.strip():
                for line in mpileup_stderr.strip().splitlines():
                    log(
                        f"[bcftools mpileup] {line}"
                    )

            if call_stdout_text.strip():
                for line in call_stdout_text.strip().splitlines():
                    log(
                        f"[bcftools call stdout] {line}"
                    )

            if call_stderr_text.strip():
                for line in call_stderr_text.strip().splitlines():
                    log(
                        f"[bcftools call] {line}"
                    )

            # ----------------------------------------------------------
            # Check BOTH pipeline processes
            # ----------------------------------------------------------

            if mpileup_returncode != 0:
                raise VariantCallerError(
                    "bcftools mpileup failed with exit code "
                    f"{mpileup_returncode}.\n"
                    f"{mpileup_stderr.strip()}"
                )

            if call_returncode != 0:
                raise VariantCallerError(
                    "bcftools call failed with exit code "
                    f"{call_returncode}.\n"
                    f"{call_stderr_text.strip()}"
                )

            # ----------------------------------------------------------
            # Validate/index output
            # ----------------------------------------------------------

            self._validate_output_vcf(
                vcf_gz,
                log,
            )

            self._run(
                [
                    self.tabix,
                    "-f",
                    "-p",
                    "vcf",
                    vcf_gz,
                ],
                log,
            )

            expected_index = vcf_gz + ".tbi"

            if not os.path.isfile(expected_index):
                raise VariantCallerError(
                    "VCF indexing command completed but index "
                    f"was not created: {expected_index}"
                )

            self._log_output_samples(
                vcf_gz,
                log,
            )

            # ----------------------------------------------------------
            # Optional SNP/INDEL splitting
            # ----------------------------------------------------------

            self.last_split = None

            if split_after_calling:
                try:
                    bcftools = BCFtools(
                        bcftools_bin=self.bcftools,
                        bgzip_bin=self.bgzip,
                        tabix_bin=self.tabix,
                        tools=self._tools,
                    )

                    paths = bcftools.split_vcf(
                        input_vcf=vcf_gz,
                        out_prefix=output_prefix,
                        log=log,
                        regions_bed=validated_regions,
                    )

                    self.last_split = paths

                    if paths.get("snps"):
                        log(
                            f"SNP VCF: {paths['snps']}"
                        )

                    if paths.get("indels"):
                        log(
                            f"INDEL VCF: {paths['indels']}"
                        )

                except Exception as exc:
                    raise VariantCallerError(
                        "Variant calling completed, but the requested "
                        "SNP/INDEL split failed:\n"
                        f"{exc}"
                    ) from exc

            log(
                f"Variant calling completed successfully: {vcf_gz}"
            )

            return (
                vcf_gz,
                expected_index,
            )

        finally:
            if (
                temporary_bam_list
                and os.path.exists(temporary_bam_list)
            ):
                try:
                    os.remove(temporary_bam_list)
                except OSError:
                    pass


__all__ = ["VariantCallerError", "VariantCaller"]