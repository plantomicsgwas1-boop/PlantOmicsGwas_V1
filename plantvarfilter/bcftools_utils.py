# bcftools_utils.py
# Robust bcftools/bgzip/tabix wrapper for VCF preprocessing and QC.

from __future__ import annotations

import os
import re
import shutil
import subprocess
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Sequence, Tuple

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


LogFn = Callable[[str], None]


class BCFtoolsError(RuntimeError):
    """Raised when bcftools-based VCF processing fails."""


def _resolve_executable(
    name: str,
    explicit_path: Optional[str] = None,
    tools: Optional[Mapping[str, Any]] = None,
) -> str:
    """Resolve an executable through the centralized PlantOmicsGWAS tool policy."""
    tool_config: Optional[Mapping[str, Any]] = tools

    if explicit_path is not None and str(explicit_path).strip():
        tool_config = {name: str(explicit_path).strip()}

    try:
        return require_tool(name, tools=tool_config)
    except ExternalToolError as exc:
        raise BCFtoolsError(str(exc)) from exc


class BCFtools:
    """
    Wrapper around bcftools, bgzip and tabix.

    Main preprocessing stages:

        input VCF
            ↓
        validation
            ↓
        normalization / optional multiallelic decomposition
            ↓
        sorting
            ↓
        optional region restriction
            ↓
        genotype-level masking
            ↓
        fill/recalculate genotype-derived INFO tags
            ↓
        optional hard/soft site filtering
            ↓
        ID completion
            ↓
        compression / indexing / statistics

    Genotype QC and site QC are deliberately separated.

    Low-quality individual genotypes can be converted to missing rather than
    forcing removal of an otherwise useful variant site.
    """

    DEFAULT_FILL_TAGS = (
        "AC",
        "AN",
        "AF",
        "MAF",
        "F_MISSING",
        "NS",
        "HWE",
    )

    def __init__(
        self,
        bcftools_bin: Optional[str] = None,
        bgzip_bin: Optional[str] = None,
        tabix_bin: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.bcftools = _resolve_executable("bcftools", bcftools_bin, tools)
        self.bgzip = _resolve_executable("bgzip", bgzip_bin, tools)
        self.tabix = _resolve_executable("tabix", tabix_bin, tools)

    # ------------------------------------------------------------------
    # Logging / command execution
    # ------------------------------------------------------------------

    @staticmethod
    def _emit(log: LogFn, message: str) -> None:
        try:
            log(message)
        except Exception:
            pass

    def _run(
        self,
        cmd: Sequence[str],
        log: LogFn = print,
        workdir: Optional[str] = None,
    ) -> str:
        """
        Run a command and return combined command output.

        Any non-zero exit code is considered a failure.
        """
        command = [str(item) for item in cmd]
        self._emit(log, "[CMD] " + " ".join(command))

        try:
            result = subprocess.run(
                command,
                cwd=workdir,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                env=get_tool_environment(command[0]),
                check=False,
            )
        except OSError as exc:
            raise BCFtoolsError(
                f"Could not execute command:\n"
                f"{' '.join(command)}\n"
                f"{exc}"
            ) from exc

        output = result.stdout or ""

        if output.strip():
            for line in output.strip().splitlines():
                self._emit(log, line)

        if result.returncode != 0:
            raise BCFtoolsError(
                f"Command failed with exit code {result.returncode}:\n"
                f"{' '.join(command)}\n"
                f"{output.strip()}"
            )

        return output

    def _run_to_file(
        self,
        cmd: Sequence[str],
        output_path: str,
        log: LogFn = print,
    ) -> None:
        """
        Run a command and write stdout to a file safely.
        """
        command = [str(item) for item in cmd]
        self._emit(log, "[CMD] " + " ".join(command) + f" > {output_path}")

        output_file = Path(output_path)
        output_file.parent.mkdir(parents=True, exist_ok=True)
        tmp_path = str(output_file) + ".tmp"

        try:
            with open(tmp_path, "wb") as handle:
                result = subprocess.run(
                    command,
                    stdout=handle,
                    stderr=subprocess.PIPE,
                    env=get_tool_environment(command[0]),
                    check=False,
                )

            stderr = (result.stderr or b"").decode("utf-8", errors="replace")

            if stderr.strip():
                for line in stderr.strip().splitlines():
                    self._emit(log, line)

            if result.returncode != 0:
                raise BCFtoolsError(
                    f"Command failed with exit code {result.returncode}:\n"
                    f"{' '.join(command)}\n"
                    f"{stderr.strip()}"
                )

            os.replace(tmp_path, output_path)

        finally:
            if os.path.exists(tmp_path):
                try:
                    os.remove(tmp_path)
                except OSError:
                    pass

    # ------------------------------------------------------------------
    # Binary validation
    # ------------------------------------------------------------------

    def ensure_bins(self, log: LogFn = print) -> None:
        missing: List[str] = []

        for name, path in (
            ("bcftools", self.bcftools),
            ("bgzip", self.bgzip),
            ("tabix", self.tabix),
        ):
            if not path:
                missing.append(name)

        if missing:
            raise BCFtoolsError("Missing executable(s): " + ", ".join(missing))

        self._emit(log, f"bcftools: {self.bcftools}")
        self._emit(log, f"bgzip   : {self.bgzip}")
        self._emit(log, f"tabix   : {self.tabix}")

    # ------------------------------------------------------------------
    # Path validation
    # ------------------------------------------------------------------

    @staticmethod
    def _validate_existing_file(
        path: str,
        description: str,
        allow_empty: bool = False,
    ) -> str:
        resolved = Path(path).expanduser().resolve()

        if not resolved.is_file():
            raise BCFtoolsError(f"{description} not found: {resolved}")

        if not allow_empty and resolved.stat().st_size == 0:
            raise BCFtoolsError(f"{description} is empty: {resolved}")

        return str(resolved)

    @classmethod
    def _validate_vcf(cls, path: str) -> str:
        return cls._validate_existing_file(path, "VCF/BCF file")

    @classmethod
    def _validate_reference(cls, ref_fasta: str) -> str:
        reference = cls._validate_existing_file(ref_fasta, "Reference FASTA")
        fai = reference + ".fai"

        if not os.path.isfile(fai):
            raise BCFtoolsError(
                "Reference FASTA index is required for normalization but was not found:\n"
                f"{fai}\n"
                "Create it with: samtools faidx <reference.fasta>"
            )

        return reference

    @classmethod
    def _validate_regions(cls, regions_bed: Optional[str]) -> Optional[str]:
        if not regions_bed:
            return None

        return cls._validate_existing_file(regions_bed, "Regions file")

    # ------------------------------------------------------------------
    # VCF metadata helpers
    # ------------------------------------------------------------------

    def _get_header(self, vcf_path: str, log: LogFn = print) -> str:
        return self._run(
            [
                self.bcftools,
                "view",
                "-h",
                vcf_path,
            ],
            log,
        )

    def _format_tag_exists(
        self,
        vcf_path: str,
        tag: str,
        log: LogFn = print,
    ) -> bool:
        header = self._get_header(vcf_path, log)
        pattern = r"^##FORMAT=<ID=" + re.escape(tag) + r"[,>]"

        return bool(
            re.search(
                pattern,
                header,
                flags=re.MULTILINE,
            )
        )

    def _sample_names(
        self,
        vcf_path: str,
        log: LogFn = print,
    ) -> List[str]:
        output = self._run(
            [
                self.bcftools,
                "query",
                "-l",
                vcf_path,
            ],
            log,
        )

        return [line.strip() for line in output.splitlines() if line.strip()]

    # ------------------------------------------------------------------
    # VCF/index integrity
    # ------------------------------------------------------------------

    def _validate_readable_vcf(
        self,
        vcf_path: str,
        log: LogFn = print,
    ) -> None:
        self._run(
            [
                self.bcftools,
                "view",
                "-h",
                vcf_path,
            ],
            log,
        )

    def _index_vcf(
        self,
        path: str,
        log: LogFn = print,
    ) -> str:
        path = self._validate_vcf(path)

        if not path.endswith(".gz"):
            raise BCFtoolsError(
                "tabix indexing requires a bgzip-compressed "
                f"VCF (.vcf.gz): {path}"
            )

        self._run(
            [
                self.tabix,
                "-f",
                "-p",
                "vcf",
                path,
            ],
            log,
        )

        index_path = path + ".tbi"

        if not os.path.isfile(index_path):
            raise BCFtoolsError(
                "tabix completed but the VCF index "
                f"was not created: {index_path}"
            )

        return index_path

    # ------------------------------------------------------------------
    # concat
    # ------------------------------------------------------------------

    def concat_vcfs(
        self,
        input_vcfs: List[str],
        out_vcf: str,
        log: LogFn = print,
    ) -> str:
        """
        Concatenate VCFs from the SAME sample set.

        Intended for chromosome/contig-partitioned files such as:

            chr1.vcf.gz
            chr2.vcf.gz
            chr3.vcf.gz

        This is NOT a replacement for joint calling and is NOT used to merge
        independently called sample VCFs.
        """
        self.ensure_bins(log)

        if not input_vcfs:
            raise BCFtoolsError("No input VCFs provided to concat_vcfs().")

        normalized_inputs: List[str] = []
        seen = set()

        for path in input_vcfs:
            resolved = self._validate_vcf(path)
            canonical = os.path.realpath(resolved)

            if canonical in seen:
                raise BCFtoolsError(
                    f"Duplicate VCF supplied to concat_vcfs(): {resolved}"
                )

            seen.add(canonical)
            self._validate_readable_vcf(resolved, log)
            normalized_inputs.append(resolved)

        reference_samples = self._sample_names(normalized_inputs[0], log)

        for path in normalized_inputs[1:]:
            samples = self._sample_names(path, log)

            if samples != reference_samples:
                raise BCFtoolsError(
                    "VCFs cannot be concatenated because sample names/order differ.\n"
                    f"Reference file: {normalized_inputs[0]}\n"
                    f"Conflicting file: {path}"
                )

        output = Path(out_vcf).expanduser().resolve()
        output.parent.mkdir(parents=True, exist_ok=True)
        compressed_output = str(output).endswith(".gz")

        command = [
            self.bcftools,
            "concat",
        ]

        command += ["-Oz"] if compressed_output else ["-Ov"]

        command += [
            "-o",
            str(output),
        ]

        command += normalized_inputs

        self._run(command, log)

        if not output.is_file():
            raise BCFtoolsError(
                "bcftools concat completed but output "
                f"was not created: {output}"
            )

        if output.stat().st_size == 0:
            raise BCFtoolsError(f"Concatenated VCF is empty: {output}")

        self._validate_readable_vcf(str(output), log)

        self._emit(
            log,
            f"Concatenated {len(normalized_inputs)} VCF(s) -> {output}",
        )

        return str(output)

    # ------------------------------------------------------------------
    # Genotype QC expression construction
    # ------------------------------------------------------------------

    def _build_genotype_mask_expression(
        self,
        vcf_path: str,
        min_dp: Optional[int],
        min_gq: Optional[int],
        custom_expr: Optional[str],
        log: LogFn,
    ) -> Optional[str]:
        """
        Build an expression identifying individual genotypes that should
        be converted to missing.

        Example result:

            (FMT/DP<5) | (FMT/GQ<20)

        No thresholds are hard-coded: the calling workflow/user decides them.
        """
        expressions: List[str] = []

        if min_dp is not None:
            min_dp = int(min_dp)

            if min_dp < 0:
                raise BCFtoolsError("min_genotype_dp must be >= 0.")

            if not self._format_tag_exists(vcf_path, "DP", log):
                raise BCFtoolsError(
                    "Genotype DP filtering was requested, "
                    "but FORMAT/DP is absent from the VCF."
                )

            expressions.append(f"FMT/DP<{min_dp}")

        if min_gq is not None:
            min_gq = int(min_gq)

            if min_gq < 0:
                raise BCFtoolsError("min_genotype_gq must be >= 0.")

            if not self._format_tag_exists(vcf_path, "GQ", log):
                raise BCFtoolsError(
                    "Genotype GQ filtering was requested, "
                    "but FORMAT/GQ is absent from the VCF."
                )

            expressions.append(f"FMT/GQ<{min_gq}")

        if custom_expr and custom_expr.strip():
            expressions.append(f"({custom_expr.strip()})")

        if not expressions:
            return None

        # Single "|" is the per-sample OR in bcftools expressions. "||" is a
        # site-level OR: one failing sample would mask every genotype at the site.
        return " | ".join(f"({expression})" for expression in expressions)

    # ------------------------------------------------------------------
    # Main preprocessing
    # ------------------------------------------------------------------

    def preprocess(
        self,
        input_vcf: str,
        out_prefix: Optional[str],
        log: LogFn = print,
        ref_fasta: Optional[str] = None,
        regions_bed: Optional[str] = None,

        # --------------------------------------------------------------
        # Normalization
        # --------------------------------------------------------------
        split_multiallelic: bool = False,
        left_align: bool = True,
        do_sort: bool = True,

        # --------------------------------------------------------------
        # IDs
        # --------------------------------------------------------------
        set_id_from_fields: bool = True,
        preserve_existing_ids: bool = True,

        # --------------------------------------------------------------
        # Genotype-level QC
        #
        # These are deliberately optional. PlantOmicsGWAS does not impose
        # universal biological thresholds on every species/population.
        # --------------------------------------------------------------
        min_genotype_dp: Optional[int] = None,
        min_genotype_gq: Optional[int] = None,
        genotype_mask_expr: Optional[str] = None,

        # --------------------------------------------------------------
        # INFO tag recalculation
        # --------------------------------------------------------------
        fill_tags: bool = True,
        fill_tag_names: Optional[Sequence[str]] = None,

        # --------------------------------------------------------------
        # Site-level QC
        #
        # site_include_expr / legacy filter_expr:
        #     hard-retain sites satisfying the expression.
        #
        # soft_filter_expr:
        #     mark failing sites with FILTER=<soft_filter_name>.
        # --------------------------------------------------------------
        site_include_expr: Optional[str] = None,
        filter_expr: Optional[str] = None,
        soft_filter_expr: Optional[str] = None,
        soft_filter_name: str = "PlantOmicsFilter",
        remove_filtered: bool = False,

        # --------------------------------------------------------------
        # Output
        # --------------------------------------------------------------
        compress_output: bool = True,
        index_output: bool = True,
        keep_temps: bool = False,
        generate_stats: bool = True,
    ) -> Tuple[str, Optional[str]]:
        """
        Preprocess a VCF/BCF for downstream analysis.

        Returns:
            (final_vcf_path, stats_path)

        IMPORTANT
        ---------
        Multiallelic decomposition is NOT globally forced.

        For conventional PLINK-based GWAS, callers can set:

            split_multiallelic=True

        For pangenome / graph-derived / allelic-series analyses, callers can
        preserve multiallelic records with:

            split_multiallelic=False
        """

        self.ensure_bins(log)

        input_vcf = self._validate_vcf(input_vcf)
        self._validate_readable_vcf(input_vcf, log)

        if regions_bed:
            regions_bed = self._validate_regions(regions_bed)

        if left_align:
            if not ref_fasta:
                raise BCFtoolsError(
                    "left_align=True requires reference FASTA."
                )

            ref_fasta = self._validate_reference(ref_fasta)

        elif ref_fasta:
            ref_fasta = self._validate_existing_file(
                ref_fasta,
                "Reference FASTA",
            )

        input_path = Path(input_vcf)
        workdir = input_path.parent

        if out_prefix is None or not str(out_prefix).strip():
            name = input_path.name

            if name.endswith(".vcf.gz"):
                stem = name[:-7]
            elif name.endswith(".bcf"):
                stem = name[:-4]
            elif name.endswith(".vcf"):
                stem = name[:-4]
            else:
                stem = input_path.stem

            out_prefix = str(workdir / f"{stem}.prep")

        else:
            out_prefix = str(Path(out_prefix).expanduser().resolve())

        output_dir = Path(out_prefix).parent
        output_dir.mkdir(parents=True, exist_ok=True)

        final_extension = ".vcf.gz" if compress_output else ".vcf"
        final_path = f"{out_prefix}{final_extension}"

        if os.path.realpath(input_vcf) == os.path.realpath(final_path):
            raise BCFtoolsError(
                "Output VCF must not overwrite the input VCF in place."
            )

        for stale in (
            final_path,
            final_path + ".tbi",
            final_path + ".csi",
        ):
            if os.path.exists(stale):
                try:
                    os.remove(stale)
                except OSError as exc:
                    raise BCFtoolsError(
                        f"Could not remove previous output: {stale}\n{exc}"
                    ) from exc

        temporary_paths: List[str] = []
        current = input_vcf

        def temporary(label: str) -> str:
            path = f"{out_prefix}.{label}.vcf.gz"
            temporary_paths.append(path)
            return path

        self._emit(log, "VCF preprocessing policy:")
        self._emit(log, f"  left_align               = {left_align}")
        self._emit(log, f"  split_multiallelic       = {split_multiallelic}")
        self._emit(log, f"  min_genotype_dp          = {min_genotype_dp}")
        self._emit(log, f"  min_genotype_gq          = {min_genotype_gq}")
        self._emit(
            log,
            f"  genotype_mask_expr       = {genotype_mask_expr or 'None'}",
        )
        self._emit(log, f"  fill_tags                = {fill_tags}")
        self._emit(
            log,
            f"  site_include_expr        = "
            f"{site_include_expr or filter_expr or 'None'}",
        )
        self._emit(
            log,
            f"  soft_filter_expr         = {soft_filter_expr or 'None'}",
        )

        # ==============================================================
        # STEP 1
        # Normalize / left-align / optional multiallelic decomposition
        # ==============================================================

        if left_align or split_multiallelic:
            normalized_vcf = temporary("norm")

            command = [
                self.bcftools,
                "norm",
            ]

            if left_align:
                command += [
                    "-f",
                    str(ref_fasta),
                ]

            if split_multiallelic:
                command += [
                    "-m",
                    "-both",
                ]

            command += [
                "-Oz",
                "-o",
                normalized_vcf,
                current,
            ]

            self._run(command, log)
            current = normalized_vcf

        # ==============================================================
        # STEP 2
        # Sort before indexed/region-dependent downstream operations
        # ==============================================================

        if do_sort:
            sorted_vcf = temporary("sort")

            self._run(
                [
                    self.bcftools,
                    "sort",
                    "-Oz",
                    "-o",
                    sorted_vcf,
                    current,
                ],
                log,
            )

            current = sorted_vcf

        # ==============================================================
        # STEP 3
        # Restrict analysis to requested genomic regions
        # ==============================================================

        if regions_bed:
            region_vcf = temporary("region")

            self._run(
                [
                    self.bcftools,
                    "view",
                    "-R",
                    regions_bed,
                    "-Oz",
                    "-o",
                    region_vcf,
                    current,
                ],
                log,
            )

            current = region_vcf

        # ==============================================================
        # STEP 4
        # Genotype-level masking
        #
        # Low-quality individual calls become missing while preserving
        # the variant site for other samples.
        # ==============================================================

        mask_expression = self._build_genotype_mask_expression(
            current,
            min_genotype_dp,
            min_genotype_gq,
            genotype_mask_expr,
            log,
        )

        if mask_expression:
            genotype_qc_vcf = temporary("gtqc")

            command = [
                self.bcftools,
                "+setGT",
                current,
                "-Oz",
                "-o",
                genotype_qc_vcf,
                "--",
                "-t",
                "q",
                "-n",
                ".",
                "-i",
                mask_expression,
            ]

            self._run(command, log)
            current = genotype_qc_vcf

            self._emit(
                log,
                "Masked low-quality genotypes using expression: "
                f"{mask_expression}",
            )

        # ==============================================================
        # STEP 5
        # Recalculate genotype-derived INFO tags AFTER genotype masking
        # ==============================================================

        if fill_tags:
            tags = tuple(fill_tag_names or self.DEFAULT_FILL_TAGS)

            if not tags:
                raise BCFtoolsError(
                    "fill_tags=True but no tags were specified."
                )

            tags_vcf = temporary("tags")

            command = [
                self.bcftools,
                "+fill-tags",
                current,
                "-Oz",
                "-o",
                tags_vcf,
                "--",
                "-t",
                ",".join(tags),
            ]

            self._run(command, log)
            current = tags_vcf

        # ==============================================================
        # STEP 6
        # Optional soft site filtering
        #
        # Sites are kept but failing records receive FILTER annotation.
        # ==============================================================

        if soft_filter_expr and soft_filter_expr.strip():
            filter_name = (
                soft_filter_name.strip()
                if soft_filter_name
                else "PlantOmicsFilter"
            )

            soft_vcf = temporary("softfilter")

            command = [
                self.bcftools,
                "filter",
                "-e",
                soft_filter_expr.strip(),
                "-s",
                filter_name,
                "-Oz",
                "-o",
                soft_vcf,
                current,
            ]

            self._run(command, log)
            current = soft_vcf

        # ==============================================================
        # STEP 7
        # Hard site inclusion filter
        #
        # Backwards compatibility:
        # old `filter_expr` behaves as `site_include_expr`.
        # ==============================================================

        effective_site_expr: Optional[str] = None

        if site_include_expr and site_include_expr.strip():
            effective_site_expr = site_include_expr.strip()

        elif filter_expr and filter_expr.strip():
            effective_site_expr = filter_expr.strip()

        if effective_site_expr:
            hard_filtered_vcf = temporary("siteqc")

            command = [
                self.bcftools,
                "view",
                "-i",
                effective_site_expr,
                "-Oz",
                "-o",
                hard_filtered_vcf,
                current,
            ]

            self._run(command, log)
            current = hard_filtered_vcf

        # ==============================================================
        # STEP 8
        # Optionally retain only PASS/unfiltered records
        # ==============================================================

        if remove_filtered:
            pass_vcf = temporary("pass")

            command = [
                self.bcftools,
                "view",
                "-f",
                ".,PASS",
                "-Oz",
                "-o",
                pass_vcf,
                current,
            ]

            self._run(command, log)
            current = pass_vcf

        # ==============================================================
        # STEP 9
        # Complete missing IDs while preserving existing IDs
        # ==============================================================

        if set_id_from_fields:
            id_vcf = temporary("id")

            if preserve_existing_ids:
                set_id_format = "+%CHROM:%POS:%REF:%ALT"
            else:
                set_id_format = "%CHROM:%POS:%REF:%ALT"

            command = [
                self.bcftools,
                "annotate",
                "-I",
                set_id_format,
                "-Oz",
                "-o",
                id_vcf,
                current,
            ]

            self._run(command, log)
            current = id_vcf

        # ==============================================================
        # STEP 10
        # Final output
        # ==============================================================

        if compress_output:
            if current.endswith(".vcf.gz"):
                shutil.copyfile(current, final_path)

            else:
                self._run_to_file(
                    [
                        self.bgzip,
                        "-c",
                        current,
                    ],
                    final_path,
                    log,
                )

        else:
            if current.endswith(".vcf"):
                shutil.copyfile(current, final_path)

            else:
                self._run(
                    [
                        self.bcftools,
                        "view",
                        "-Ov",
                        "-o",
                        final_path,
                        current,
                    ],
                    log,
                )

        if not os.path.isfile(final_path):
            raise BCFtoolsError(
                "VCF preprocessing completed but final "
                f"output was not created: {final_path}"
            )

        if os.path.getsize(final_path) == 0:
            raise BCFtoolsError(f"Final VCF is empty: {final_path}")

        self._validate_readable_vcf(final_path, log)

        # ==============================================================
        # STEP 11
        # Index
        # ==============================================================

        if compress_output and index_output:
            self._index_vcf(final_path, log)

        elif index_output and not compress_output:
            self._emit(
                log,
                "WARN: index_output=True but final output is "
                "uncompressed; tabix indexing skipped.",
            )

        # ==============================================================
        # STEP 12
        # Statistics
        # ==============================================================

        stats_path: Optional[str] = None

        if generate_stats:
            candidate_stats = f"{out_prefix}.stats.txt"

            command = [
                self.bcftools,
                "stats",
                "-s",
                "-",
                final_path,
            ]

            try:
                self._run_to_file(
                    command,
                    candidate_stats,
                    log,
                )

            except Exception as exc:
                # Statistics are informative, not part of variant identity.
                # Never return a false path when generation failed.
                self._emit(
                    log,
                    "WARN: bcftools stats failed: "
                    f"{exc}",
                )

                if os.path.exists(candidate_stats):
                    try:
                        os.remove(candidate_stats)
                    except OSError:
                        pass

                stats_path = None

            else:
                if (
                    os.path.isfile(candidate_stats)
                    and os.path.getsize(candidate_stats) > 0
                ):
                    stats_path = candidate_stats
                else:
                    stats_path = None

        # ==============================================================
        # STEP 13
        # Temporary-file cleanup
        # ==============================================================

        if not keep_temps:
            final_realpath = os.path.realpath(final_path)

            for temporary_path in temporary_paths:
                if os.path.realpath(temporary_path) == final_realpath:
                    continue

                for candidate in (
                    temporary_path,
                    temporary_path + ".tbi",
                    temporary_path + ".csi",
                ):
                    if os.path.exists(candidate):
                        try:
                            os.remove(candidate)
                        except OSError:
                            pass

        self._emit(log, f"Final VCF: {final_path}")

        if stats_path:
            self._emit(log, f"Stats    : {stats_path}")

        return final_path, stats_path

    # ------------------------------------------------------------------
    # SNP/INDEL split
    # ------------------------------------------------------------------

    def split_vcf(
        self,
        input_vcf: str,
        out_prefix: Optional[str] = None,
        log: LogFn = print,
        regions_bed: Optional[str] = None,
    ) -> Dict[str, str]:
        """
        Split a VCF into:

            SNPs
            INDEL/other variants

        Returns:
            {
                "snps": <path>,
                "indels": <path>
            }
        """

        self.ensure_bins(log)

        input_vcf = self._validate_vcf(input_vcf)
        self._validate_readable_vcf(input_vcf, log)
        regions_bed = self._validate_regions(regions_bed)

        input_path = Path(input_vcf)

        if out_prefix is None or not str(out_prefix).strip():
            name = input_path.name

            if name.endswith(".vcf.gz"):
                stem = name[:-7]
            elif name.endswith(".vcf"):
                stem = name[:-4]
            elif name.endswith(".bcf"):
                stem = name[:-4]
            else:
                stem = input_path.stem

            out_prefix = str(input_path.parent / stem)

        else:
            out_prefix = str(Path(out_prefix).expanduser().resolve())

        output_dir = Path(out_prefix).parent
        output_dir.mkdir(parents=True, exist_ok=True)

        snps_out = f"{out_prefix}.snps.vcf.gz"
        indels_out = f"{out_prefix}.indels.vcf.gz"

        for output in (
            snps_out,
            indels_out,
            snps_out + ".tbi",
            indels_out + ".tbi",
        ):
            if os.path.exists(output):
                try:
                    os.remove(output)
                except OSError as exc:
                    raise BCFtoolsError(
                        f"Could not remove previous output: "
                        f"{output}\n{exc}"
                    ) from exc

        snp_command = [
            self.bcftools,
            "view",
            "-v",
            "snps",
        ]

        indel_command = [
            self.bcftools,
            "view",
            "-v",
            "indels,other",
        ]

        if regions_bed:
            snp_command += [
                "-R",
                regions_bed,
            ]

            indel_command += [
                "-R",
                regions_bed,
            ]

        snp_command += [
            "-Oz",
            "-o",
            snps_out,
            input_vcf,
        ]

        indel_command += [
            "-Oz",
            "-o",
            indels_out,
            input_vcf,
        ]

        self._run(snp_command, log)
        self._run(indel_command, log)

        for path in (
            snps_out,
            indels_out,
        ):
            if not os.path.isfile(path):
                raise BCFtoolsError(
                    f"Expected split VCF was not created: {path}"
                )

            self._validate_readable_vcf(path, log)
            self._index_vcf(path, log)

        self._emit(log, f"SNP VCF   : {snps_out}")
        self._emit(log, f"INDEL VCF : {indels_out}")

        return {
            "snps": snps_out,
            "indels": indels_out,
        }


__all__ = [
    "BCFtools",
    "BCFtoolsError",
]