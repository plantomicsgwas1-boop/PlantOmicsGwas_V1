"""
PlantOmicsGWAS Compute Engine - Command Builder

Converts Compute Engine workflow steps into PlantOmicsGWAS CLI argv commands.

The builder does not execute commands and does not resolve external scientific
executables directly. It builds calls to the stable `plantomicsgwas` CLI.

Configuration is separated into:
    input                Input files / directories
    output               Output directories
    compute              Runtime settings such as threads/jobs
    tools                External executable configuration only
    reference            Reference-index settings
    fastq_qc             FASTQ QC settings
    alignment            Alignment settings
    bam_processing       BAM preprocessing settings
    variant_calling      Variant-calling settings
    vcf_processing       VCF preprocessing settings
    vcf_quality          VCF-QAScore settings
    annotation           Annotation settings
    gwas                 GWAS settings
    batch_gwas           Batch-GWAS settings
    genomic_prediction   Genomic-prediction settings
    ld_analysis          LD settings
    plots                GWAS plotting settings
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence


class CommandBuilderError(RuntimeError):
    """Raised when a workflow command cannot be built from the configuration."""


class CommandBuilder:
    def __init__(self, config: Mapping[str, Any]):
        if not isinstance(config, Mapping):
            raise CommandBuilderError("config must be a mapping.")

        self.config = dict(config)

        self.input = self._section("input")
        self.output = self._section("output")
        self.compute = self._section("compute")
        self.tools = self._section("tools")

        self.reference_cfg = self._section("reference")
        self.fastq_qc_cfg = self._section("fastq_qc")
        self.alignment_cfg = self._section("alignment")
        self.bam_cfg = self._section("bam_processing")
        self.variant_cfg = self._section("variant_calling")
        self.vcf_cfg = self._section("vcf_processing")
        self.vcf_quality_cfg = self._section("vcf_quality")
        self.annotation_cfg = self._section("annotation")
        self.gwas_cfg = self._section("gwas")
        self.batch_gwas_cfg = self._section("batch_gwas")
        self.prediction_cfg = self._section("genomic_prediction")
        self.ld_cfg = self._section("ld_analysis")
        self.plots_cfg = self._section("plots")

        self.output_dir = self._path_value(
            self.output.get("dir"),
            default="results",
        )

        self.logs_dir = self._path_value(
            self.output.get("logs_dir"),
            default=self.output_dir / "logs",
        )

        self.plots_dir = self._path_value(
            self.output.get("plots_dir"),
            default=self.output_dir / "plots",
        )

        try:
            threads = int(self.compute.get("threads", 1))
        except (TypeError, ValueError) as exc:
            raise CommandBuilderError("compute.threads must be an integer.") from exc

        if threads < 1:
            raise CommandBuilderError("compute.threads must be >= 1.")

        self.threads = threads

        cli_executable = self.config.get("cli_executable", "plantomicsgwas")
        if not cli_executable:
            raise CommandBuilderError("cli_executable cannot be empty.")

        self.cli_executable = str(cli_executable)

    def _section(self, name: str) -> Dict[str, Any]:
        value = self.config.get(name, {})

        if value is None:
            return {}

        if not isinstance(value, Mapping):
            raise CommandBuilderError(
                f"Configuration section '{name}' must be a mapping."
            )

        return dict(value)

    @staticmethod
    def _path_value(
        value: Any,
        default: Optional[str | Path] = None,
    ) -> Path:
        candidate = value if value not in (None, "") else default

        if candidate is None:
            raise CommandBuilderError("Required path value is missing.")

        return Path(str(candidate)).expanduser()

    def _get(
        self,
        key: str,
        default: Any = None,
    ) -> Any:
        if key in self.input and self.input[key] not in (None, ""):
            return self.input[key]

        if key in self.output and self.output[key] not in (None, ""):
            return self.output[key]

        return default

    def _require(
        self,
        key: str,
        *,
        aliases: Sequence[str] = (),
    ) -> Any:
        for candidate in (key, *aliases):
            value = self._get(candidate)

            if value not in (None, ""):
                return value

        names = ", ".join((key, *aliases))

        raise CommandBuilderError(
            f"Missing required configuration value: one of [{names}]"
        )

    @staticmethod
    def _as_bool(value: Any, default: bool = False) -> bool:
        if value is None:
            return default

        if isinstance(value, bool):
            return value

        if isinstance(value, int):
            if value in (0, 1):
                return bool(value)

        if isinstance(value, str):
            normalized = value.strip().lower()

            if normalized in {"1", "true", "yes", "on"}:
                return True

            if normalized in {"0", "false", "no", "off"}:
                return False

        raise CommandBuilderError(
            f"Invalid boolean value: {value!r}"
        )

    @staticmethod
    def _append_optional(
        command: List[str],
        flag: str,
        value: Any,
    ) -> None:
        if value not in (None, ""):
            command.extend([flag, str(value)])

    def _cli(self, subcommand: str) -> List[str]:
        return [self.cli_executable, subcommand]

    def build(self, step_id: str) -> Optional[List[str]]:
        builders = {
            "reference_indexing": self._reference_indexing,
            "fastq_qc": self._fastq_qc,
            "alignment": self._alignment,
            "bam_processing": self._bam_processing,
            "variant_calling": self._variant_calling,
            "bcftools_processing": self._bcftools_processing,
            "vcf_quality": self._vcf_quality,
            "annotation": self._annotation,
            "gwas": self._gwas,
            "batch_gwas": self._batch_gwas,
            "genomic_prediction": self._genomic_prediction,
            "ld_analysis": self._ld_analysis,
            "pav_matrix": self._pav_matrix,
            "vcf_pav": self._vcf_pav,
            "pangwas": self._pangwas,
            "pangwas_plots": self._pangwas_plots,
            "plots": self._plots,
        }

        builder = builders.get(step_id)

        if builder is None:
            return None

        return builder()

    # ------------------------------------------------------------------
    # Reference indexing
    # ------------------------------------------------------------------

    def _reference_indexing(self) -> List[str]:
        reference = self._require(
            "reference_fasta",
            aliases=("reference", "fasta"),
        )

        out_dir = self.output_dir / "reference_index"

        command = self._cli("ref-index")

        command.extend([
            "--fasta",
            str(reference),
            "--out",
            str(out_dir),
        ])

        if self._as_bool(
            self.reference_cfg.get("skip_minimap2"),
            False,
        ):
            command.append("--no-mmi")

        if self._as_bool(
            self.reference_cfg.get("skip_bowtie2"),
            False,
        ):
            command.append("--no-bt2")

        if self._as_bool(
            self.reference_cfg.get("skip_dictionary"),
            False,
        ):
            command.append("--no-dict")

        return command

    # ------------------------------------------------------------------
    # FASTQ QC
    # ------------------------------------------------------------------

    def _fastq_qc(self) -> List[str]:
        reads = self._resolve_reads()

        out_dir = self.output_dir / "fastq_qc"

        command = self._cli("fastq-qc")

        command.append("--reads")
        command.extend(reads)

        command.extend([
            "--platform",
            str(self.fastq_qc_cfg.get("platform", "illumina")),
            "--out",
            str(out_dir),
            "--sample-max",
            str(
                int(
                    self.fastq_qc_cfg.get(
                        "sample_max",
                        1_000_000,
                    )
                )
            ),
        ])

        if self._as_bool(
            self.fastq_qc_cfg.get("skip_fastqc"),
            False,
        ):
            command.append("--no-fastqc")

        return command

    def _resolve_reads(self) -> List[str]:
        reads_value = self._get("reads")

        if reads_value not in (None, ""):
            if isinstance(reads_value, (list, tuple)):
                reads = [
                    str(path)
                    for path in reads_value
                    if path not in (None, "")
                ]
            else:
                reads = [str(reads_value)]

        else:
            reads1 = self._get(
                "reads1",
                self._get("fastq_r1"),
            )

            reads2 = self._get(
                "reads2",
                self._get("fastq_r2"),
            )

            reads = []

            if reads1 not in (None, ""):
                reads.append(str(reads1))

            if reads2 not in (None, ""):
                reads.append(str(reads2))

        if not reads:
            raise CommandBuilderError(
                "FASTQ reads are required. Configure input.reads "
                "or input.reads1/input.reads2."
            )

        if len(reads) > 2:
            raise CommandBuilderError(
                "FASTQ QC/alignment supports one or two read files per command."
            )

        return reads

    # ------------------------------------------------------------------
    # Alignment
    # ------------------------------------------------------------------

    def _alignment(self) -> List[str]:
        reads = self._resolve_reads()

        reference = self._require(
            "reference_fasta",
            aliases=("reference", "fasta"),
        )

        out_dir = self.output_dir / "alignment"

        platform = str(
            self.alignment_cfg.get(
                "platform",
                "illumina",
            )
        )

        command = self._cli("align")

        command.extend([
            "--ref",
            str(reference),
            "--reads",
        ])

        command.extend(reads)

        command.extend([
            "--platform",
            platform,
            "--threads",
            str(self.threads),
            "--out",
            str(out_dir),
        ])

        self._append_optional(
            command,
            "--read-group",
            self.alignment_cfg.get("read_group"),
        )

        self._append_optional(
            command,
            "--prefix",
            self.alignment_cfg.get("prefix"),
        )

        if self._as_bool(
            self.alignment_cfg.get("keep_sam"),
            False,
        ):
            command.append("--keep-sam")

        return command

    # ------------------------------------------------------------------
    # BAM preprocessing
    # ------------------------------------------------------------------

    def _bam_processing(self) -> List[str]:
        bam = self._require(
            "bam",
            aliases=(
                "bam_file",
                "alignment_bam",
                "sorted_bam",
            ),
        )

        prefix = self.bam_cfg.get(
            "prefix",
            str(
                self.output_dir
                / "bam_processing"
                / "processed"
            ),
        )

        command = self._cli("preprocess-bam")

        command.extend([
            "--bam",
            str(bam),
            "--prefix",
            str(prefix),
            "--threads",
            str(self.threads),
        ])

        if self._as_bool(
            self.bam_cfg.get("remove_dups"),
            False,
        ):
            command.append("--remove-dups")

        if self._as_bool(
            self.bam_cfg.get("skip_stats"),
            False,
        ):
            command.append("--no-stats")

        if self._as_bool(
            self.bam_cfg.get("keep_temps"),
            False,
        ):
            command.append("--keep-temps")

        return command

    # ------------------------------------------------------------------
    # Variant calling
    # ------------------------------------------------------------------

    def _variant_calling(self) -> List[str]:
        bams = self._resolve_bams()

        reference = self._require(
            "reference_fasta",
            aliases=("reference", "fasta"),
        )

        out_prefix = self.variant_cfg.get(
            "out_prefix",
            str(
                self.output_dir
                / "variants"
                / "raw_variants"
            ),
        )

        command = self._cli("call")

        command.extend([
            "--ref",
            str(reference),
            "--bams",
        ])

        command.extend(bams)

        command.extend([
            "--out",
            str(out_prefix),
            "--threads",
            str(self.threads),
            "--min-baseq",
            str(
                int(
                    self.variant_cfg.get(
                        "min_baseq",
                        13,
                    )
                )
            ),
            "--min-mapq",
            str(
                int(
                    self.variant_cfg.get(
                        "min_mapq",
                        20,
                    )
                )
            ),
            "--ploidy",
            str(
                int(
                    self.variant_cfg.get(
                        "ploidy",
                        2,
                    )
                )
            ),
        ])

        self._append_optional(
            command,
            "--regions",
            self.variant_cfg.get(
                "regions",
                self._get("regions_bed"),
            ),
        )

        if self._as_bool(
            self.variant_cfg.get(
                "split_after_calling"
            ),
            False,
        ):
            command.append("--split")

        return command

    def _resolve_bams(self) -> List[str]:
        value = self._get("bams")

        if value not in (None, ""):
            if isinstance(value, (list, tuple)):
                bams = [
                    str(path)
                    for path in value
                    if path not in (None, "")
                ]
            else:
                bams = [str(value)]

        else:
            single = self._get(
                "bam",
                self._get(
                    "sorted_bam",
                    self._get("bam_file"),
                ),
            )

            bams = (
                [str(single)]
                if single not in (None, "")
                else []
            )

        if not bams:
            raise CommandBuilderError(
                "Variant calling requires input.bams or input.bam."
            )

        return bams

    # ------------------------------------------------------------------
    # VCF preprocessing
    # ------------------------------------------------------------------

    def _bcftools_processing(self) -> List[str]:
        raw_vcf = self._get(
            "raw_vcf",
            str(
                self.output_dir
                / "variants"
                / "raw_variants.vcf.gz"
            ),
        )

        out_prefix = self.vcf_cfg.get(
            "out_prefix",
            str(
                self.output_dir
                / "variants"
                / "filtered_variants"
            ),
        )

        command = self._cli("vcf-prep")

        command.extend([
            "--vcf",
            str(raw_vcf),
            "--out",
            str(out_prefix),
        ])

        self._append_optional(
            command,
            "--ref",
            self._get("reference_fasta"),
        )

        self._append_optional(
            command,
            "--regions",
            self.vcf_cfg.get(
                "regions",
                self._get("regions_bed"),
            ),
        )

        self._append_optional(
            command,
            "--filter-expr",
            self.vcf_cfg.get("filter_expr"),
        )

        flag_map = (
            ("no_split_multi", "--no-split-multi"),
            ("no_left_align", "--no-left-align"),
            ("no_sort", "--no-sort"),
            ("no_set_id", "--no-set-id"),
            ("remove_filtered", "--remove-filtered"),
            ("no_index", "--no-index"),
            ("keep_temps", "--keep-temps"),
            ("fill_tags", "--fill-tags"),
        )

        for key, flag in flag_map:
            if self._as_bool(
                self.vcf_cfg.get(key),
                False,
            ):
                command.append(flag)

        return command

    # ------------------------------------------------------------------
    # VCF quality
    # ------------------------------------------------------------------

    def _vcf_quality(self) -> List[str]:
        filtered_vcf = self._get(
            "filtered_vcf",
            str(
                self.output_dir
                / "variants"
                / "filtered_variants.vcf.gz"
            ),
        )

        out_json = self.vcf_quality_cfg.get(
            "out_json",
            str(
                self.output_dir
                / "quality"
                / "vcf_qc.json"
            ),
        )

        command = self._cli("vcf-qc")

        command.extend([
            "--vcf",
            str(filtered_vcf),
            "--out-json",
            str(out_json),
        ])

        self._append_optional(
            command,
            "--out-text",
            self.vcf_quality_cfg.get("out_text"),
        )

        command.extend([
            "--max-sites",
            str(
                int(
                    self.vcf_quality_cfg.get(
                        "max_sites",
                        200_000,
                    )
                )
            ),
            "--min-sites",
            str(
                int(
                    self.vcf_quality_cfg.get(
                        "min_sites",
                        5_000,
                    )
                )
            ),
        ])

        return command

    # ------------------------------------------------------------------
    # Annotation
    # ------------------------------------------------------------------

    def _annotation(self) -> List[str]:
        gwas_csv = self._get(
            "gwas_csv",
            str(
                self.output_dir
                / "gwas"
                / "gwas_results.csv"
            ),
        )

        gtf = self._require(
            "gtf_file",
            aliases=("gff_file", "annotation_file"),
        )

        out_csv = self.annotation_cfg.get(
            "out",
            str(
                self.output_dir
                / "annotation"
                / "annotated_gwas.csv"
            ),
        )

        command = self._cli("annotate")

        command.extend([
            "--gwas-csv",
            str(gwas_csv),
            "--gtf",
            str(gtf),
            "--out",
            str(out_csv),
            "--window-kb",
            str(
                int(
                    self.annotation_cfg.get(
                        "window_kb",
                        50,
                    )
                )
            ),
            "--chr-col",
            str(
                self.annotation_cfg.get(
                    "chr_col",
                    "Chr",
                )
            ),
            "--pos-col",
            str(
                self.annotation_cfg.get(
                    "pos_col",
                    "ChrPos",
                )
            ),
        ])

        return command

    # ------------------------------------------------------------------
    # GWAS
    # ------------------------------------------------------------------

    def _gwas(self) -> List[str]:
        bed = self._require(
            "bed",
            aliases=(
                "bed_file",
                "plink_bed",
                "plink_prefix",
            ),
        )

        phenotype = self._require(
            "phenotype_file",
            aliases=("pheno", "phenotype"),
        )

        algorithm = str(
            self.gwas_cfg.get(
                "algorithm",
                self.gwas_cfg.get(
                    "method",
                    "FaST-LMM",
                ),
            )
        )

        aliases = {
            "fastlmm": "FaST-LMM",
            "fast-lmm": "FaST-LMM",
            "linear": "Linear regression",
            "linear_regression": "Linear regression",
            "random_forest": "RandomForest",
            "randomforest": "RandomForest",
            "xgboost": "XGBoost",
            "ridge": "Ridge",
            "glm": "GLM-PLINK2",
            "plink2": "GLM-PLINK2",
            "glm-plink2": "GLM-PLINK2",
            "saige": "SAIGE",
        }

        algorithm = aliases.get(
            algorithm.strip().lower(),
            algorithm,
        )

        allowed = {
            "FaST-LMM",
            "Linear regression",
            "RandomForest",
            "XGBoost",
            "Ridge",
            "GLM-PLINK2",
            "SAIGE",
        }

        if algorithm not in allowed:
            raise CommandBuilderError(
                f"Unsupported GWAS algorithm: {algorithm}"
            )

        out_dir = self.output_dir / "gwas"

        command = self._cli("gwas")

        command.extend([
            "--bed",
            str(bed),
            "--pheno",
            str(phenotype),
            "--algo",
            algorithm,
            "--out",
            str(out_dir),
        ])

        self._append_optional(
            command,
            "--cov",
            self._get(
                "covariates_file",
                self._get("cov_file"),
            ),
        )

        self._append_optional(
            command,
            "--kinship",
            self._get("kinship_file"),
        )

        command.extend([
            "--gb-goal",
            str(
                int(
                    self.gwas_cfg.get(
                        "gb_goal",
                        self.compute.get(
                            "gb_goal",
                            0,
                        ),
                    )
                )
            ),
            "--test-size",
            str(
                float(
                    self.gwas_cfg.get(
                        "test_size",
                        0.3,
                    )
                )
            ),
            "--estimators",
            str(
                int(
                    self.gwas_cfg.get(
                        "estimators",
                        200,
                    )
                )
            ),
            "--models",
            str(
                int(
                    self.gwas_cfg.get(
                        "models",
                        1,
                    )
                )
            ),
            "--max-depth",
            str(
                int(
                    self.gwas_cfg.get(
                        "max_depth",
                        3,
                    )
                )
            ),
            "--alpha",
            str(
                float(
                    self.gwas_cfg.get(
                        "alpha",
                        1.0,
                    )
                )
            ),
            "--jobs",
            str(
                int(
                    self.gwas_cfg.get(
                        "jobs",
                        self.compute.get(
                            "jobs",
                            -1,
                        ),
                    )
                )
            ),
            "--aggregation",
            str(
                self.gwas_cfg.get(
                    "aggregation",
                    "sum",
                )
            ),
        ])

        if self._as_bool(
            self.gwas_cfg.get("no_plots"),
            False,
        ):
            command.append("--no-plots")

        self._append_optional(
            command,
            "--plot-limit",
            self.gwas_cfg.get("plot_limit"),
        )

        self._append_optional(
            command,
            "--region",
            self.gwas_cfg.get("region"),
        )

        self._append_optional(
            command,
            "--title-suffix",
            self.gwas_cfg.get("title_suffix"),
        )

        return command

    # ------------------------------------------------------------------
    # Batch GWAS
    # ------------------------------------------------------------------

    def _batch_gwas(self) -> List[str]:
        bed = self._require(
            "bed",
            aliases=(
                "bed_file",
                "plink_bed",
                "plink_prefix",
            ),
        )

        phenotype = self._require(
            "phenotype_file",
            aliases=("pheno", "phenotype"),
        )

        algorithm = str(
            self.batch_gwas_cfg.get(
                "algorithm",
                self.gwas_cfg.get(
                    "algorithm",
                    "FaST-LMM",
                ),
            )
        )

        algorithm_aliases = {
            "fastlmm": "FaST-LMM",
            "fast-lmm": "FaST-LMM",
            "linear": "Linear regression",
            "linear_regression": "Linear regression",
            "random_forest": "RandomForest",
            "randomforest": "RandomForest",
            "xgboost": "XGBoost",
            "ridge": "Ridge",
            "glm": "GLM-PLINK2",
            "plink2": "GLM-PLINK2",
            "glm-plink2": "GLM-PLINK2",
            "saige": "SAIGE",
        }

        algorithm = algorithm_aliases.get(
            algorithm.strip().lower(),
            algorithm,
        )

        out_dir = self.output_dir / "batch_gwas"

        command = self._cli("batch-gwas")

        command.extend([
            "--bed",
            str(bed),
            "--pheno",
            str(phenotype),
            "--algo",
            algorithm,
            "--out",
            str(out_dir),
            "--jobs",
            str(
                int(
                    self.batch_gwas_cfg.get(
                        "jobs",
                        self.compute.get(
                            "jobs",
                            -1,
                        ),
                    )
                )
            ),
            "--gb-goal",
            str(
                int(
                    self.batch_gwas_cfg.get(
                        "gb_goal",
                        self.compute.get(
                            "gb_goal",
                            0,
                        ),
                    )
                )
            ),
            "--test-size",
            str(
                float(
                    self.batch_gwas_cfg.get(
                        "test_size",
                        0.3,
                    )
                )
            ),
            "--estimators",
            str(
                int(
                    self.batch_gwas_cfg.get(
                        "estimators",
                        200,
                    )
                )
            ),
            "--models",
            str(
                int(
                    self.batch_gwas_cfg.get(
                        "models",
                        1,
                    )
                )
            ),
            "--max-depth",
            str(
                int(
                    self.batch_gwas_cfg.get(
                        "max_depth",
                        3,
                    )
                )
            ),
            "--aggregation",
            str(
                self.batch_gwas_cfg.get(
                    "aggregation",
                    "sum",
                )
            ),
        ])

        self._append_optional(
            command,
            "--cov",
            self._get(
                "covariates_file",
                self._get("cov_file"),
            ),
        )

        self._append_optional(
            command,
            "--snp-limit",
            self.batch_gwas_cfg.get("snp_limit"),
        )

        return command

    # ------------------------------------------------------------------
    # Genomic prediction
    # ------------------------------------------------------------------

    def _genomic_prediction(self) -> List[str]:
        bed = self._require(
            "bed",
            aliases=(
                "bed_file",
                "plink_bed",
                "plink_prefix",
            ),
        )

        phenotype = self._require(
            "phenotype_file",
            aliases=("pheno", "phenotype"),
        )

        model = str(
            self.prediction_cfg.get(
                "model",
                "RandomForest",
            )
        )

        model_aliases = {
            "lmm": "LMM",
            "gp_lmm": "LMM",
            "random_forest": "RandomForest",
            "randomforest": "RandomForest",
            "rf": "RandomForest",
            "xgboost": "XGBoost",
            "xgb": "XGBoost",
            "ridge": "Ridge",
        }

        model = model_aliases.get(
            model.strip().lower(),
            model,
        )

        allowed = {
            "LMM",
            "RandomForest",
            "XGBoost",
            "Ridge",
        }

        if model not in allowed:
            raise CommandBuilderError(
                f"Unsupported genomic-prediction model: {model}"
            )

        out_dir = self.output_dir / "prediction"

        command = self._cli("predict")

        command.extend([
            "--bed",
            str(bed),
            "--pheno",
            str(phenotype),
            "--model",
            model,
            "--out",
            str(out_dir),
            "--test-size",
            str(
                float(
                    self.prediction_cfg.get(
                        "test_size",
                        0.3,
                    )
                )
            ),
            "--estimators",
            str(
                int(
                    self.prediction_cfg.get(
                        "estimators",
                        200,
                    )
                )
            ),
            "--models",
            str(
                int(
                    self.prediction_cfg.get(
                        "models",
                        5,
                    )
                )
            ),
            "--alpha",
            str(
                float(
                    self.prediction_cfg.get(
                        "alpha",
                        1.0,
                    )
                )
            ),
            "--jobs",
            str(
                int(
                    self.prediction_cfg.get(
                        "jobs",
                        self.compute.get(
                            "jobs",
                            -1,
                        ),
                    )
                )
            ),
        ])

        self._append_optional(
            command,
            "--out-name",
            self.prediction_cfg.get("out_name"),
        )

        if self._as_bool(
            self.prediction_cfg.get("no_plots"),
            False,
        ):
            command.append("--no-plots")

        return command

    # ------------------------------------------------------------------
    # LD
    # ------------------------------------------------------------------

    def _ld_analysis(self) -> List[str]:
        bed = self._get(
            "bed",
            self._get(
                "bed_file",
                self._get("plink_prefix"),
            ),
        )

        vcf = self._get("filtered_vcf")

        if not bed and not vcf:
            raise CommandBuilderError(
                "LD analysis requires either PLINK BED/prefix or filtered_vcf."
            )

        out_prefix = self.ld_cfg.get(
            "out_prefix",
            str(
                self.output_dir
                / "ld"
                / "ld_decay"
            ),
        )

        command = self._cli("ld-decay")

        if bed:
            command.extend([
                "--bed",
                str(bed),
            ])
        else:
            command.extend([
                "--vcf",
                str(vcf),
            ])

        command.extend([
            "--out",
            str(out_prefix),
            "--window-kb",
            str(
                int(
                    self.ld_cfg.get(
                        "window_kb",
                        500,
                    )
                )
            ),
            "--window-snps",
            str(
                int(
                    self.ld_cfg.get(
                        "window_snps",
                        5000,
                    )
                )
            ),
            "--max-dist-kb",
            str(
                int(
                    self.ld_cfg.get(
                        "max_dist_kb",
                        1000,
                    )
                )
            ),
            "--min-r2",
            str(
                float(
                    self.ld_cfg.get(
                        "min_r2",
                        0.1,
                    )
                )
            ),
        ])

        self._append_optional(
            command,
            "--region",
            self.ld_cfg.get("region"),
        )

        self._append_optional(
            command,
            "--keep-samples",
            self.ld_cfg.get("keep_samples"),
        )

        return command

    # ------------------------------------------------------------------
    # Pangenome placeholders
    #
    # These remain None intentionally because their exact Compute Engine
    # dependency/output contract must be represented by the pangenome
    # workflow rather than guessed here.
    # ------------------------------------------------------------------

    def _pav_matrix(self) -> Optional[List[str]]:
        return None

    def _vcf_pav(self) -> Optional[List[str]]:
        return None

    def _pangwas(self) -> Optional[List[str]]:
        return None

    def _pangwas_plots(self) -> Optional[List[str]]:
        return None

    # ------------------------------------------------------------------
    # GWAS plots
    # ------------------------------------------------------------------

    def _plots(self) -> List[str]:
        gwas_csv = self._get(
            "gwas_csv",
            str(
                self.output_dir
                / "gwas"
                / "gwas_results.csv"
            ),
        )

        command = self._cli("gwas-plot")

        command.extend([
            "--gwas-csv",
            str(gwas_csv),
            "--out",
            str(self.plots_dir),
            "--algo",
            str(
                self.plots_cfg.get(
                    "algorithm",
                    self.gwas_cfg.get(
                        "algorithm",
                        "FaST-LMM",
                    ),
                )
            ),
        ])

        self._append_optional(
            command,
            "--limit",
            self.plots_cfg.get("limit"),
        )

        self._append_optional(
            command,
            "--region",
            self.plots_cfg.get("region"),
        )

        self._append_optional(
            command,
            "--title-suffix",
            self.plots_cfg.get("title_suffix"),
        )

        return command


def build_command(
    step_id: str,
    config: Mapping[str, Any],
) -> Optional[List[str]]:
    return CommandBuilder(config).build(step_id)


__all__ = [
    "CommandBuilderError",
    "CommandBuilder",
    "build_command",
]