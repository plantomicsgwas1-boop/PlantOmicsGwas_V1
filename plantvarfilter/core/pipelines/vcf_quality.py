"""
PlantOmicsGWAS Core Pipeline - VCF Quality Assessment

Workflow wrapper for the corrected VCF quality-assessment engine.

The scientific QC implementation remains in:
    plantvarfilter.vcf_quality.VCFQualityChecker

This wrapper only:
- resolves workflow inputs and configuration;
- validates file paths and parameter types;
- runs VCFQualityChecker;
- serializes reports safely;
- publishes stable workflow output keys.
"""

from __future__ import annotations

import json
import math
from pathlib import Path
from typing import Any, Optional

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.vcf_quality import QCThresholds, VCFQualityChecker


class VCFQualityPipelineError(RuntimeError):
    """Raised when the VCF quality workflow wrapper cannot complete safely."""


class VCFQualityStep(PipelineStep):
    step_id = "vcf_quality"
    name = "VCF Quality Assessment"
    description = (
        "Evaluate VCF structure, genotype completeness, variant composition, "
        "and descriptive quality-control metrics."
    )
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        input_vcf = context.get_input("filtered_vcf") or context.get_input("vcf")

        if not input_vcf:
            raise ValueError(
                "VCF Quality Assessment requires an explicit "
                "'filtered_vcf' or 'vcf' input."
            )

        input_vcf_path = Path(str(input_vcf)).expanduser().resolve()

        if not input_vcf_path.is_file():
            raise FileNotFoundError(f"VCF not found: {input_vcf_path}")

        if input_vcf_path.stat().st_size <= 0:
            raise ValueError(f"VCF is empty: {input_vcf_path}")

        qc_cfg = context.config.get("vcf_quality", {})

        if qc_cfg is None:
            qc_cfg = {}

        if not isinstance(qc_cfg, dict):
            raise ValueError(
                "Configuration section 'vcf_quality' must be a mapping."
            )

        max_sites_scan = self._get_positive_int(
            self._get_setting(context, qc_cfg, "max_sites_scan", 200_000),
            "max_sites_scan",
        )

        min_sites_required = self._get_nonnegative_int(
            self._get_setting(context, qc_cfg, "min_sites_required", 5_000),
            "min_sites_required",
        )

        max_distribution_values = self._get_positive_int(
            self._get_setting(
                context,
                qc_cfg,
                "max_distribution_values",
                25_000,
            ),
            "max_distribution_values",
        )

        random_seed = self._get_int(
            self._get_setting(context, qc_cfg, "random_seed", 42),
            "random_seed",
        )

        thresholds = QCThresholds(
            max_site_missingness=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_site_missingness",
                    None,
                ),
                "max_site_missingness",
            ),
            max_sample_missingness=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_sample_missingness",
                    None,
                ),
                "max_sample_missingness",
            ),
            min_dp_median=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "min_dp_median",
                    None,
                ),
                "min_dp_median",
            ),
            max_dp_median=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_dp_median",
                    None,
                ),
                "max_dp_median",
            ),
            min_gq_median=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "min_gq_median",
                    None,
                ),
                "min_gq_median",
            ),
            max_ab_deviation_mean=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_ab_deviation_mean",
                    None,
                ),
                "max_ab_deviation_mean",
            ),
            max_multiallelic_ratio=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_multiallelic_ratio",
                    None,
                ),
                "max_multiallelic_ratio",
            ),
            min_titv=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "min_titv",
                    None,
                ),
                "min_titv",
            ),
            max_titv=self._get_optional_float(
                self._get_setting(
                    context,
                    qc_cfg,
                    "max_titv",
                    None,
                ),
                "max_titv",
            ),
        )

        checker = VCFQualityChecker(
            max_sites_scan=max_sites_scan,
            min_sites_required=min_sites_required,
            thresholds=thresholds,
            max_distribution_values=max_distribution_values,
            random_seed=random_seed,
        )

        try:
            report = checker.evaluate(str(input_vcf_path), log_fn=print)
        except Exception as exc:
            raise VCFQualityPipelineError(
                f"VCF quality assessment failed for: {input_vcf_path}"
            ) from exc

        out_dir = Path(context.output_dir).expanduser().resolve() / "quality"
        out_dir.mkdir(parents=True, exist_ok=True)

        report_txt = out_dir / "vcf_quality_report.txt"
        report_json = out_dir / "vcf_quality_report.json"
        distributions_json = out_dir / "vcf_quality_distributions.json"

        try:
            report_text = checker.to_text(report, str(input_vcf_path))
            report_txt.write_text(report_text, encoding="utf-8")
        except Exception as exc:
            raise VCFQualityPipelineError(
                "Failed to write VCF quality text report."
            ) from exc

        if not report_txt.is_file() or report_txt.stat().st_size <= 0:
            raise VCFQualityPipelineError(
                f"VCF quality text report is missing or empty: {report_txt}"
            )

        report_payload = {
            "score": self._json_safe(report.score),
            "score_name": "genotype_completeness_score",
            "assessment_basis": self._json_safe(report.assessment_basis),
            "verdict": self._json_safe(report.verdict),
            "data_type": self._json_safe(report.data_type),
            "metrics": self._json_safe(report.metrics),
            "warnings": self._json_safe(report.warnings),
            "recommendations": self._json_safe(report.recommendations),
            "hard_fail_reasons": self._json_safe(report.hard_fail_reasons),
            "thresholds_configured": bool(thresholds.is_configured()),
            "distributions_available": bool(report.dists),
            "input_vcf": str(input_vcf_path),
            "max_sites_scan": max_sites_scan,
            "min_sites_required": min_sites_required,
            "max_distribution_values": max_distribution_values,
            "random_seed": random_seed,
        }

        try:
            with report_json.open("w", encoding="utf-8") as handle:
                json.dump(
                    report_payload,
                    handle,
                    indent=2,
                    ensure_ascii=False,
                    allow_nan=False,
                )
        except Exception as exc:
            raise VCFQualityPipelineError(
                "Failed to write VCF quality JSON report."
            ) from exc

        if not report_json.is_file() or report_json.stat().st_size <= 0:
            raise VCFQualityPipelineError(
                f"VCF quality JSON report is missing or empty: {report_json}"
            )

        distributions_path: Optional[Path] = None

        if report.dists:
            try:
                with distributions_json.open("w", encoding="utf-8") as handle:
                    json.dump(
                        self._json_safe(report.dists),
                        handle,
                        indent=2,
                        ensure_ascii=False,
                        allow_nan=False,
                    )
            except Exception as exc:
                raise VCFQualityPipelineError(
                    "Failed to write VCF quality distributions JSON."
                ) from exc

            if (
                not distributions_json.is_file()
                or distributions_json.stat().st_size <= 0
            ):
                raise VCFQualityPipelineError(
                    "VCF quality distributions output is missing or empty: "
                    f"{distributions_json}"
                )

            distributions_path = distributions_json

        self.add_output("quality_dir", str(out_dir))
        self.add_output("vcf_quality_report", str(report_txt.resolve()))
        self.add_output("vcf_quality_json", str(report_json.resolve()))

        if distributions_path is not None:
            self.add_output(
                "vcf_quality_distributions",
                str(distributions_path.resolve()),
            )

        self.add_output(
            "vcf_quality_score",
            self._json_safe(report.score),
        )

        self.add_output(
            "vcf_quality_verdict",
            self._json_safe(report.verdict),
        )

        self.add_output(
            "vcf_quality_data_type",
            self._json_safe(report.data_type),
        )

        self.add_output(
            "vcf_quality_assessment_basis",
            self._json_safe(report.assessment_basis),
        )

        if report.hard_fail_reasons:
            reasons = [
                str(reason)
                for reason in report.hard_fail_reasons[:3]
            ]

            self.result.message = (
                "VCF structural assessment failed: "
                + "; ".join(reasons)
            )

        elif report.verdict == "Descriptive":
            score_text = self._format_score(report.score)

            self.result.message = (
                "VCF QC completed. "
                f"Genotype completeness = {score_text}. "
                "No user-defined biological QC thresholds were applied."
            )

        elif report.verdict == "Caution":
            score_text = self._format_score(report.score)

            self.result.message = (
                "VCF QC completed with user-threshold warnings. "
                f"Genotype completeness = {score_text}."
            )

        else:
            score_text = self._format_score(report.score)

            self.result.message = (
                "VCF QC completed. "
                f"Genotype completeness = {score_text} "
                f"({report.verdict})."
            )

    @staticmethod
    def _get_setting(
        context: PipelineContext,
        config: dict,
        key: str,
        default: Any,
    ) -> Any:
        """
        Standard workflow precedence:

            explicit context input
            -> vcf_quality config section
            -> default
        """

        value = context.get_input(key)

        if value is not None:
            return value

        if key in config:
            return config[key]

        return default

    @staticmethod
    def _get_int(value: Any, key: str) -> int:
        try:
            return int(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"vcf_quality.{key} must be an integer."
            ) from exc

    @classmethod
    def _get_positive_int(
        cls,
        value: Any,
        key: str,
    ) -> int:
        parsed = cls._get_int(value, key)

        if parsed <= 0:
            raise ValueError(
                f"vcf_quality.{key} must be > 0."
            )

        return parsed

    @classmethod
    def _get_nonnegative_int(
        cls,
        value: Any,
        key: str,
    ) -> int:
        parsed = cls._get_int(value, key)

        if parsed < 0:
            raise ValueError(
                f"vcf_quality.{key} must be >= 0."
            )

        return parsed

    @staticmethod
    def _get_optional_float(
        value: Any,
        key: str,
    ) -> Optional[float]:
        if value is None or value == "":
            return None

        try:
            parsed = float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"vcf_quality.{key} must be numeric or null."
            ) from exc

        if not math.isfinite(parsed):
            raise ValueError(
                f"vcf_quality.{key} must be finite."
            )

        return parsed

    @staticmethod
    def _format_score(value: Any) -> str:
        try:
            score = float(value)
        except (TypeError, ValueError):
            return "NA"

        if not math.isfinite(score):
            return "NA"

        return f"{score:.1f}%"

    @classmethod
    def _json_safe(
        cls,
        value: Any,
    ) -> Any:
        if value is None:
            return None

        if isinstance(value, bool):
            return value

        if isinstance(value, int):
            return value

        if isinstance(value, float):
            return value if math.isfinite(value) else None

        if isinstance(value, str):
            return value

        if isinstance(value, Path):
            return str(value)

        if isinstance(value, dict):
            return {
                str(key): cls._json_safe(item)
                for key, item in value.items()
            }

        if isinstance(value, (list, tuple, set)):
            return [
                cls._json_safe(item)
                for item in value
            ]

        if hasattr(value, "item"):
            try:
                return cls._json_safe(value.item())
            except Exception:
                pass

        if hasattr(value, "tolist"):
            try:
                return cls._json_safe(value.tolist())
            except Exception:
                pass

        return str(value)


def create_step() -> VCFQualityStep:
    return VCFQualityStep()


__all__ = [
    "VCFQualityPipelineError",
    "VCFQualityStep",
    "create_step",
]