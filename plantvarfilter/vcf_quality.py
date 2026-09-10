"""
PlantOmicsGWAS - VCF Quality Assessment

Context-aware, ploidy-aware VCF quality diagnostics.

This module intentionally separates:

1. Structural VCF validity
2. Descriptive genotype/variant QC metrics
3. User-configurable QC warnings
4. Data completeness reporting

It does NOT assume universal biological thresholds for:
- Ti/Tv
- SNP/indel ratio
- MAF
- sequencing depth
- genotype quality
- multiallelic rate

The legacy ``score`` field is retained for API compatibility, but it now
represents genotype-data completeness only. It must not be interpreted as
a universal biological VCF quality score.
"""

from __future__ import annotations

import gzip
import math
import os
import random
import re
import statistics as stats
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple


DNA = {"A", "C", "G", "T"}

_GT_SPLIT_RE = re.compile(r"[\/|]")
_BREAKEND_RE = re.compile(r"[\[\]]")


# ======================================================================
# Data models
# ======================================================================

@dataclass
class QCThresholds:
    """
    Optional user-defined QC thresholds.

    All thresholds default to ``None`` because no single set of QC cutoffs
    is appropriate for every plant species, population, ploidy, sequencing
    design, or downstream analysis.

    These thresholds generate warnings only. They do not silently filter
    the VCF.
    """

    max_site_missingness: Optional[float] = None
    max_sample_missingness: Optional[float] = None

    min_dp_median: Optional[float] = None
    max_dp_median: Optional[float] = None
    min_gq_median: Optional[float] = None

    max_ab_deviation_mean: Optional[float] = None

    max_multiallelic_ratio: Optional[float] = None

    min_titv: Optional[float] = None
    max_titv: Optional[float] = None

    def validate(self) -> None:
        fraction_fields = (
            "max_site_missingness",
            "max_sample_missingness",
            "max_ab_deviation_mean",
            "max_multiallelic_ratio",
        )

        for name in fraction_fields:
            value = getattr(self, name)

            if value is not None and not 0.0 <= float(value) <= 1.0:
                raise ValueError(
                    f"{name} must be between 0 and 1."
                )

        nonnegative_fields = (
            "min_dp_median",
            "max_dp_median",
            "min_gq_median",
            "min_titv",
            "max_titv",
        )

        for name in nonnegative_fields:
            value = getattr(self, name)

            if value is not None and float(value) < 0.0:
                raise ValueError(
                    f"{name} must be >= 0."
                )

        if (
            self.min_dp_median is not None
            and self.max_dp_median is not None
            and float(self.min_dp_median) > float(self.max_dp_median)
        ):
            raise ValueError(
                "min_dp_median cannot be greater than max_dp_median."
            )

        if (
            self.min_titv is not None
            and self.max_titv is not None
            and float(self.min_titv) > float(self.max_titv)
        ):
            raise ValueError(
                "min_titv cannot be greater than max_titv."
            )

    def is_configured(self) -> bool:
        return any(
            value is not None
            for value in self.__dict__.values()
        )


@dataclass
class VCFQualityReport:
    """
    Result returned by :class:`VCFQualityChecker`.

    ``score`` is retained for backward compatibility. In this corrected
    implementation it represents genotype completeness rather than an
    arbitrary universal biological quality score.
    """

    score: float
    verdict: str
    metrics: Dict[str, Any]
    recommendations: List[str]
    hard_fail_reasons: List[str]
    dists: Optional[Dict[str, List[float]]] = None
    data_type: Optional[str] = None

    warnings: List[str] = field(default_factory=list)
    assessment_basis: str = "genotype_completeness"


@dataclass
class _VCFInspection:
    total_sites: int
    samples: List[str]
    hard_fail_reasons: List[str]
    warnings: List[str]
    contig_count: int
    has_format_definition: bool
    has_chrom_header: bool


# ======================================================================
# Bounded distribution sampler
# ======================================================================

class _ReservoirSampler:
    """
    Fixed-memory reservoir sampler.

    This allows the module to provide representative distributions for
    plotting without retaining every DP/GQ/AB value in memory.
    """

    def __init__(
        self,
        max_items: int,
        seed: int,
    ) -> None:
        if max_items <= 0:
            raise ValueError(
                "Reservoir size must be > 0."
            )

        self.max_items = int(max_items)
        self._rng = random.Random(seed)
        self._items: List[float] = []
        self._seen = 0

    @property
    def seen(self) -> int:
        return self._seen

    def add(
        self,
        value: float,
    ) -> None:
        value = float(value)

        if not math.isfinite(value):
            return

        self._seen += 1

        if len(self._items) < self.max_items:
            self._items.append(value)
            return

        index = self._rng.randrange(self._seen)

        if index < self.max_items:
            self._items[index] = value

    def values(self) -> List[float]:
        return list(self._items)


# ======================================================================
# Main checker
# ======================================================================

class VCFQualityChecker:
    """
    Assess a genotype VCF without imposing universal plant-QC cutoffs.

    Parameters
    ----------
    max_sites_scan
        Maximum number of variant records used for detailed genotype-level
        QC. When the VCF is larger, sites are sampled systematically across
        the full file rather than taking only the first N variants.

    min_sites_required
        Minimum preferred site count for downstream genome-wide analyses.
        Falling below this value generates a contextual warning only; it
        does not make the VCF intrinsically invalid.

    thresholds
        Optional user-defined QC thresholds. These produce warnings but
        never modify the VCF.

    max_distribution_values
        Maximum number of values retained for each plotting distribution.

    random_seed
        Seed used by bounded reservoir sampling of genotype-level values.
    """

    def __init__(
        self,
        max_sites_scan: int = 200_000,
        min_sites_required: int = 5_000,
        thresholds: Optional[QCThresholds] = None,
        max_distribution_values: int = 25_000,
        random_seed: int = 42,
    ) -> None:
        self.max_sites_scan = int(max_sites_scan)
        self.min_sites_required = int(min_sites_required)
        self.max_distribution_values = int(max_distribution_values)
        self.random_seed = int(random_seed)

        if self.max_sites_scan <= 0:
            raise ValueError(
                "max_sites_scan must be > 0."
            )

        if self.min_sites_required < 0:
            raise ValueError(
                "min_sites_required must be >= 0."
            )

        if self.max_distribution_values <= 0:
            raise ValueError(
                "max_distribution_values must be > 0."
            )

        self.thresholds = thresholds or QCThresholds()
        self.thresholds.validate()

    # ==================================================================
    # Public API
    # ==================================================================

    def evaluate(
        self,
        vcf_path: str,
        log_fn=print,
    ) -> VCFQualityReport:
        """
        Evaluate VCF structure and descriptive genotype QC.

        No filtering is performed.
        """

        vcf_path = str(
            Path(vcf_path).expanduser()
        )

        inspection = self._inspect_vcf(
            vcf_path,
            log_fn=log_fn,
        )

        if inspection.hard_fail_reasons:
            return VCFQualityReport(
                score=0.0,
                verdict="Fail",
                metrics={
                    "total_sites": inspection.total_sites,
                    "samples": len(inspection.samples),
                },
                recommendations=[],
                hard_fail_reasons=inspection.hard_fail_reasons,
                dists=None,
                data_type=None,
                warnings=inspection.warnings,
                assessment_basis="structural_failure",
            )

        (
            metrics,
            distributions,
            data_type,
            scan_warnings,
        ) = self._scan_features(
            vcf_path=vcf_path,
            inspection=inspection,
            log_fn=log_fn,
        )

        warnings = (
            inspection.warnings
            + scan_warnings
        )

        recommendations = (
            self._build_recommendations(
                metrics
            )
        )

        threshold_warnings = (
            self._evaluate_thresholds(
                metrics
            )
        )

        warnings.extend(
            threshold_warnings
        )

        completeness_score = (
            self._completeness_score(
                metrics
            )
        )

        if self.thresholds.is_configured():
            verdict = (
                "Caution"
                if threshold_warnings
                else "Pass"
            )
        else:
            verdict = "Descriptive"

        return VCFQualityReport(
            score=completeness_score,
            verdict=verdict,
            metrics=metrics,
            recommendations=recommendations,
            hard_fail_reasons=[],
            dists=distributions,
            data_type=data_type,
            warnings=warnings,
            assessment_basis="genotype_completeness",
        )

    def to_text(
        self,
        report: VCFQualityReport,
        vcf_path: Optional[str] = None,
    ) -> str:
        """
        Render a human-readable QC report.
        """

        lines: List[str] = []

        if vcf_path:
            lines.append(
                f"VCF: {vcf_path}"
            )

        lines.append(
            "Genotype completeness score: "
            f"{report.score:.1f}/100"
        )

        lines.append(
            f"Assessment: {report.verdict}"
        )

        lines.append(
            f"Assessment basis: {report.assessment_basis}"
        )

        if "samples" in report.metrics:
            lines.append(
                f"Samples: {int(report.metrics['samples'])}"
            )

        if "total_sites" in report.metrics:
            lines.append(
                f"Total variant records: "
                f"{int(report.metrics['total_sites'])}"
            )

        if "sites_scanned" in report.metrics:
            lines.append(
                f"Sites used for detailed QC: "
                f"{int(report.metrics['sites_scanned'])}"
            )

        if report.data_type:
            lines.append(
                f"Variant composition: {report.data_type}"
            )

        if report.hard_fail_reasons:
            lines.append("")
            lines.append(
                "Structural failures:"
            )

            for reason in report.hard_fail_reasons:
                lines.append(
                    f"- {reason}"
                )

        if report.warnings:
            lines.append("")
            lines.append(
                "Warnings:"
            )

            for warning in report.warnings:
                lines.append(
                    f"- {warning}"
                )

        lines.append("")
        lines.append(
            "Recommendations:"
        )

        if report.recommendations:
            for recommendation in report.recommendations:
                lines.append(
                    f"- {recommendation}"
                )
        else:
            lines.append(
                "- None."
            )

        lines.append("")
        lines.append(
            "Metrics:"
        )

        headline = (
            "samples",
            "total_sites",
            "sites_scanned",
            "scan_fraction",
            "snps",
            "indels",
            "mnvs",
            "svs",
            "other_variants",
            "multiallelic",
            "multiallelic_ratio",
            "titv",
            "site_missing_mean",
            "site_missing_p90",
            "sample_missing_mean",
            "sample_missing_p90",
            "dp_median",
            "dp_p10",
            "dp_p90",
            "gq_median",
            "gq_p10",
            "gq_p90",
            "ab_dev_mean",
            "ab_dev_p90",
            "ploidy_min",
            "ploidy_median",
            "ploidy_max",
            "partial_missing_genotypes",
        )

        shown = set()

        for key in headline:
            if key not in report.metrics:
                continue

            lines.append(
                f"{key:>28}: "
                f"{self._format_metric(report.metrics[key])}"
            )

            shown.add(key)

        for key in sorted(report.metrics):
            if key in shown:
                continue

            lines.append(
                f"{key:>28}: "
                f"{self._format_metric(report.metrics[key])}"
            )

        return "\n".join(lines)

    # ==================================================================
    # First pass: structural inspection
    # ==================================================================

    def _inspect_vcf(
        self,
        vcf_path: str,
        log_fn,
    ) -> _VCFInspection:
        hard_fail_reasons: List[str] = []
        warnings: List[str] = []

        if not os.path.exists(vcf_path):
            return _VCFInspection(
                total_sites=0,
                samples=[],
                hard_fail_reasons=[
                    f"VCF file not found: {vcf_path}"
                ],
                warnings=[],
                contig_count=0,
                has_format_definition=False,
                has_chrom_header=False,
            )

        if not os.path.isfile(vcf_path):
            return _VCFInspection(
                total_sites=0,
                samples=[],
                hard_fail_reasons=[
                    f"VCF path is not a file: {vcf_path}"
                ],
                warnings=[],
                contig_count=0,
                has_format_definition=False,
                has_chrom_header=False,
            )

        samples: List[str] = []
        contig_count = 0
        has_format_definition = False
        has_chrom_header = False
        total_sites = 0

        try:
            with self._opener(
                vcf_path
            ) as handle:
                for line_number, line in enumerate(
                    handle,
                    start=1,
                ):
                    if line.startswith(
                        "##contig="
                    ):
                        contig_count += 1
                        continue

                    if line.startswith(
                        "##FORMAT="
                    ):
                        has_format_definition = True
                        continue

                    if line.startswith(
                        "#CHROM"
                    ):
                        has_chrom_header = True

                        columns = (
                            line.rstrip("\n")
                            .split("\t")
                        )

                        if len(columns) < 8:
                            hard_fail_reasons.append(
                                "#CHROM header contains fewer "
                                "than 8 required VCF columns."
                            )
                            continue

                        if len(columns) >= 10:
                            samples = columns[9:]

                            empty_sample_ids = [
                                i
                                for i, sample in enumerate(samples)
                                if not sample.strip()
                            ]

                            if empty_sample_ids:
                                hard_fail_reasons.append(
                                    "VCF contains empty sample IDs."
                                )

                            duplicates = (
                                self._duplicates(samples)
                            )

                            if duplicates:
                                hard_fail_reasons.append(
                                    "Duplicate sample IDs detected: "
                                    + ", ".join(
                                        duplicates[:10]
                                    )
                                )

                        continue

                    if line.startswith("#"):
                        continue

                    if not line.strip():
                        continue

                    total_sites += 1

        except (
            OSError,
            EOFError,
            UnicodeDecodeError,
        ) as exc:
            hard_fail_reasons.append(
                f"Unable to read VCF: {exc}"
            )

        if not has_chrom_header:
            hard_fail_reasons.append(
                "Missing #CHROM header line."
            )

        if not samples:
            hard_fail_reasons.append(
                "No genotype samples detected. "
                "This QC module requires a sample-level genotype VCF."
            )

        if total_sites == 0:
            hard_fail_reasons.append(
                "VCF contains no variant records."
            )

        if contig_count == 0:
            warnings.append(
                "No ##contig declarations were found. "
                "The VCF may still be readable, but explicit contig "
                "metadata is recommended for reproducibility."
            )

        if not has_format_definition:
            warnings.append(
                "No ##FORMAT declarations were found in the header. "
                "Genotype fields will be interpreted from record-level "
                "FORMAT strings when possible."
            )

        if (
            total_sites > 0
            and total_sites < self.min_sites_required
        ):
            warnings.append(
                f"The VCF contains {total_sites} variant records, "
                f"below the configured preferred minimum of "
                f"{self.min_sites_required}. This is not an intrinsic "
                "quality failure; suitability depends on the study "
                "design and downstream analysis."
            )

        self._log(
            log_fn,
            f"VCF inspection: {len(samples)} samples, "
            f"{total_sites} variant records.",
        )

        return _VCFInspection(
            total_sites=total_sites,
            samples=samples,
            hard_fail_reasons=hard_fail_reasons,
            warnings=warnings,
            contig_count=contig_count,
            has_format_definition=has_format_definition,
            has_chrom_header=has_chrom_header,
        )

    # ==================================================================
    # Second pass: representative detailed QC scan
    # ==================================================================

    def _scan_features(
        self,
        vcf_path: str,
        inspection: _VCFInspection,
        log_fn,
    ) -> Tuple[
        Dict[str, Any],
        Dict[str, List[float]],
        str,
        List[str],
    ]:
        total_sites = inspection.total_sites
        samples_n = len(
            inspection.samples
        )

        target_sites = min(
            total_sites,
            self.max_sites_scan,
        )

        selected_indices = iter(
            self._systematic_indices(
                total_sites=total_sites,
                target_count=target_sites,
            )
        )

        next_selected = next(
            selected_indices,
            None,
        )

        site_index = -1
        sites_scanned = 0

        snps = 0
        indels = 0
        mnvs = 0
        svs = 0
        other_variants = 0
        multiallelic = 0

        transitions = 0
        transversions = 0

        symbolic_sites = 0
        breakend_sites = 0

        site_missing_rates: List[float] = []
        sample_missing_counts = [
            0
        ] * samples_n

        partial_missing_genotypes = 0
        called_genotypes = 0

        ploidy_counts: Dict[int, int] = {}

        dp_sampler = _ReservoirSampler(
            self.max_distribution_values,
            self.random_seed + 1,
        )

        gq_sampler = _ReservoirSampler(
            self.max_distribution_values,
            self.random_seed + 2,
        )

        ab_sampler = _ReservoirSampler(
            self.max_distribution_values,
            self.random_seed + 3,
        )

        warnings: List[str] = []

        malformed_records = 0
        malformed_sample_fields = 0

        records_without_gt = 0
        records_without_format = 0

        with self._opener(
            vcf_path
        ) as handle:
            for line in handle:
                if line.startswith("#"):
                    continue

                if not line.strip():
                    continue

                site_index += 1

                if next_selected is None:
                    break

                if site_index != next_selected:
                    continue

                next_selected = next(
                    selected_indices,
                    None,
                )

                parts = (
                    line.rstrip("\n")
                    .split("\t")
                )

                if len(parts) < 8:
                    malformed_records += 1
                    continue

                chrom = parts[0]
                pos = parts[1]
                ref = parts[3].upper()
                alt_field = parts[4]
                info = parts[7]

                format_field = (
                    parts[8]
                    if len(parts) > 8
                    else ""
                )

                sample_fields = (
                    parts[9:]
                    if len(parts) > 9
                    else []
                )

                del chrom, pos

                alts = [
                    alt.upper()
                    for alt in alt_field.split(",")
                    if alt and alt != "."
                ]

                if len(alts) > 1:
                    multiallelic += 1

                variant_class = (
                    self._classify_variant(
                        ref=ref,
                        alts=alts,
                        info=info,
                    )
                )

                if variant_class == "SNP":
                    snps += 1

                    if len(alts) == 1:
                        if self._is_transition(
                            ref,
                            alts[0],
                        ):
                            transitions += 1
                        else:
                            transversions += 1

                elif variant_class == "INDEL":
                    indels += 1

                elif variant_class == "MNV":
                    mnvs += 1

                elif variant_class == "SV":
                    svs += 1

                    if any(
                        self._is_symbolic_alt(alt)
                        for alt in alts
                    ):
                        symbolic_sites += 1

                    if any(
                        self._is_breakend_alt(alt)
                        for alt in alts
                    ):
                        breakend_sites += 1

                else:
                    other_variants += 1

                sites_scanned += 1

                if samples_n == 0:
                    continue

                if not format_field:
                    records_without_format += 1

                    for sample_index in range(
                        samples_n
                    ):
                        sample_missing_counts[
                            sample_index
                        ] += 1

                    site_missing_rates.append(
                        1.0
                    )

                    continue

                # IMPORTANT:
                # FORMAT is parsed independently for every record.
                format_keys = (
                    format_field.split(":")
                )

                key_index = {
                    key: index
                    for index, key
                    in enumerate(format_keys)
                }

                gt_index = key_index.get(
                    "GT"
                )

                dp_index = key_index.get(
                    "DP"
                )

                gq_index = key_index.get(
                    "GQ"
                )

                ad_index = key_index.get(
                    "AD"
                )

                ab_index = key_index.get(
                    "AB"
                )

                if gt_index is None:
                    records_without_gt += 1

                missing_at_site = 0

                for sample_index in range(
                    samples_n
                ):
                    cell = (
                        sample_fields[sample_index]
                        if sample_index < len(sample_fields)
                        else "."
                    )

                    tokens = (
                        cell.split(":")
                        if cell
                        else ["."]
                    )

                    genotype = (
                        tokens[gt_index]
                        if (
                            gt_index is not None
                            and gt_index < len(tokens)
                        )
                        else None
                    )

                    gt_info = (
                        self._parse_genotype(
                            genotype
                        )
                    )

                    if gt_info["missing"]:
                        sample_missing_counts[
                            sample_index
                        ] += 1

                        missing_at_site += 1

                        if gt_info[
                            "partial_missing"
                        ]:
                            partial_missing_genotypes += 1

                        continue

                    called_genotypes += 1

                    ploidy = gt_info[
                        "ploidy"
                    ]

                    if ploidy is not None:
                        ploidy_counts[
                            ploidy
                        ] = (
                            ploidy_counts.get(
                                ploidy,
                                0,
                            )
                            + 1
                        )

                    dp = self._safe_numeric_field(
                        tokens,
                        dp_index,
                    )

                    if (
                        dp is not None
                        and dp >= 0
                    ):
                        dp_sampler.add(
                            dp
                        )

                    gq = self._safe_numeric_field(
                        tokens,
                        gq_index,
                    )

                    if (
                        gq is not None
                        and gq >= 0
                    ):
                        gq_sampler.add(
                            gq
                        )

                    ab_deviation = (
                        self._allele_balance_deviation(
                            genotype_info=gt_info,
                            tokens=tokens,
                            ad_index=ad_index,
                            ab_index=ab_index,
                            number_of_alts=len(alts),
                        )
                    )

                    if ab_deviation is not None:
                        ab_sampler.add(
                            ab_deviation
                        )

                site_missing_rates.append(
                    missing_at_site
                    / samples_n
                )

                if len(sample_fields) > samples_n:
                    malformed_sample_fields += 1

        per_sample_missing = []

        if (
            samples_n > 0
            and sites_scanned > 0
        ):
            per_sample_missing = [
                count / sites_scanned
                for count
                in sample_missing_counts
            ]

        dp_values = (
            dp_sampler.values()
        )

        gq_values = (
            gq_sampler.values()
        )

        ab_values = (
            ab_sampler.values()
        )

        ploidy_values = []

        for ploidy, count in sorted(
            ploidy_counts.items()
        ):
            ploidy_values.extend(
                [float(ploidy)] * min(
                    count,
                    self.max_distribution_values,
                )
            )

            if (
                len(ploidy_values)
                >= self.max_distribution_values
            ):
                ploidy_values = (
                    ploidy_values[
                        : self.max_distribution_values
                    ]
                )
                break

        titv = None

        if transversions > 0:
            titv = (
                transitions
                / transversions
            )

        metrics: Dict[str, Any] = {
            "samples": samples_n,
            "total_sites": total_sites,
            "sites_scanned": sites_scanned,
            "scan_fraction": (
                sites_scanned / total_sites
                if total_sites
                else 0.0
            ),
            "sampling_strategy": (
                "full"
                if target_sites == total_sites
                else "systematic_across_full_vcf"
            ),

            "snps": snps,
            "indels": indels,
            "mnvs": mnvs,
            "svs": svs,
            "other_variants": other_variants,

            "multiallelic": multiallelic,
            "multiallelic_ratio": (
                multiallelic / sites_scanned
                if sites_scanned
                else 0.0
            ),

            "symbolic_sv_sites": symbolic_sites,
            "breakend_sites": breakend_sites,

            "transitions": transitions,
            "transversions": transversions,
            "titv": titv,

            "called_genotypes": called_genotypes,
            "partial_missing_genotypes": (
                partial_missing_genotypes
            ),

            "site_missing_mean": (
                self._mean_or_none(
                    site_missing_rates
                )
            ),
            "site_missing_p90": (
                self._percentile_or_none(
                    site_missing_rates,
                    90,
                )
            ),

            "sample_missing_mean": (
                self._mean_or_none(
                    per_sample_missing
                )
            ),
            "sample_missing_p90": (
                self._percentile_or_none(
                    per_sample_missing,
                    90,
                )
            ),

            "dp_median": (
                self._median_or_none(
                    dp_values
                )
            ),
            "dp_p10": (
                self._percentile_or_none(
                    dp_values,
                    10,
                )
            ),
            "dp_p90": (
                self._percentile_or_none(
                    dp_values,
                    90,
                )
            ),

            "gq_median": (
                self._median_or_none(
                    gq_values
                )
            ),
            "gq_p10": (
                self._percentile_or_none(
                    gq_values,
                    10,
                )
            ),
            "gq_p90": (
                self._percentile_or_none(
                    gq_values,
                    90,
                )
            ),

            "ab_dev_mean": (
                self._mean_or_none(
                    ab_values
                )
            ),
            "ab_dev_p90": (
                self._percentile_or_none(
                    ab_values,
                    90,
                )
            ),

            "ploidy_min": (
                min(ploidy_counts)
                if ploidy_counts
                else None
            ),
            "ploidy_median": (
                self._weighted_ploidy_median(
                    ploidy_counts
                )
            ),
            "ploidy_max": (
                max(ploidy_counts)
                if ploidy_counts
                else None
            ),
            "ploidy_levels_observed": (
                sorted(ploidy_counts)
            ),

            "records_without_format": (
                records_without_format
            ),
            "records_without_gt": (
                records_without_gt
            ),
            "malformed_records": (
                malformed_records
            ),
            "extra_sample_fields": (
                malformed_sample_fields
            ),

            "dp_values_seen": (
                dp_sampler.seen
            ),
            "dp_values_retained": (
                len(dp_values)
            ),
            "gq_values_seen": (
                gq_sampler.seen
            ),
            "gq_values_retained": (
                len(gq_values)
            ),
            "ab_values_seen": (
                ab_sampler.seen
            ),
            "ab_values_retained": (
                len(ab_values)
            ),
        }

        distributions = {
            "dp": dp_values,
            "gq": gq_values,
            "ab_dev": ab_values,
            "site_missing": (
                self._bounded_values(
                    site_missing_rates
                )
            ),
            "sample_missing": (
                self._bounded_values(
                    per_sample_missing
                )
            ),
            "ploidy": (
                self._bounded_values(
                    ploidy_values
                )
            ),
        }

        data_type = (
            self._describe_variant_composition(
                metrics
            )
        )

        if malformed_records:
            warnings.append(
                f"{malformed_records} sampled records had fewer than "
                "8 required VCF columns and were skipped."
            )

        if records_without_gt:
            warnings.append(
                f"{records_without_gt} sampled records did not include "
                "GT in FORMAT; genotype missingness for those records "
                "cannot be interpreted normally."
            )

        if records_without_format:
            warnings.append(
                f"{records_without_format} sampled records lacked a "
                "record-level FORMAT field."
            )

        if len(ploidy_counts) > 1:
            warnings.append(
                "Multiple called genotype ploidy levels were observed: "
                + ", ".join(
                    str(value)
                    for value
                    in sorted(ploidy_counts)
                )
                + ". Confirm that mixed ploidy is expected for this dataset."
            )

        if partial_missing_genotypes:
            warnings.append(
                f"{partial_missing_genotypes} sampled genotypes contained "
                "partially missing alleles. They were treated as missing "
                "for genotype-level completeness calculations."
            )

        self._log(
            log_fn,
            f"Detailed VCF QC scanned {sites_scanned} of "
            f"{total_sites} variant records.",
        )

        return (
            metrics,
            distributions,
            data_type,
            warnings,
        )

    # ==================================================================
    # Genotype parsing
    # ==================================================================

    def _parse_genotype(
        self,
        genotype: Optional[str],
    ) -> Dict[str, Any]:
        if genotype is None:
            return {
                "alleles": [],
                "ploidy": None,
                "missing": True,
                "partial_missing": False,
                "heterozygous": False,
            }

        genotype = genotype.strip()

        if (
            not genotype
            or genotype == "."
        ):
            return {
                "alleles": [],
                "ploidy": None,
                "missing": True,
                "partial_missing": False,
                "heterozygous": False,
            }

        raw_alleles = (
            _GT_SPLIT_RE.split(
                genotype
            )
        )

        if not raw_alleles:
            return {
                "alleles": [],
                "ploidy": None,
                "missing": True,
                "partial_missing": False,
                "heterozygous": False,
            }

        missing_flags = [
            allele == "."
            or allele == ""
            for allele in raw_alleles
        ]

        any_missing = any(
            missing_flags
        )

        all_missing = all(
            missing_flags
        )

        partial_missing = (
            any_missing
            and not all_missing
        )

        if any_missing:
            return {
                "alleles": raw_alleles,
                "ploidy": len(raw_alleles),
                "missing": True,
                "partial_missing": partial_missing,
                "heterozygous": False,
            }

        alleles: List[int] = []

        try:
            alleles = [
                int(allele)
                for allele
                in raw_alleles
            ]
        except ValueError:
            return {
                "alleles": raw_alleles,
                "ploidy": len(raw_alleles),
                "missing": True,
                "partial_missing": False,
                "heterozygous": False,
            }

        return {
            "alleles": alleles,
            "ploidy": len(alleles),
            "missing": False,
            "partial_missing": False,
            "heterozygous": (
                len(set(alleles)) > 1
            ),
        }

    def _allele_balance_deviation(
        self,
        genotype_info: Dict[str, Any],
        tokens: Sequence[str],
        ad_index: Optional[int],
        ab_index: Optional[int],
        number_of_alts: int,
    ) -> Optional[float]:
        """
        Calculate dosage-aware allele-balance deviation.

        For safety and interpretability, this metric is calculated only for
        biallelic heterozygous genotypes containing allele 0 and allele 1.

        Expected ALT fraction is genotype dosage / ploidy:

            diploid 0/1     -> 0.50
            tetraploid 0/0/0/1 -> 0.25
            tetraploid 0/0/1/1 -> 0.50
            tetraploid 0/1/1/1 -> 0.75
        """

        if genotype_info["missing"]:
            return None

        if not genotype_info[
            "heterozygous"
        ]:
            return None

        if number_of_alts != 1:
            return None

        alleles = genotype_info[
            "alleles"
        ]

        if not alleles:
            return None

        if any(
            allele not in (0, 1)
            for allele in alleles
        ):
            return None

        ploidy = len(
            alleles
        )

        if ploidy <= 0:
            return None

        alt_dosage = sum(
            1
            for allele in alleles
            if allele == 1
        )

        if (
            alt_dosage == 0
            or alt_dosage == ploidy
        ):
            return None

        expected_alt_fraction = (
            alt_dosage / ploidy
        )

        observed_alt_fraction = None

        if (
            ab_index is not None
            and ab_index < len(tokens)
        ):
            observed_alt_fraction = (
                self._safe_float(
                    tokens[ab_index]
                )
            )

            if (
                observed_alt_fraction is not None
                and not (
                    0.0
                    <= observed_alt_fraction
                    <= 1.0
                )
            ):
                observed_alt_fraction = None

        if (
            observed_alt_fraction is None
            and ad_index is not None
            and ad_index < len(tokens)
        ):
            ad_value = (
                tokens[ad_index]
            )

            if (
                ad_value
                and ad_value != "."
            ):
                counts = (
                    ad_value.split(",")
                )

                if len(counts) >= 2:
                    ref_depth = (
                        self._safe_float(
                            counts[0]
                        )
                    )

                    alt_depth = (
                        self._safe_float(
                            counts[1]
                        )
                    )

                    if (
                        ref_depth is not None
                        and alt_depth is not None
                        and ref_depth >= 0
                        and alt_depth >= 0
                        and (
                            ref_depth
                            + alt_depth
                        ) > 0
                    ):
                        observed_alt_fraction = (
                            alt_depth
                            / (
                                ref_depth
                                + alt_depth
                            )
                        )

        if observed_alt_fraction is None:
            return None

        return abs(
            observed_alt_fraction
            - expected_alt_fraction
        )

    # ==================================================================
    # Variant classification
    # ==================================================================

    def _classify_variant(
        self,
        ref: str,
        alts: Sequence[str],
        info: str,
    ) -> str:
        if (
            not ref
            or not alts
            or ref == "."
        ):
            return "OTHER"

        if self._has_sv_signature(
            ref=ref,
            alts=alts,
            info=info,
        ):
            return "SV"

        if not self._is_sequence_allele(
            ref
        ):
            return "OTHER"

        if not all(
            self._is_sequence_allele(
                alt
            )
            for alt in alts
        ):
            return "OTHER"

        ref_length = len(
            ref
        )

        alt_lengths = [
            len(alt)
            for alt in alts
        ]

        if (
            ref_length == 1
            and all(
                length == 1
                for length
                in alt_lengths
            )
        ):
            return "SNP"

        if any(
            length != ref_length
            for length
            in alt_lengths
        ):
            # Conventional structural-variant size boundary.
            largest_length_change = max(
                abs(
                    length
                    - ref_length
                )
                for length
                in alt_lengths
            )

            if largest_length_change >= 50:
                return "SV"

            return "INDEL"

        if (
            ref_length > 1
            and all(
                length == ref_length
                for length
                in alt_lengths
            )
        ):
            return "MNV"

        return "OTHER"

    def _has_sv_signature(
        self,
        ref: str,
        alts: Sequence[str],
        info: str,
    ) -> bool:
        del ref

        if any(
            self._is_symbolic_alt(
                alt
            )
            for alt in alts
        ):
            return True

        if any(
            self._is_breakend_alt(
                alt
            )
            for alt in alts
        ):
            return True

        info_upper = (
            info.upper()
            if info
            else ""
        )

        if "SVTYPE=" in info_upper:
            return True

        return False

    def _is_symbolic_alt(
        self,
        alt: str,
    ) -> bool:
        return (
            len(alt) >= 3
            and alt.startswith("<")
            and alt.endswith(">")
        )

    def _is_breakend_alt(
        self,
        alt: str,
    ) -> bool:
        return bool(
            _BREAKEND_RE.search(
                alt
            )
        )

    def _is_sequence_allele(
        self,
        allele: str,
    ) -> bool:
        if not allele:
            return False

        return all(
            base in DNA
            for base in allele
        )

    def _describe_variant_composition(
        self,
        metrics: Dict[str, Any],
    ) -> str:
        snps = int(
            metrics.get(
                "snps",
                0,
            )
        )

        indels = int(
            metrics.get(
                "indels",
                0,
            )
        )

        mnvs = int(
            metrics.get(
                "mnvs",
                0,
            )
        )

        svs = int(
            metrics.get(
                "svs",
                0,
            )
        )

        other = int(
            metrics.get(
                "other_variants",
                0,
            )
        )

        present = sum(
            value > 0
            for value in (
                snps,
                indels,
                mnvs,
                svs,
                other,
            )
        )

        if (
            snps > 0
            and present == 1
        ):
            return "SNP-only"

        if (
            indels > 0
            and present == 1
        ):
            return "INDEL-only"

        if (
            mnvs > 0
            and present == 1
        ):
            return "MNV-only"

        if (
            svs > 0
            and present == 1
        ):
            return "SV-only"

        if svs > 0:
            return "Mixed variants including SVs"

        if present > 1:
            return "Mixed small variants"

        return "Unclassified"

    # ==================================================================
    # Recommendations / thresholds
    # ==================================================================

    def _build_recommendations(
        self,
        metrics: Dict[str, Any],
    ) -> List[str]:
        recommendations: List[str] = []

        if not self.thresholds.is_configured():
            recommendations.append(
                "No universal biological QC thresholds were applied. "
                "Interpret missingness, depth, genotype quality, Ti/Tv, "
                "allele balance, and variant composition in the context "
                "of the species, ploidy, sequencing design, population, "
                "sample size, and downstream analysis."
            )

        if metrics.get(
            "titv"
        ) is None:
            recommendations.append(
                "Ti/Tv could not be estimated from the sampled biallelic "
                "SNPs because no transversions were observed. Treat Ti/Tv "
                "as unavailable rather than as a QC failure."
            )

        if metrics.get(
            "dp_median"
        ) is None:
            recommendations.append(
                "DP was unavailable for sampled called genotypes. "
                "Depth-based diagnostics were therefore not evaluated."
            )

        if metrics.get(
            "gq_median"
        ) is None:
            recommendations.append(
                "GQ was unavailable for sampled called genotypes. "
                "Genotype-quality diagnostics were therefore not evaluated."
            )

        if metrics.get(
            "ab_dev_mean"
        ) is None:
            recommendations.append(
                "Dosage-aware allele-balance diagnostics were unavailable "
                "or insufficient. This can occur when AD/AB is absent or "
                "when no suitable biallelic heterozygous genotypes were "
                "observed."
            )

        if metrics.get(
            "multiallelic",
            0,
        ) > 0:
            recommendations.append(
                "Multiallelic records were observed. Their presence is not "
                "itself a quality failure; normalize/decompose them only "
                "when required by a downstream method such as a specific "
                "PLINK workflow."
            )

        if metrics.get(
            "svs",
            0,
        ) > 0:
            recommendations.append(
                "Structural variants were detected. Do not interpret "
                "small-variant QC assumptions as universally applicable "
                "to the SV subset."
            )

        ploidy_levels = metrics.get(
            "ploidy_levels_observed",
            [],
        )

        if len(ploidy_levels) > 1:
            recommendations.append(
                "Multiple genotype ploidies were observed. Confirm whether "
                "this reflects expected biology, sex/chromosome-specific "
                "ploidy, mixed samples, or inconsistent genotype calling."
            )

        return recommendations

    def _evaluate_thresholds(
        self,
        metrics: Dict[str, Any],
    ) -> List[str]:
        """
        Apply only thresholds explicitly configured by the user.
        """

        warnings: List[str] = []
        t = self.thresholds

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="site_missing_mean",
            metric_value=metrics.get(
                "site_missing_mean"
            ),
            threshold_name="max_site_missingness",
            threshold=t.max_site_missingness,
            description="mean site missingness",
        )

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="sample_missing_p90",
            metric_value=metrics.get(
                "sample_missing_p90"
            ),
            threshold_name="max_sample_missingness",
            threshold=t.max_sample_missingness,
            description="90th percentile sample missingness",
        )

        self._check_lower_threshold(
            warnings=warnings,
            metric_name="dp_median",
            metric_value=metrics.get(
                "dp_median"
            ),
            threshold_name="min_dp_median",
            threshold=t.min_dp_median,
            description="median genotype depth",
        )

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="dp_median",
            metric_value=metrics.get(
                "dp_median"
            ),
            threshold_name="max_dp_median",
            threshold=t.max_dp_median,
            description="median genotype depth",
        )

        self._check_lower_threshold(
            warnings=warnings,
            metric_name="gq_median",
            metric_value=metrics.get(
                "gq_median"
            ),
            threshold_name="min_gq_median",
            threshold=t.min_gq_median,
            description="median genotype quality",
        )

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="ab_dev_mean",
            metric_value=metrics.get(
                "ab_dev_mean"
            ),
            threshold_name="max_ab_deviation_mean",
            threshold=t.max_ab_deviation_mean,
            description="mean dosage-aware allele-balance deviation",
        )

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="multiallelic_ratio",
            metric_value=metrics.get(
                "multiallelic_ratio"
            ),
            threshold_name="max_multiallelic_ratio",
            threshold=t.max_multiallelic_ratio,
            description="multiallelic-site ratio",
        )

        self._check_lower_threshold(
            warnings=warnings,
            metric_name="titv",
            metric_value=metrics.get(
                "titv"
            ),
            threshold_name="min_titv",
            threshold=t.min_titv,
            description="Ti/Tv ratio",
        )

        self._check_upper_threshold(
            warnings=warnings,
            metric_name="titv",
            metric_value=metrics.get(
                "titv"
            ),
            threshold_name="max_titv",
            threshold=t.max_titv,
            description="Ti/Tv ratio",
        )

        return warnings

    def _check_upper_threshold(
        self,
        warnings: List[str],
        metric_name: str,
        metric_value: Optional[float],
        threshold_name: str,
        threshold: Optional[float],
        description: str,
    ) -> None:
        if threshold is None:
            return

        if metric_value is None:
            warnings.append(
                f"Configured threshold {threshold_name} could not be "
                f"evaluated because {metric_name} is unavailable."
            )
            return

        if float(metric_value) > float(
            threshold
        ):
            warnings.append(
                f"{description} ({float(metric_value):.4g}) exceeds "
                f"the user-configured threshold "
                f"{threshold_name}={float(threshold):.4g}."
            )

    def _check_lower_threshold(
        self,
        warnings: List[str],
        metric_name: str,
        metric_value: Optional[float],
        threshold_name: str,
        threshold: Optional[float],
        description: str,
    ) -> None:
        if threshold is None:
            return

        if metric_value is None:
            warnings.append(
                f"Configured threshold {threshold_name} could not be "
                f"evaluated because {metric_name} is unavailable."
            )
            return

        if float(metric_value) < float(
            threshold
        ):
            warnings.append(
                f"{description} ({float(metric_value):.4g}) is below "
                f"the user-configured threshold "
                f"{threshold_name}={float(threshold):.4g}."
            )

    # ==================================================================
    # Backward-compatible score
    # ==================================================================

    def _completeness_score(
        self,
        metrics: Dict[str, Any],
    ) -> float:
        """
        Return a transparent genotype completeness score.

        The score is based ONLY on observed missing genotype fractions:

            completeness =
                1 - mean(
                    mean site missingness,
                    mean sample missingness
                )

        It deliberately excludes Ti/Tv, depth, GQ, MAF, SNP/indel ratio,
        allele balance, and multiallelic rate because universal optimal
        values for those metrics cannot be assumed.

        This field exists primarily for compatibility with older callers.
        """

        site_missing = metrics.get(
            "site_missing_mean"
        )

        sample_missing = metrics.get(
            "sample_missing_mean"
        )

        observed = [
            float(value)
            for value in (
                site_missing,
                sample_missing,
            )
            if value is not None
        ]

        if not observed:
            return 0.0

        mean_missing = (
            sum(observed)
            / len(observed)
        )

        completeness = max(
            0.0,
            min(
                1.0,
                1.0 - mean_missing,
            ),
        )

        return round(
            completeness * 100.0,
            4,
        )

    # ==================================================================
    # Sampling
    # ==================================================================

    def _systematic_indices(
        self,
        total_sites: int,
        target_count: int,
    ) -> Iterable[int]:
        """
        Yield approximately evenly spaced zero-based record indices.

        When target_count >= total_sites, all records are yielded.

        Unlike the previous first-N implementation, this samples across the
        entire ordered VCF and therefore avoids restricting QC to the first
        chromosomes/regions.
        """

        if total_sites <= 0:
            return

        target_count = min(
            int(target_count),
            int(total_sites),
        )

        if target_count <= 0:
            return

        if target_count == total_sites:
            yield from range(
                total_sites
            )
            return

        previous = -1

        for i in range(
            target_count
        ):
            index = int(
                (
                    i
                    * total_sites
                )
                / target_count
            )

            if index <= previous:
                index = previous + 1

            if index >= total_sites:
                break

            yield index
            previous = index

    # ==================================================================
    # Statistics
    # ==================================================================

    def _mean_or_none(
        self,
        values: Sequence[float],
    ) -> Optional[float]:
        finite = self._finite_values(
            values
        )

        if not finite:
            return None

        return float(
            stats.mean(
                finite
            )
        )

    def _median_or_none(
        self,
        values: Sequence[float],
    ) -> Optional[float]:
        finite = self._finite_values(
            values
        )

        if not finite:
            return None

        return float(
            stats.median(
                finite
            )
        )

    def _percentile_or_none(
        self,
        values: Sequence[float],
        percentile: float,
    ) -> Optional[float]:
        finite = self._finite_values(
            values
        )

        if not finite:
            return None

        return float(
            self._percentile(
                finite,
                percentile,
            )
        )

    def _percentile(
        self,
        values: Sequence[float],
        percentile: float,
    ) -> float:
        if not values:
            raise ValueError(
                "Cannot calculate percentile of empty data."
            )

        if not 0.0 <= percentile <= 100.0:
            raise ValueError(
                "percentile must be between 0 and 100."
            )

        ordered = sorted(
            float(value)
            for value in values
        )

        position = (
            len(ordered) - 1
        ) * (
            percentile / 100.0
        )

        lower = math.floor(
            position
        )

        upper = math.ceil(
            position
        )

        if lower == upper:
            return ordered[
                int(position)
            ]

        lower_weight = (
            upper - position
        )

        upper_weight = (
            position - lower
        )

        return (
            ordered[lower]
            * lower_weight
            + ordered[upper]
            * upper_weight
        )

    def _weighted_ploidy_median(
        self,
        ploidy_counts: Dict[int, int],
    ) -> Optional[float]:
        if not ploidy_counts:
            return None

        total = sum(
            ploidy_counts.values()
        )

        midpoint_1 = (
            total - 1
        ) // 2

        midpoint_2 = (
            total // 2
        )

        values = []

        cumulative = 0

        first = None
        second = None

        for ploidy in sorted(
            ploidy_counts
        ):
            cumulative += (
                ploidy_counts[
                    ploidy
                ]
            )

            if (
                first is None
                and cumulative > midpoint_1
            ):
                first = float(
                    ploidy
                )

            if (
                second is None
                and cumulative > midpoint_2
            ):
                second = float(
                    ploidy
                )

            if (
                first is not None
                and second is not None
            ):
                break

        if (
            first is None
            or second is None
        ):
            return None

        return (
            first + second
        ) / 2.0

    # ==================================================================
    # General helpers
    # ==================================================================

    def _is_gz(
        self,
        path: str,
    ) -> bool:
        return str(path).lower().endswith(
            ".gz"
        )

    def _opener(
        self,
        path: str,
    ):
        if self._is_gz(
            path
        ):
            return gzip.open(
                path,
                "rt",
                encoding="utf-8",
                errors="replace",
            )

        return open(
            path,
            "r",
            encoding="utf-8",
            errors="replace",
        )

    def _safe_numeric_field(
        self,
        tokens: Sequence[str],
        index: Optional[int],
    ) -> Optional[float]:
        if (
            index is None
            or index >= len(tokens)
        ):
            return None

        return self._safe_float(
            tokens[index]
        )

    def _safe_float(
        self,
        value: Any,
    ) -> Optional[float]:
        if value is None:
            return None

        value = str(
            value
        ).strip()

        if (
            not value
            or value == "."
        ):
            return None

        try:
            number = float(
                value
            )
        except (
            TypeError,
            ValueError,
        ):
            return None

        if not math.isfinite(
            number
        ):
            return None

        return number

    def _finite_values(
        self,
        values: Sequence[float],
    ) -> List[float]:
        output = []

        for value in values:
            try:
                number = float(
                    value
                )
            except (
                TypeError,
                ValueError,
            ):
                continue

            if math.isfinite(
                number
            ):
                output.append(
                    number
                )

        return output

    def _bounded_values(
        self,
        values: Sequence[float],
    ) -> List[float]:
        """
        Bound a precomputed sequence without biasing toward its beginning.
        """

        finite = self._finite_values(
            values
        )

        if (
            len(finite)
            <= self.max_distribution_values
        ):
            return finite

        sampler = _ReservoirSampler(
            max_items=(
                self.max_distribution_values
            ),
            seed=(
                self.random_seed
                + 100
            ),
        )

        for value in finite:
            sampler.add(
                value
            )

        return sampler.values()

    def _duplicates(
        self,
        values: Sequence[str],
    ) -> List[str]:
        seen = set()
        duplicates = []
        duplicate_set = set()

        for value in values:
            if (
                value in seen
                and value not in duplicate_set
            ):
                duplicates.append(
                    value
                )
                duplicate_set.add(
                    value
                )

            seen.add(
                value
            )

        return duplicates

    def _is_transition(
        self,
        ref: str,
        alt: str,
    ) -> bool:
        if (
            ref not in DNA
            or alt not in DNA
        ):
            return False

        pair = {
            ref,
            alt,
        }

        return (
            pair == {"A", "G"}
            or pair == {"C", "T"}
        )

    def _format_metric(
        self,
        value: Any,
    ) -> str:
        if value is None:
            return "NA"

        if isinstance(
            value,
            float,
        ):
            if not math.isfinite(
                value
            ):
                return "NA"

            return f"{value:.6g}"

        if isinstance(
            value,
            (list, tuple),
        ):
            return ", ".join(
                str(item)
                for item in value
            )

        return str(
            value
        )

    def _log(
        self,
        log_fn,
        message: str,
    ) -> None:
        if log_fn is None:
            return

        try:
            log_fn(
                message
            )
        except Exception:
            # Logging must never make QC itself fail.
            pass