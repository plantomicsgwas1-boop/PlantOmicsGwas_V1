from __future__ import annotations

from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from cyvcf2 import VCF


ENCODINGS = ("allele", "dosage", "site")

# Genotype quality thresholds, the same as for the linear-reference VCF filter.
DEFAULT_MIN_DP = 5
DEFAULT_MIN_GQ = 20
SKIPPED_ALLELES = {"*", "<*>", "<NON_REF>", "."}


class VariantPAVBuilderError(RuntimeError):
    """Raised when variant-PAV matrix construction fails."""


class VariantPAVBuilder:
    """
    Build a samples x markers matrix from a multi-sample VCF/VCF.GZ/BCF
    (a jointly genotyped linear-reference VCF or a graph-derived cohort VCF).

    Encodings
    ---------
    ``"allele"`` (default)
        One column per alternative allele: 1 if the sample carries that
        allele, 0 if all its called alleles are other alleles, NaN if the
        genotype is missing. Multi-allelic sites, which are common at
        structural-variant loci in pangenome graphs, keep their full allelic
        series instead of being collapsed or split into unrelated biallelic
        records.
    ``"dosage"``
        As ``"allele"``, but the value is the number of copies of the allele
        (0..ploidy), for additive models.
    ``"site"``
        Release 1.0.3 behaviour: one column per site, 1 if any non-reference
        allele is present. Which allele is present is lost.

    Marker names are ``CHROM:POS:REF:ALT``. Alleles longer than
    ``max_allele_label`` are written as their length (``312bp``) and
    symbolic alleles as written in the VCF (``<DEL>``).

    :meth:`build` also returns a marker annotation table with the site,
    allele index, number of alleles at the site, allele lengths and the
    variant class (SNP, MNP, INDEL or SV, with the SV type), so that SNPs,
    indels and structural variants can be analysed and reported separately.
    Spanning-deletion (``*``) and gVCF placeholder alleles are not markers.

    Genotype quality: a genotype with FORMAT/DP below ``min_dp`` or FORMAT/GQ
    below ``min_gq`` is treated as missing (the site is kept), as in the
    linear-reference VCF filter. Graph genotypers such as ``vg call`` report
    genotypes even for samples without reads at a site, so this matters for
    graph-derived VCFs. A tag absent from the VCF is not used; ``None`` or 0
    switches a check off.
    """

    def __init__(
        self,
        vcf_path: str,
        max_variants: int = 0,
        encoding: str = "allele",
        sv_min_length: int = 50,
        max_allele_label: int = 10,
        min_dp: Optional[float] = DEFAULT_MIN_DP,
        min_gq: Optional[float] = DEFAULT_MIN_GQ,
    ):
        if not vcf_path:
            raise ValueError("vcf_path must not be empty.")

        self.vcf_path = str(Path(vcf_path).expanduser().resolve())

        try:
            self.max_variants = int(max_variants or 0)
        except (TypeError, ValueError) as exc:
            raise ValueError("max_variants must be an integer.") from exc

        if self.max_variants < 0:
            raise ValueError("max_variants must be >= 0.")

        encoding = str(encoding).strip().lower()
        if encoding not in ENCODINGS:
            raise ValueError(f"encoding must be one of: {', '.join(ENCODINGS)}.")
        self.encoding = encoding

        self.sv_min_length = int(sv_min_length)
        if self.sv_min_length < 1:
            raise ValueError("sv_min_length must be >= 1.")

        self.max_allele_label = int(max_allele_label)
        self.min_dp = self._threshold(min_dp, "min_dp")
        self.min_gq = self._threshold(min_gq, "min_gq")
        self.masked_genotypes_ = 0
        self.annotation_: Optional[pd.DataFrame] = None

    # ------------------------------------------------------------------
    # helpers
    # ------------------------------------------------------------------

    @staticmethod
    def _threshold(value, name: str) -> Optional[float]:
        if value is None:
            return None
        try:
            value = float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{name} must be a number or None.") from exc
        if value < 0:
            raise ValueError(f"{name} must be >= 0.")
        return value or None

    @staticmethod
    def _format_values(var, tag: str) -> Optional[np.ndarray]:
        """One value per sample for a FORMAT tag, or None if the tag is absent."""
        try:
            values = var.format(tag)
        except Exception:
            return None
        if values is None:
            return None
        values = np.asarray(values, dtype=float)
        if values.ndim > 1:
            values = values[:, 0]
        return values

    def _low_quality(self, var, n_samples: int) -> Optional[np.ndarray]:
        """Samples whose genotype fails the DP or GQ threshold (None: no check)."""
        failed = np.zeros(n_samples, dtype=bool)
        checked = False
        for tag, limit in (("DP", self.min_dp), ("GQ", self.min_gq)):
            if limit is None:
                continue
            values = self._format_values(var, tag)
            if values is None or values.shape[0] != n_samples:
                continue
            checked = True
            # cyvcf2 reports missing integer values as large negative numbers
            failed |= np.isfinite(values) & (values >= 0) & (values < limit)
        return failed if checked else None

    def _validate_input(self) -> None:
        path = Path(self.vcf_path)

        if not path.is_file():
            raise FileNotFoundError(f"VCF/BCF not found: {path}")

        if path.stat().st_size == 0:
            raise VariantPAVBuilderError(f"VCF/BCF is empty: {path}")

    def _allele_label(self, allele: str) -> str:
        if allele.startswith("<") or len(allele) <= self.max_allele_label:
            return allele
        return f"{len(allele)}bp"

    @staticmethod
    def _make_unique(name: str, counts: Counter) -> str:
        """Prevent duplicate DataFrame column names."""
        counts[name] += 1
        occurrence = counts[name]
        return name if occurrence == 1 else f"{name}__dup{occurrence}"

    @staticmethod
    def _info(var, key: str):
        try:
            return var.INFO.get(key)
        except Exception:
            return None

    def _classify(self, var, ref: str, alt: str, alt_index: int) -> Dict[str, object]:
        """Variant class, SV type and length change of one ALT allele."""
        if alt.startswith("<") or "[" in alt or "]" in alt:
            if alt.startswith("<"):
                sv_type = alt.strip("<>").split(":")[0]
            else:
                sv_type = "BND"
            info_type = self._info(var, "SVTYPE")
            if info_type and not alt.startswith("<"):
                sv_type = str(info_type)

            svlen = self._info(var, "SVLEN")
            if isinstance(svlen, (tuple, list)):
                svlen = svlen[alt_index] if alt_index < len(svlen) else svlen[0]
            if svlen is None and var.end is not None:
                svlen = int(var.end) - int(var.POS) + 1
                if sv_type == "DEL":
                    svlen = -svlen
            length = int(svlen) if svlen is not None else np.nan
            return {"variant_class": "SV", "sv_type": sv_type,
                    "length_change": length, "symbolic": True}

        rl, al = len(ref), len(alt)
        diff = al - rl

        if max(rl, al) >= self.sv_min_length:
            sv_type = "INS" if diff > 0 else "DEL" if diff < 0 else "COMPLEX"
            return {"variant_class": "SV", "sv_type": sv_type,
                    "length_change": diff, "symbolic": False}

        if rl == al:
            variant_class = "SNP" if rl == 1 else "MNP"
        else:
            variant_class = "INDEL"

        return {"variant_class": variant_class, "sv_type": "",
                "length_change": diff, "symbolic": False}

    @staticmethod
    def _encode(alleles: np.ndarray, target: Optional[int], dosage: bool) -> np.ndarray:
        """
        Encode a (samples x ploidy) allele-index array.

        -1 = missing call, -2 = padding for lower-ploidy samples.
        ``target=None`` gives the site-level non-reference indicator.
        """
        called = alleles != -2
        missing = np.any((alleles == -1) & called, axis=1) | ~np.any(called, axis=1)

        if target is None:
            value = np.any((alleles > 0) & called, axis=1).astype(np.float32)
        else:
            hits = ((alleles == target) & called).sum(axis=1)
            value = hits.astype(np.float32) if dosage else (hits > 0).astype(np.float32)

        value[missing] = np.nan
        return value

    # ------------------------------------------------------------------
    # main
    # ------------------------------------------------------------------

    def build(self) -> Tuple[pd.DataFrame, pd.DataFrame]:
        """Return (samples x markers matrix, marker annotation table)."""
        self._validate_input()

        vcf: Optional[VCF] = None
        samples: List[str] = []
        columns: List[np.ndarray] = []
        names: List[str] = []
        annotation: List[Dict[str, object]] = []

        try:
            vcf = VCF(self.vcf_path, strict_gt=True)
            samples = list(vcf.samples)

            if not samples:
                raise VariantPAVBuilderError("No samples found in VCF.")

            duplicate_samples = [s for s, c in Counter(samples).items() if c > 1]
            if duplicate_samples:
                raise VariantPAVBuilderError(
                    "Duplicate sample IDs found in VCF: " + ", ".join(duplicate_samples)
                )

            name_counts: Counter = Counter()
            site_counts: Counter = Counter()
            processed = 0

            for var in vcf:
                if self.max_variants and processed >= self.max_variants:
                    break

                try:
                    gt = np.asarray(var.genotype.array())
                except Exception as exc:
                    raise VariantPAVBuilderError(
                        f"Variant has no genotype data: {var.CHROM}:{var.POS}"
                    ) from exc

                if gt.shape[0] != len(samples):
                    raise VariantPAVBuilderError(
                        "Number of genotypes does not match number of samples at "
                        f"{var.CHROM}:{var.POS}. Samples={len(samples)}, "
                        f"genotypes={gt.shape[0]}"
                    )

                alleles = gt[:, :-1].copy()  # last column is the phase flag
                processed += 1

                failed = self._low_quality(var, len(samples))
                if failed is not None and failed.any():
                    called = alleles != -2
                    alleles[failed] = np.where(called[failed], -1, -2)
                    self.masked_genotypes_ += int(failed.sum())

                ref = str(var.REF)
                alts = [str(a) for a in (var.ALT or [])]
                real = [(k, a) for k, a in enumerate(alts, start=1) if a not in SKIPPED_ALLELES]
                if not real:
                    continue

                site = self._make_unique(f"{var.CHROM}:{var.POS}", site_counts)
                vcf_id = str(var.ID) if var.ID not in (None, ".") else ""
                ref_label = self._allele_label(ref)

                if self.encoding == "site":
                    alt_label = ",".join(self._allele_label(a) for _, a in real)
                    marker = self._make_unique(
                        vcf_id or f"{var.CHROM}:{var.POS}:{ref_label}:{alt_label}", name_counts
                    )
                    classes = [self._classify(var, ref, a, k - 1) for k, a in real]
                    names.append(marker)
                    columns.append(self._encode(alleles, None, False))
                    annotation.append({
                        "marker": marker, "site": site, "chrom": str(var.CHROM),
                        "pos": int(var.POS), "vcf_id": vcf_id, "allele_index": 0,
                        "n_alt_alleles": len(real), "ref_length": len(ref),
                        "alt_length": np.nan,
                        "variant_class": "SV" if any(c["variant_class"] == "SV" for c in classes)
                        else classes[0]["variant_class"] if len(classes) == 1 else "MULTI",
                        "sv_type": ",".join(sorted({str(c["sv_type"]) for c in classes} - {""})),
                        "length_change": np.nan, "symbolic": any(c["symbolic"] for c in classes),
                    })
                    continue

                for k, alt in real:
                    marker = self._make_unique(
                        f"{var.CHROM}:{var.POS}:{ref_label}:{self._allele_label(alt)}", name_counts
                    )
                    info = self._classify(var, ref, alt, k - 1)
                    names.append(marker)
                    columns.append(self._encode(alleles, k, self.encoding == "dosage"))
                    annotation.append({
                        "marker": marker, "site": site, "chrom": str(var.CHROM),
                        "pos": int(var.POS), "vcf_id": vcf_id, "allele_index": k,
                        "n_alt_alleles": len(real), "ref_length": len(ref),
                        "alt_length": np.nan if info["symbolic"] else len(alt),
                        **info,
                    })

        except VariantPAVBuilderError:
            raise

        except Exception as exc:
            raise VariantPAVBuilderError(
                f"Failed to build variant-PAV matrix from {self.vcf_path}: {exc}"
            ) from exc

        finally:
            if vcf is not None:
                try:
                    vcf.close()
                except Exception:
                    pass

        index = pd.Index(samples, name="Sample")
        ann = pd.DataFrame(
            annotation,
            columns=["marker", "site", "chrom", "pos", "vcf_id", "allele_index",
                     "n_alt_alleles", "ref_length", "alt_length", "variant_class",
                     "sv_type", "length_change", "symbolic"],
        )
        self.annotation_ = ann

        if not columns:
            return pd.DataFrame(index=index), ann

        matrix = pd.DataFrame(np.column_stack(columns), index=index, columns=names)
        return matrix, ann

    def build_matrix(self) -> pd.DataFrame:
        """Construct the samples x markers matrix (annotation in ``annotation_``)."""
        matrix, _ = self.build()
        return matrix

    def save(self, matrix_path: str, annotation_path: Optional[str] = None) -> Tuple[str, Optional[str]]:
        """Write the matrix (CSV) and, if a path is given, the annotation (TSV)."""
        matrix, ann = self.build()
        matrix.to_csv(matrix_path, index=True)
        if annotation_path:
            ann.to_csv(annotation_path, sep="\t", index=False)
        return matrix_path, annotation_path