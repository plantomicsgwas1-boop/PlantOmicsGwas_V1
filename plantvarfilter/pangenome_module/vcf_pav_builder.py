from __future__ import annotations

import os
from collections import Counter
from pathlib import Path
from typing import List, Optional

import numpy as np
import pandas as pd
from cyvcf2 import VCF


class VariantPAVBuilderError(RuntimeError):
    """Raised when variant-PAV matrix construction fails."""


class VariantPAVBuilder:
    """
    Build a binary variant presence/absence (PAV) matrix from a
    multi-sample VCF/VCF.GZ/BCF file.

    Rows are samples and columns are variant loci.

    Encoding:
        0   = all called alleles are reference
        1   = at least one called allele is non-reference
        NaN = genotype is missing or partially missing

    This representation is binary. It does not preserve which alternative
    allele is present at a multiallelic locus.
    """

    def __init__(self, vcf_path: str, max_variants: int = 0):
        if not vcf_path:
            raise ValueError("vcf_path must not be empty.")

        self.vcf_path = str(Path(vcf_path).expanduser().resolve())

        try:
            self.max_variants = int(max_variants or 0)
        except (TypeError, ValueError) as exc:
            raise ValueError("max_variants must be an integer.") from exc

        if self.max_variants < 0:
            raise ValueError("max_variants must be >= 0.")

    def _validate_input(self) -> None:
        path = Path(self.vcf_path)

        if not path.is_file():
            raise FileNotFoundError(f"VCF/BCF not found: {path}")

        if path.stat().st_size == 0:
            raise VariantPAVBuilderError(f"VCF/BCF is empty: {path}")

    @staticmethod
    def _build_variant_id(var) -> str:
        """Use the VCF ID when available, otherwise generate a stable ID."""
        variant_id = str(var.ID).strip() if var.ID is not None else ""

        if variant_id and variant_id != ".":
            return variant_id

        alt_alleles = [str(allele) for allele in (var.ALT or []) if allele is not None]
        alt_string = ",".join(alt_alleles) if alt_alleles else "."

        return f"{var.CHROM}:{var.POS}:{var.REF}:{alt_string}"

    @staticmethod
    def _make_unique_variant_id(variant_id: str, counts: Counter) -> str:
        """Prevent duplicate DataFrame column names."""
        counts[variant_id] += 1
        occurrence = counts[variant_id]

        if occurrence == 1:
            return variant_id

        return f"{variant_id}__dup{occurrence}"

    @staticmethod
    def _encode_genotype(genotype: List) -> float:
        """
        Encode a cyvcf2 genotype as binary non-reference presence/absence.

        Examples:
            0/0       -> 0
            0/1       -> 1
            1/1       -> 1
            0/2       -> 1
            ./.       -> NaN
            0/.       -> NaN
            0/0/0/1   -> 1
        """
        if genotype is None or len(genotype) < 2:
            return np.nan

        # cyvcf2 stores the phasing flag as the final element.
        alleles = genotype[:-1]

        if not alleles:
            return np.nan

        normalized_alleles: List[int] = []

        for allele in alleles:
            if allele is None:
                return np.nan

            try:
                allele = int(allele)
            except (TypeError, ValueError, OverflowError):
                return np.nan

            # Negative allele values indicate missing calls.
            if allele < 0:
                return np.nan

            normalized_alleles.append(allele)

        if all(allele == 0 for allele in normalized_alleles):
            return 0.0

        if any(allele > 0 for allele in normalized_alleles):
            return 1.0

        return np.nan

    def build_matrix(self) -> pd.DataFrame:
        """Construct a samples × variants binary PAV matrix."""
        self._validate_input()

        vcf: Optional[VCF] = None
        samples: List[str] = []

        try:
            vcf = VCF(self.vcf_path, strict_gt=True)
            samples = list(vcf.samples)

            if not samples:
                raise VariantPAVBuilderError("No samples found in VCF.")

            duplicate_samples = [
                sample
                for sample, count in Counter(samples).items()
                if count > 1
            ]

            if duplicate_samples:
                raise VariantPAVBuilderError(
                    "Duplicate sample IDs found in VCF: "
                    + ", ".join(duplicate_samples)
                )

            variant_ids: List[str] = []
            rows: List[np.ndarray] = []
            variant_id_counts: Counter = Counter()
            processed_variants = 0

            for var in vcf:
                if self.max_variants and processed_variants >= self.max_variants:
                    break

                genotypes = var.genotypes

                if genotypes is None:
                    raise VariantPAVBuilderError(
                        f"Variant has no genotype data: {var.CHROM}:{var.POS}"
                    )

                if len(genotypes) != len(samples):
                    raise VariantPAVBuilderError(
                        "Number of genotypes does not match number of samples at "
                        f"{var.CHROM}:{var.POS}. Samples={len(samples)}, "
                        f"genotypes={len(genotypes)}"
                    )

                encoded = np.asarray(
                    [self._encode_genotype(genotype) for genotype in genotypes],
                    dtype=np.float32,
                )

                raw_variant_id = self._build_variant_id(var)
                variant_id = self._make_unique_variant_id(
                    raw_variant_id, variant_id_counts
                )

                variant_ids.append(variant_id)
                rows.append(encoded)
                processed_variants += 1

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

        if not rows:
            return pd.DataFrame(index=pd.Index(samples, name="Sample"))

        data = np.vstack(rows).T

        return pd.DataFrame(
            data,
            index=pd.Index(samples, name="Sample"),
            columns=variant_ids,
        )