"""
PlantOmicsGWAS Core Pipeline - VCF to PLINK

Workflow wrapper for converting a conventional normalized VCF/VCF.GZ dataset
to PLINK 1 binary format using the existing `plantomicsgwas vcf2bed` CLI.

Outputs:
- plink_prefix
- plink_bed
- plink_bim
- plink_fam
- variant_map
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Optional

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep


class VCFToPLINKStep(PipelineStep):
    step_id = "vcf_to_plink"
    name = "VCF to PLINK"
    description = "Convert a normalized VCF to PLINK BED/BIM/FAM format."
    version = "1.1"

    def _get_vcf(self, context: PipelineContext) -> str:
        vcf = context.get_input("filtered_vcf") or context.get_input("vcf")

        if not vcf:
            raise ValueError(
                "Missing required input: filtered_vcf or vcf. "
                "VCFToPLINKStep requires an explicit VCF produced by an upstream "
                "workflow step or supplied externally."
            )

        vcf_path = Path(str(vcf)).expanduser().resolve()

        if not vcf_path.is_file():
            raise FileNotFoundError(f"VCF file not found: {vcf_path}")

        if vcf_path.stat().st_size <= 0:
            raise ValueError(f"VCF file is empty: {vcf_path}")

        return str(vcf_path)

    def _get_keep_file(self, context: PipelineContext) -> Optional[str]:
        keep_file = (
            context.get_input("plink_keep_file")
            or context.get_input("keep_file")
            or context.get_input("sample_keep_file")
        )

        if not keep_file:
            return None

        keep_path = Path(str(keep_file)).expanduser().resolve()

        if not keep_path.is_file():
            raise FileNotFoundError(f"PLINK keep file not found: {keep_path}")

        if keep_path.stat().st_size <= 0:
            raise ValueError(f"PLINK keep file is empty: {keep_path}")

        return str(keep_path)

    @staticmethod
    def _parse_fraction(value, label: str) -> float:
        try:
            parsed = float(value)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"{label} must be numeric.") from exc

        if not 0.0 <= parsed <= 1.0:
            raise ValueError(f"{label} must be between 0 and 1.")

        return parsed

    def _get_settings(self, context: PipelineContext) -> tuple[float, float]:
        section = context.config.get("vcf_to_plink", {})

        if section is None:
            section = {}

        if not isinstance(section, dict):
            raise ValueError(
                "Configuration section 'vcf_to_plink' must be a mapping."
            )

        maf_value = context.get_input("maf")
        geno_value = context.get_input("geno")

        if maf_value is None:
            maf_value = section.get("maf", 0.05)

        if geno_value is None:
            geno_value = section.get("geno", 0.10)

        maf = self._parse_fraction(
            maf_value,
            "vcf_to_plink.maf",
        )

        geno = self._parse_fraction(
            geno_value,
            "vcf_to_plink.geno",
        )

        return maf, geno

    @staticmethod
    def _validate_outputs(prefix: Path) -> tuple[Path, Path, Path, Path]:
        bed = Path(f"{prefix}.bed")
        bim = Path(f"{prefix}.bim")
        fam = Path(f"{prefix}.fam")
        variant_map = Path(f"{prefix}.variant_map.tsv")

        required = {
            "PLINK BED": bed,
            "PLINK BIM": bim,
            "PLINK FAM": fam,
            "variant map": variant_map,
        }

        invalid = []

        for label, path in required.items():
            if not path.is_file():
                invalid.append(f"{label} missing: {path}")
            elif path.stat().st_size <= 0:
                invalid.append(f"{label} empty: {path}")

        if invalid:
            raise RuntimeError(
                "VCF to PLINK conversion completed without valid expected "
                "outputs: " + "; ".join(invalid)
            )

        return bed.resolve(), bim.resolve(), fam.resolve(), variant_map.resolve()

    def execute(self, context: PipelineContext) -> None:
        vcf = self._get_vcf(context)
        keep_file = self._get_keep_file(context)
        maf, geno = self._get_settings(context)

        out_dir = Path(context.output_dir).expanduser().resolve() / "plink"
        out_dir.mkdir(parents=True, exist_ok=True)

        out_prefix = out_dir / "genotypes"

        cmd = [
            "plantomicsgwas",
            "vcf2bed",
            "--vcf",
            vcf,
            "--out",
            str(out_prefix),
            "--maf",
            str(maf),
            "--geno",
            str(geno),
        ]

        if keep_file:
            cmd.extend(["--keep", keep_file])

        self.result.command = cmd

        proc = subprocess.run(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )

        output = (proc.stdout or "").strip()

        if output:
            print(output)

        if proc.returncode != 0:
            raise RuntimeError(
                output
                or (
                    "plantomicsgwas vcf2bed failed with "
                    f"exit code {proc.returncode}."
                )
            )

        bed, bim, fam, variant_map = self._validate_outputs(out_prefix)

        self.add_output("plink_prefix", str(out_prefix.resolve()))
        self.add_output("plink_bed", str(bed))
        self.add_output("plink_bim", str(bim))
        self.add_output("plink_fam", str(fam))
        self.add_output("variant_map", str(variant_map))

        self.result.message = "VCF to PLINK conversion completed successfully."


def create_vcf_to_plink_step() -> VCFToPLINKStep:
    return VCFToPLINKStep()


__all__ = [
    "VCFToPLINKStep",
    "create_vcf_to_plink_step",
]