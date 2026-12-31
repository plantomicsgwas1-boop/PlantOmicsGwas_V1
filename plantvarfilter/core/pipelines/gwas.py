"""
PlantOmicsGWAS Core Pipeline - GWAS

Workflow wrappers for the existing PlantOmicsGWAS GWAS CLI.

The workflow-level GWAS steps consume an explicit PLINK BED/BIM/FAM prefix.
VCF input must first pass through the dedicated `vcf_to_plink` workflow step.

Supported workflow entry point:
- PLINK BED prefix: --bed
"""

from __future__ import annotations

import subprocess
from pathlib import Path
from typing import Optional

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep


GWAS_ALGORITHMS = {
    "FaST-LMM",
    "Linear regression",
    "RandomForest",
    "XGBoost",
    "Ridge",
    "GLM-PLINK2",
    "SAIGE",
}


class GWASWrapperError(RuntimeError):
    """Raised when the workflow GWAS wrapper cannot complete safely."""


def _require_nonempty_file(path: Path, label: str) -> str:
    path = path.expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {path}")

    return str(path)


def _get_phenotype(context: PipelineContext) -> str:
    phenotype = (
        context.get_input("phenotype_file")
        or context.get_input("phenotype")
        or context.get_input("pheno")
    )

    if not phenotype:
        raise ValueError("Missing required input: phenotype_file")

    return _require_nonempty_file(
        Path(str(phenotype)),
        "Phenotype file",
    )


def _get_covariates(context: PipelineContext) -> Optional[str]:
    covariates = (
        context.get_input("covariates_file")
        or context.get_input("covariates")
        or context.get_input("covar")
    )

    if not covariates:
        return None

    return _require_nonempty_file(
        Path(str(covariates)),
        "Covariates file",
    )


def _get_kinship(context: PipelineContext) -> Optional[str]:
    kinship = context.get_input("kinship_file")

    if not kinship:
        section = context.config.get("gwas", {})

        if section is None:
            section = {}

        if not isinstance(section, dict):
            raise ValueError(
                "Configuration section 'gwas' must be a mapping."
            )

        kinship = section.get("kinship_file")

    if not kinship:
        return None

    return _require_nonempty_file(
        Path(str(kinship)),
        "Kinship file",
    )


def _get_plink_prefix(context: PipelineContext) -> str:
    prefix = (
        context.get_input("plink_prefix")
        or context.get_input("bed_prefix")
    )

    if not prefix:
        raise ValueError(
            "Missing required input: plink_prefix. "
            "GWAS workflow steps require PLINK BED/BIM/FAM input. "
            "If starting from VCF, enable/run the vcf_to_plink step first."
        )

    prefix = str(Path(str(prefix)).expanduser())

    lower = prefix.lower()

    if lower.endswith(".bed"):
        prefix = prefix[:-4]
    elif lower.endswith(".bim"):
        prefix = prefix[:-4]
    elif lower.endswith(".fam"):
        prefix = prefix[:-4]

    prefix_path = Path(prefix).expanduser().resolve()

    bed = Path(f"{prefix_path}.bed")
    bim = Path(f"{prefix_path}.bim")
    fam = Path(f"{prefix_path}.fam")

    missing = []

    for path in (bed, bim, fam):
        if not path.is_file():
            missing.append(f"missing: {path}")
        elif path.stat().st_size <= 0:
            missing.append(f"empty: {path}")

    if missing:
        raise FileNotFoundError(
            "Invalid PLINK binary dataset: " + "; ".join(missing)
        )

    return str(prefix_path)


def _get_method(context: PipelineContext) -> str:
    section = context.config.get("gwas", {})

    if section is None:
        section = {}

    if not isinstance(section, dict):
        raise ValueError(
            "Configuration section 'gwas' must be a mapping."
        )

    method = context.get_input("method")

    if method is None:
        method = section.get("method")

    if method is None:
        method = context.get_tool("gwas_method")

    if method is None:
        method = "FaST-LMM"

    method = str(method).strip()

    if method not in GWAS_ALGORITHMS:
        raise ValueError(
            f"Unsupported GWAS method: {method}. "
            f"Supported methods: {', '.join(sorted(GWAS_ALGORITHMS))}"
        )

    return method


def _run_command(cmd: list[str]) -> str:
    proc = subprocess.run(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )

    output = proc.stdout or ""

    if output:
        print(output)

    if proc.returncode != 0:
        message = (
            output.strip()
            or f"Command failed with exit code {proc.returncode}."
        )

        raise GWASWrapperError(message)

    return output


class GWASStep(PipelineStep):
    step_id = "gwas"
    name = "GWAS Analysis"
    description = (
        "Run single-trait GWAS from an explicit PLINK BED/BIM/FAM dataset."
    )
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        plink_prefix = _get_plink_prefix(context)
        phenotype = _get_phenotype(context)
        covariates = _get_covariates(context)
        kinship = _get_kinship(context)
        method = _get_method(context)

        out_dir = (
            Path(context.output_dir).expanduser().resolve()
            / "gwas"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        cmd = [
            "plantomicsgwas",
            "gwas",
            "--bed",
            plink_prefix,
            "--pheno",
            phenotype,
            "--algo",
            method,
            "--out",
            str(out_dir),
        ]

        if covariates:
            cmd.extend(
                [
                    "--cov",
                    covariates,
                ]
            )

        if kinship:
            cmd.extend(
                [
                    "--kinship",
                    kinship,
                ]
            )

        kinship_method = (context.config.get("gwas") or {}).get("kinship_method")
        if kinship_method and method == "FaST-LMM":
            cmd.extend(["--kinship-method", str(kinship_method)])

        self.result.command = cmd

        _run_command(cmd)

        results_path = (
            out_dir
            / "gwas_results.csv"
        )

        if (
            not results_path.is_file()
            or results_path.stat().st_size <= 0
        ):
            raise GWASWrapperError(
                "GWAS command completed without producing a non-empty "
                f"results file: {results_path}"
            )

        self.add_output(
            "gwas_dir",
            str(out_dir),
        )

        self.add_output(
            "gwas_results",
            str(results_path.resolve()),
        )

        # Historical CLI filename is intentionally preserved.
        # Workflow output key remains correctly spelled.
        manhattan_path = (
            out_dir
            / "manhatten_plot.png"
        )

        qq_path = (
            out_dir
            / "qq_plot.png"
        )

        if (
            manhattan_path.is_file()
            and manhattan_path.stat().st_size > 0
        ):
            self.add_output(
                "manhattan_plot",
                str(manhattan_path.resolve()),
            )

        if (
            qq_path.is_file()
            and qq_path.stat().st_size > 0
        ):
            self.add_output(
                "qq_plot",
                str(qq_path.resolve()),
            )

        self.result.message = (
            f"GWAS analysis completed successfully using {method}."
        )


class BatchGWASStep(PipelineStep):
    step_id = "batch_gwas"
    name = "Batch GWAS"
    description = (
        "Run GWAS across multiple phenotype traits from "
        "PLINK BED/BIM/FAM input."
    )
    version = "1.1"

    def execute(self, context: PipelineContext) -> None:
        plink_prefix = _get_plink_prefix(context)
        phenotype = _get_phenotype(context)
        covariates = _get_covariates(context)
        method = _get_method(context)

        out_dir = (
            Path(context.output_dir).expanduser().resolve()
            / "batch_gwas"
        )

        out_dir.mkdir(
            parents=True,
            exist_ok=True,
        )

        cmd = [
            "plantomicsgwas",
            "batch-gwas",
            "--bed",
            plink_prefix,
            "--pheno",
            phenotype,
            "--algo",
            method,
            "--out",
            str(out_dir),
        ]

        if covariates:
            cmd.extend(
                [
                    "--cov",
                    covariates,
                ]
            )

        self.result.command = cmd

        _run_command(cmd)

        self.add_output(
            "batch_gwas_dir",
            str(out_dir),
        )

        self.result.message = (
            f"Batch GWAS completed successfully using {method}."
        )


def create_gwas_step() -> GWASStep:
    return GWASStep()


def create_batch_gwas_step() -> BatchGWASStep:
    return BatchGWASStep()


__all__ = [
    "GWASWrapperError",
    "GWASStep",
    "BatchGWASStep",
    "create_gwas_step",
    "create_batch_gwas_step",
]