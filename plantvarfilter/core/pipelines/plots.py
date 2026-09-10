"""
PlantOmicsGWAS Core Pipeline - Plots and Statistics

Workflow wrapper for:
    plantvarfilter.pipeline_plots.Plot

This step generates optional phenotype and genotype summary visualizations.
The plotting implementation itself remains inside pipeline_plots.Plot.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, Optional

from pysnptools.snpreader import Bed, Pheno

from plantvarfilter.core.context import PipelineContext
from plantvarfilter.core.step import PipelineStep
from plantvarfilter.pipeline_plots import Plot


class PlottingWrapperError(RuntimeError):
    """Raised when pipeline visualization cannot complete safely."""


def _require_nonempty_file(value: Any, label: str) -> Path:
    if not value:
        raise ValueError(f"Missing required input: {label}")

    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise FileNotFoundError(f"{label} not found: {path}")

    if path.stat().st_size <= 0:
        raise ValueError(f"{label} is empty: {path}")

    return path


def _validate_output_file(value: Any, label: str) -> str:
    path = Path(str(value)).expanduser().resolve()

    if not path.is_file():
        raise PlottingWrapperError(
            f"Plot generation completed but {label} was not created: {path}"
        )

    if path.stat().st_size <= 0:
        raise PlottingWrapperError(
            f"Plot generation completed but {label} is empty: {path}"
        )

    return str(path)


def _normalize_plink_prefix(value: Any) -> Optional[str]:
    if not value:
        return None

    text = str(value).strip()

    if not text:
        return None

    path = Path(text).expanduser()

    if path.suffix.lower() in {".bed", ".bim", ".fam"}:
        path = path.with_suffix("")

    prefix = path.resolve()

    bed = Path(f"{prefix}.bed")
    bim = Path(f"{prefix}.bim")
    fam = Path(f"{prefix}.fam")

    invalid = []

    for file_path in (bed, bim, fam):
        if not file_path.is_file():
            invalid.append(f"missing: {file_path}")
        elif file_path.stat().st_size <= 0:
            invalid.append(f"empty: {file_path}")

    if invalid:
        raise FileNotFoundError(
            "Invalid PLINK dataset for plotting: " + "; ".join(invalid)
        )

    return str(prefix)


class PlottingStep(PipelineStep):
    step_id = "plots"
    name = "Pipeline Visualization"
    description = "Generate phenotype and genotype statistics plots."
    version = "1.1"

    @staticmethod
    def _resolve_phenotype(context: PipelineContext) -> Optional[str]:
        value = (
            context.get_input("phenotype_file")
            or context.get_input("phenotype")
            or context.get_input("pheno")
        )

        if not value:
            return None

        return str(
            _require_nonempty_file(
                value,
                "phenotype_file",
            )
        )

    @staticmethod
    def _resolve_plink_prefix(context: PipelineContext) -> Optional[str]:
        value = (
            context.get_input("plink_prefix")
            or context.get_input("bed_prefix")
        )

        return _normalize_plink_prefix(value)

    def execute(self, context: PipelineContext) -> None:
        phenotype = self._resolve_phenotype(context)
        bed_prefix = self._resolve_plink_prefix(context)

        out_dir = Path(context.plots_dir).expanduser().resolve()
        out_dir.mkdir(parents=True, exist_ok=True)

        plotter = Plot()
        generated_plots: Dict[str, str] = {}

        if phenotype is not None:
            pheno_pdf = out_dir / "phenotype_statistics.pdf"

            try:
                plotter.plot_pheno_statistics(
                    pheno_file=phenotype,
                    pheno_stats_name=str(pheno_pdf),
                )
            except Exception as exc:
                raise PlottingWrapperError(
                    f"Phenotype statistics plotting failed for: {phenotype}"
                ) from exc

            phenotype_statistics_pdf = _validate_output_file(
                pheno_pdf,
                "phenotype statistics PDF",
            )

            generated_plots["phenotype_statistics_pdf"] = phenotype_statistics_pdf

            self.add_output(
                "phenotype_statistics_pdf",
                phenotype_statistics_pdf,
            )

        if bed_prefix is not None and phenotype is not None:
            geno_pdf = out_dir / "genotype_statistics.pdf"

            try:
                bed = Bed(
                    bed_prefix,
                    count_A1=False,
                )

                pheno = Pheno(
                    phenotype,
                )

                plotter.plot_geno_statistics(
                    bed=bed,
                    pheno=pheno,
                    geno_stats_name=str(geno_pdf),
                )

            except Exception as exc:
                raise PlottingWrapperError(
                    "Genotype statistics plotting failed for "
                    f"PLINK dataset '{bed_prefix}' and phenotype '{phenotype}'."
                ) from exc

            genotype_statistics_pdf = _validate_output_file(
                geno_pdf,
                "genotype statistics PDF",
            )

            generated_plots["genotype_statistics_pdf"] = genotype_statistics_pdf

            self.add_output(
                "genotype_statistics_pdf",
                genotype_statistics_pdf,
            )

        elif bed_prefix is not None and phenotype is None:
            print(
                "[PLOTS] PLINK genotype data were supplied without a phenotype file. "
                "Genotype statistics plotting requires both genotype and phenotype data, "
                "so no genotype statistics report was generated."
            )

        self.add_output(
            "plots",
            generated_plots,
        )

        self.add_output(
            "plots_dir",
            str(out_dir),
        )

        generated = len(generated_plots)

        if generated == 0:
            self.result.message = (
                "Pipeline visualization completed with no generated reports "
                "because no usable phenotype input was supplied."
            )
        elif generated == 1:
            self.result.message = (
                "Pipeline visualization completed successfully (1 report generated)."
            )
        else:
            self.result.message = (
                f"Pipeline visualization completed successfully "
                f"({generated} reports generated)."
            )


def create_step() -> PlottingStep:
    return PlottingStep()


__all__ = [
    "PlottingWrapperError",
    "PlottingStep",
    "create_step",
]