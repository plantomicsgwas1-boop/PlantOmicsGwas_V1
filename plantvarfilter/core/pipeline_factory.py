"""
PlantOmicsGWAS Core Pipeline Factory

Converts workflow step IDs into executable PipelineStep objects.

Design principles
-----------------
1. Pipeline modules are imported lazily. Importing this module does not
   import optional heavy dependencies such as fastlmm, pysnptools,
   xgboost, cyvcf2, or graph-tooling wrappers.

2. Step mappings are validated when a step is instantiated:
   - the requested step ID must be registered;
   - the target module must be importable;
   - the configured class must exist;
   - the configured object must be a PipelineStep subclass;
   - the instantiated step must expose the expected step_id.

3. Import failures are reported accurately. Missing third-party optional
   dependencies are distinguished from broken internal PlantOmicsGWAS
   imports whenever possible.

4. The factory remains independent of workflow_registry.py. Registry /
   factory synchronization is validated by the workflow layer rather than
   introducing a circular dependency here.

5. Pangenome graph construction, graph genotyping, variant-PAV conversion,
   and PanGWAS are represented as separate executable pipeline steps.
"""

from __future__ import annotations

from importlib import import_module
from typing import Dict, Iterable, List, Tuple, Type

from plantvarfilter.core.step import PipelineStep


class PipelineFactoryError(RuntimeError):
    """Raised when a pipeline step cannot be constructed correctly."""


# step_id -> (module_path, class_name)
#
# Nothing referenced below is imported until create_step() or
# step_is_installed() explicitly requests it.
_STEP_IMPORT_MAP: Dict[str, Tuple[str, str]] = {
    "reference_indexing": (
        "plantvarfilter.core.pipelines.reference",
        "ReferenceIndexingStep",
    ),

    "fastq_qc": (
        "plantvarfilter.core.pipelines.qc",
        "FastqQCStep",
    ),

    "alignment": (
        "plantvarfilter.core.pipelines.alignment",
        "AlignmentStep",
    ),

    "bam_processing": (
        "plantvarfilter.core.pipelines.bam",
        "BamProcessingStep",
    ),

    "variant_calling": (
        "plantvarfilter.core.pipelines.variants",
        "VariantCallingStep",
    ),

    "bcftools_processing": (
        "plantvarfilter.core.pipelines.variants",
        "BCFtoolsProcessingStep",
    ),

    "vcf_quality": (
        "plantvarfilter.core.pipelines.vcf_quality",
        "VCFQualityStep",
    ),

    "vcf_to_plink": (
        "plantvarfilter.core.pipelines.plink",
        "VCFToPLINKStep",
    ),

    "annotation": (
        "plantvarfilter.core.pipelines.annotation",
        "AnnotationStep",
    ),

    "gwas": (
        "plantvarfilter.core.pipelines.gwas",
        "GWASStep",
    ),

    "batch_gwas": (
        "plantvarfilter.core.pipelines.gwas",
        "BatchGWASStep",
    ),

    "genomic_prediction": (
        "plantvarfilter.core.pipelines.prediction",
        "GenomicPredictionStep",
    ),

    "ld_analysis": (
        "plantvarfilter.core.pipelines.ld",
        "LDAnalysisStep",
    ),

    "plots": (
        "plantvarfilter.core.pipelines.plots",
        "PlottingStep",
    ),

    "pangenome_graph": (
        "plantvarfilter.core.pipelines.pangenome",
        "PangenomeGraphStep",
    ),

    "graph_genotyping": (
        "plantvarfilter.core.pipelines.pangenome",
        "GraphGenotypingStep",
    ),

    "pav_matrix": (
        "plantvarfilter.core.pipelines.pangenome",
        "PAVMatrixStep",
    ),

    "vcf_pav": (
        "plantvarfilter.core.pipelines.pangenome",
        "VCFPAVStep",
    ),

    "pangwas": (
        "plantvarfilter.core.pipelines.pangenome",
        "PanGWASStep",
    ),

    "pangwas_plots": (
        "plantvarfilter.core.pipelines.pangenome",
        "PanGWASPlotsStep",
    ),
}


# Friendly installation hint for steps that can require optional packages.
#
# This is only a hint. It must not be used to classify every ImportError as
# a missing optional dependency.
_STEP_EXTRA_HINT: Dict[str, str] = {
    "gwas": "gwas",
    "batch_gwas": "gwas",
    "genomic_prediction": "all",
    "plots": "gwas",
    "pangenome_graph": "all",
    "graph_genotyping": "all",
    "vcf_pav": "all",
    "pav_matrix": "all",
    "pangwas": "all",
    "pangwas_plots": "all",
}


def list_available_steps() -> List[str]:
    """Return all executable step IDs known to the core factory."""
    return sorted(_STEP_IMPORT_MAP.keys())


def get_step_import_target(step_id: str) -> Tuple[str, str]:
    """
    Return the configured (module_path, class_name) for a step.

    This function performs no import and is therefore safe to use during
    workflow validation and dry-run planning.
    """

    if step_id not in _STEP_IMPORT_MAP:
        available = ", ".join(list_available_steps())
        raise KeyError(
            f"Unknown pipeline step '{step_id}'. "
            f"Available steps: {available}"
        )

    return _STEP_IMPORT_MAP[step_id]


def _is_internal_module_name(module_name: str | None) -> bool:
    """
    Return True when an import failure refers to PlantOmicsGWAS itself.

    A missing ``plantvarfilter.*`` module generally represents a broken
    internal import or packaging problem rather than an optional dependency.
    """

    if not module_name:
        return False

    return (
        module_name == "plantvarfilter"
        or module_name.startswith("plantvarfilter.")
    )


def _format_optional_dependency_error(
    step_id: str,
    missing_module: str,
    exc: BaseException,
) -> ImportError:
    """Build a user-facing error for a missing third-party dependency."""

    extra = _STEP_EXTRA_HINT.get(step_id, "all")

    return ImportError(
        f"Step '{step_id}' could not be loaded because the Python module "
        f"'{missing_module}' is not installed.\n"
        f"This step may require optional PlantOmicsGWAS dependencies.\n"
        f"Install the recommended extra with:\n"
        f'    pip install "plantomicsgwas[{extra}]"\n'
        f"Original import error: {exc}"
    )


def _import_step_module(step_id: str, module_path: str):
    """
    Import a step module with diagnostic handling.

    ModuleNotFoundError for third-party modules is treated as a likely
    optional-dependency problem. Missing PlantOmicsGWAS modules and other
    ImportError failures are reported as internal/import integration errors
    instead of incorrectly suggesting that pip extras will necessarily fix
    them.
    """

    try:
        return import_module(module_path)

    except ModuleNotFoundError as exc:
        missing_module = exc.name or ""

        if _is_internal_module_name(missing_module):
            raise PipelineFactoryError(
                f"Failed to load pipeline step '{step_id}'. "
                f"The internal PlantOmicsGWAS module '{missing_module}' "
                f"could not be imported while loading '{module_path}'. "
                f"This indicates an internal import, packaging, or "
                f"installation problem.\n"
                f"Original error: {exc}"
            ) from exc

        raise _format_optional_dependency_error(
            step_id=step_id,
            missing_module=missing_module or "<unknown>",
            exc=exc,
        ) from exc

    except ImportError as exc:
        raise PipelineFactoryError(
            f"Failed to import module '{module_path}' for pipeline step "
            f"'{step_id}'. The module was found, but an import inside it "
            f"failed. This may indicate an incompatible dependency version, "
            f"a missing symbol, or an internal code problem.\n"
            f"Original error: {exc}"
        ) from exc

    except Exception as exc:
        raise PipelineFactoryError(
            f"Unexpected error while importing module '{module_path}' "
            f"for pipeline step '{step_id}': "
            f"{type(exc).__name__}: {exc}"
        ) from exc


def _get_step_class(
    step_id: str,
    module,
    module_path: str,
    class_name: str,
) -> Type[PipelineStep]:
    """Resolve and validate the PipelineStep class from an imported module."""

    try:
        step_cls = getattr(module, class_name)
    except AttributeError as exc:
        raise PipelineFactoryError(
            f"Pipeline factory mapping for step '{step_id}' is invalid. "
            f"Module '{module_path}' does not define the expected class "
            f"'{class_name}'."
        ) from exc

    if not isinstance(step_cls, type):
        raise PipelineFactoryError(
            f"Pipeline factory mapping for step '{step_id}' is invalid. "
            f"'{module_path}.{class_name}' exists but is not a class."
        )

    if not issubclass(step_cls, PipelineStep):
        raise PipelineFactoryError(
            f"Pipeline factory mapping for step '{step_id}' is invalid. "
            f"Class '{module_path}.{class_name}' must inherit from "
            f"PipelineStep."
        )

    return step_cls


def _instantiate_step(
    step_id: str,
    step_cls: Type[PipelineStep],
) -> PipelineStep:
    """Instantiate a PipelineStep and validate its runtime identity."""

    try:
        step = step_cls()
    except Exception as exc:
        raise PipelineFactoryError(
            f"Failed to instantiate pipeline step '{step_id}' using "
            f"class '{step_cls.__module__}.{step_cls.__name__}'. "
            f"Constructor raised {type(exc).__name__}: {exc}"
        ) from exc

    actual_step_id = getattr(step, "step_id", None)

    if not isinstance(actual_step_id, str) or not actual_step_id.strip():
        raise PipelineFactoryError(
            f"Pipeline step class "
            f"'{step_cls.__module__}.{step_cls.__name__}' does not expose "
            f"a valid non-empty string 'step_id'."
        )

    if actual_step_id != step_id:
        raise PipelineFactoryError(
            f"Pipeline step identity mismatch: factory requested "
            f"'{step_id}', but class "
            f"'{step_cls.__module__}.{step_cls.__name__}' declares "
            f"step_id='{actual_step_id}'."
        )

    return step


def create_step(step_id: str) -> PipelineStep:
    """
    Create and validate one executable pipeline step.

    Imports are lazy: only the module required by ``step_id`` is imported.
    """

    module_path, class_name = get_step_import_target(step_id)

    module = _import_step_module(
        step_id=step_id,
        module_path=module_path,
    )

    step_cls = _get_step_class(
        step_id=step_id,
        module=module,
        module_path=module_path,
        class_name=class_name,
    )

    return _instantiate_step(
        step_id=step_id,
        step_cls=step_cls,
    )


def create_steps(step_ids: Iterable[str]) -> List[PipelineStep]:
    """
    Create executable PipelineStep objects in the supplied workflow order.

    Duplicate step IDs are rejected because checkpointing and output
    propagation use step_id as an identity key. Executing the same step ID
    twice in one workflow would therefore be ambiguous.
    """

    requested = list(step_ids)

    seen = set()
    duplicates = []

    for step_id in requested:
        if step_id in seen and step_id not in duplicates:
            duplicates.append(step_id)

        seen.add(step_id)

    if duplicates:
        duplicate_text = ", ".join(sorted(duplicates))
        raise PipelineFactoryError(
            f"Workflow contains duplicate pipeline step IDs: "
            f"{duplicate_text}. Each step_id may occur only once in a "
            f"single executable workflow."
        )

    return [create_step(step_id) for step_id in requested]


def step_is_installed(step_id: str) -> bool:
    """
    Return whether a step module can currently be imported.

    Notes
    -----
    This is an importability check, not a purely static package-presence
    check. Importing the target step module may import that step's optional
    dependencies. The function never instantiates the PipelineStep and never
    propagates an import-related exception.

    Unknown step IDs return False.
    """

    if step_id not in _STEP_IMPORT_MAP:
        return False

    module_path, class_name = _STEP_IMPORT_MAP[step_id]

    try:
        module = import_module(module_path)
        step_cls = getattr(module, class_name)
    except (ImportError, AttributeError):
        return False
    except Exception:
        return False

    return (
        isinstance(step_cls, type)
        and issubclass(step_cls, PipelineStep)
    )


__all__ = [
    "PipelineFactoryError",
    "list_available_steps",
    "get_step_import_target",
    "create_step",
    "create_steps",
    "step_is_installed",
]