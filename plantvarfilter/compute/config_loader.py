"""
PlantOmicsGWAS Compute Engine

Configuration Loader and Validator

Loads YAML configuration files, applies HPC array-task overrides, validates
top-level structure, parses enabled workflow steps strictly, and verifies
that required workflow inputs can be satisfied by configuration values or
outputs produced by preceding enabled steps.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Mapping

import yaml

from plantvarfilter.hpc.array_resolver import apply_array_task_to_config

from .workflow_registry import WORKFLOW_STEPS, validate_workflow


REQUIRED_TOP_LEVEL_KEYS = [
    "project",
    "input",
    "output",
    "compute",
    "steps",
]

MAPPING_SECTIONS = {
    "project",
    "input",
    "output",
    "compute",
    "steps",
}

INPUT_ALIASES = {
    "reference_fasta": [
        "reference_fasta",
        "reference",
        "genome",
    ],
    "fastq_dir": [
        "fastq_dir",
        "reads_dir",
        "raw_reads",
        "samples_file",
    ],
    "reads1": [
        "reads1",
        "r1",
        "fastq_r1",
    ],
    "reads2": [
        "reads2",
        "r2",
        "fastq_r2",
    ],
    "bam_file": [
        "bam_file",
        "bam",
        "alignment_bam",
        "final_bam",
    ],
    "final_bam": [
        "final_bam",
        "sorted_bam",
        "bam_file",
        "bam",
    ],
    "raw_vcf": [
        "raw_vcf",
        "vcf",
    ],
    "filtered_vcf": [
        "filtered_vcf",
        "vcf",
    ],
    "phenotype_file": [
        "phenotype_file",
        "phenotype",
        "pheno",
    ],
    "covariates_file": [
        "covariates_file",
        "covar",
    ],
    "plink_prefix": [
        "plink_prefix",
        "bed_prefix",
    ],
    "bed_prefix": [
        "bed_prefix",
        "plink_prefix",
    ],
    "gff_file": [
        "gff_file",
        "gtf_file",
        "annotation_file",
    ],
    "gwas_results": [
        "gwas_results",
        "gwas_file",
    ],
    "gff_dir": [
        "gff_dir",
        "pav_input",
    ],
    "pav_input": [
        "pav_input",
        "gff_dir",
    ],
    "pav_matrix": [
        "pav_matrix",
    ],
    "pangwas_results": [
        "pangwas_results",
    ],
    "chromosomes": [
        "chromosomes",
    ],
    "samples": [
        "samples",
    ],
}


class ConfigError(ValueError):
    """Raised when PlantOmicsGWAS configuration is invalid."""


def _parse_bool(value: Any, label: str) -> bool:
    """
    Parse a strict boolean configuration value.

    Accepted true values:
        True, 1, "1", "true", "yes", "y", "on"

    Accepted false values:
        False, 0, "0", "false", "no", "n", "off", ""
    """
    if isinstance(value, bool):
        return value

    if isinstance(value, int) and value in (0, 1):
        return bool(value)

    if isinstance(value, str):
        normalized = value.strip().lower()

        if normalized in {"1", "true", "yes", "y", "on"}:
            return True

        if normalized in {"0", "false", "no", "n", "off", ""}:
            return False

    raise ConfigError(
        f"Invalid boolean value for {label}: {value!r}."
    )


def _has_value(value: Any) -> bool:
    """
    Return whether a configuration value should count as supplied.

    False and numeric zero are treated as legitimate configured values.
    None and empty strings are treated as missing.
    """
    if value is None:
        return False

    if isinstance(value, str):
        return bool(value.strip())

    return True


def load_config(config_path: str | Path) -> Dict[str, Any]:
    """
    Load, normalize, and validate one PlantOmicsGWAS YAML configuration.
    """
    path = Path(config_path).expanduser()

    if not path.is_file():
        raise FileNotFoundError(
            f"Config file not found: {path}"
        )

    try:
        with path.open(
            "r",
            encoding="utf-8",
        ) as handle:
            config = yaml.safe_load(
                handle
            )

    except yaml.YAMLError as exc:
        raise ConfigError(
            f"Invalid YAML in config file '{path}': {exc}"
        ) from exc

    except OSError as exc:
        raise ConfigError(
            f"Could not read config file '{path}': {exc}"
        ) from exc

    if not isinstance(config, dict):
        raise ConfigError(
            "Config file must contain a top-level YAML mapping."
        )

    try:
        config = apply_array_task_to_config(
            config
        )

    except Exception as exc:
        raise ConfigError(
            f"Failed to apply HPC array-task configuration: {exc}"
        ) from exc

    if not isinstance(config, dict):
        raise ConfigError(
            "Array-task configuration resolution must return a mapping."
        )

    validate_config(
        config
    )

    return config


def validate_config(
    config: Dict[str, Any],
) -> bool:
    """
    Validate top-level configuration structure and workflow requirements.
    """
    if not isinstance(config, dict):
        raise ConfigError(
            "Configuration must be a dictionary."
        )

    missing = [
        key
        for key in REQUIRED_TOP_LEVEL_KEYS
        if key not in config
    ]

    if missing:
        raise ConfigError(
            "Missing required config sections: "
            + ", ".join(missing)
        )

    for section_name in MAPPING_SECTIONS:
        section = config.get(
            section_name
        )

        if not isinstance(section, Mapping):
            raise ConfigError(
                f"'{section_name}' section must be a dictionary."
            )

    enabled_steps = get_enabled_steps(
        config
    )

    try:
        validate_workflow(
            enabled_steps
        )
    except (KeyError, ValueError) as exc:
        raise ConfigError(
            str(exc)
        ) from exc

    enabled_step_set = set(
        enabled_steps
    )

    produced_outputs = set()
    completed_steps = set()

    for step_id in enabled_steps:
        step = WORKFLOW_STEPS[
            step_id
        ]

        for dependency_id in step.dependencies:
            if dependency_id not in enabled_step_set:
                raise ConfigError(
                    f"Step '{step_id}' depends on "
                    f"'{dependency_id}', but '{dependency_id}' "
                    "is not enabled."
                )

            if dependency_id not in completed_steps:
                raise ConfigError(
                    f"Step '{step_id}' depends on "
                    f"'{dependency_id}', but the dependency appears "
                    "after it in the configured workflow order."
                )

        for required_input in step.required_inputs:
            if has_config_input(
                config,
                required_input,
            ):
                continue

            if required_input in produced_outputs:
                continue

            raise ConfigError(
                f"Step '{step_id}' requires input "
                f"'{required_input}', but it was not found in "
                "the configuration and is not produced by any "
                "preceding enabled step."
            )

        produced_outputs.update(
            step.outputs
        )

        completed_steps.add(
            step_id
        )

    return True


def get_enabled_steps(
    config: Dict[str, Any],
) -> List[str]:
    """
    Return enabled workflow steps in configured order.

    Step enable/disable values are parsed strictly rather than using Python
    truthiness, preventing values such as ``\"false\"`` from being treated
    as enabled.
    """
    steps = config.get(
        "steps",
        {},
    )

    if not isinstance(steps, Mapping):
        raise ConfigError(
            "'steps' section must be a dictionary."
        )

    enabled_steps: List[str] = []

    for step_id, enabled in steps.items():
        if not isinstance(step_id, str) or not step_id.strip():
            raise ConfigError(
                "Workflow step IDs must be non-empty strings."
            )

        normalized_step_id = step_id.strip()

        is_enabled = _parse_bool(
            enabled,
            f"steps.{normalized_step_id}",
        )

        if is_enabled:
            enabled_steps.append(
                normalized_step_id
            )

    return enabled_steps


def has_config_input(
    config: Dict[str, Any],
    input_name: str,
) -> bool:
    """
    Return whether a workflow input is supplied explicitly in configuration.

    Both ``input`` and ``output`` sections are inspected for compatibility
    with existing PlantOmicsGWAS configurations.
    """
    if not isinstance(input_name, str) or not input_name.strip():
        raise ConfigError(
            "Workflow input name must be a non-empty string."
        )

    input_section = config.get(
        "input",
        {},
    )

    output_section = config.get(
        "output",
        {},
    )

    if not isinstance(input_section, Mapping):
        raise ConfigError(
            "'input' section must be a dictionary."
        )

    if not isinstance(output_section, Mapping):
        raise ConfigError(
            "'output' section must be a dictionary."
        )

    normalized_input_name = input_name.strip()

    possible_names = INPUT_ALIASES.get(
        normalized_input_name,
        [normalized_input_name],
    )

    for name in possible_names:
        if (
            name in input_section
            and _has_value(input_section[name])
        ):
            return True

        if (
            name in output_section
            and _has_value(output_section[name])
        ):
            return True

    return False


__all__ = [
    "REQUIRED_TOP_LEVEL_KEYS",
    "MAPPING_SECTIONS",
    "INPUT_ALIASES",
    "ConfigError",
    "load_config",
    "validate_config",
    "get_enabled_steps",
    "has_config_input",
]