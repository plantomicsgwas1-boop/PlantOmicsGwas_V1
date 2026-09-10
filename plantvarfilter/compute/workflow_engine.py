"""
PlantOmicsGWAS Compute Workflow Engine

Builds, validates, previews, and executes configured workflows.

Responsibilities
----------------
1. Load the project configuration.
2. Resolve enabled workflow step IDs.
3. Validate consistency between workflow_registry.py and the executable
   core pipeline factory.
4. Validate workflow ordering and declared dependencies.
5. Validate that required external inputs are available before execution.
6. Produce an informative, read-only dry-run plan.
7. Instantiate PipelineStep objects lazily only during real execution.
8. Delegate runtime execution to PipelineRunner.

The workflow registry remains the source of workflow metadata, while
plantvarfilter.core.pipeline_factory remains the source of executable
PipelineStep implementations.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Mapping, Set

from plantvarfilter.core import PipelineContext, PipelineRunner
from plantvarfilter.core.pipeline_factory import (
    PipelineFactoryError,
    create_steps,
    get_step_import_target,
    list_available_steps,
)

from .config_loader import get_enabled_steps, has_config_input, load_config
from .workflow_registry import WORKFLOW_STEPS, WorkflowStep


class WorkflowEngineError(RuntimeError):
    """Raised when workflow construction, validation, or execution fails."""


class WorkflowEngine:
    """
    Validate and execute a PlantOmicsGWAS workflow.

    Notes
    -----
    ``workflow_registry.py`` describes workflow metadata and relationships.

    ``pipeline_factory.py`` defines the executable PipelineStep classes.

    This engine explicitly validates that both views remain synchronized
    before execution.
    """

    def __init__(self, config_path: str | Path):
        self.config_path = str(Path(config_path).expanduser())
        self.config: Dict[str, Any] = load_config(self.config_path)

        self.enabled_step_ids: List[str] = list(
            get_enabled_steps(self.config)
        )

        self._validate_enabled_step_ids()

        self.workflow_steps: List[WorkflowStep] = [
            WORKFLOW_STEPS[step_id]
            for step_id in self.enabled_step_ids
        ]

        self._validate_registry_factory_sync()
        self._validate_workflow_dependencies()
        self._validate_required_inputs()

        output_cfg = self.config.get("output", {})

        if not isinstance(output_cfg, Mapping):
            raise WorkflowEngineError(
                "Configuration section 'output' must be a mapping."
            )

        output_dir = output_cfg.get("dir")

        if not isinstance(output_dir, (str, Path)) or not str(output_dir).strip():
            raise WorkflowEngineError(
                "Configuration must define a non-empty 'output.dir'."
            )

        self.output_dir = Path(output_dir).expanduser()

        self.context = PipelineContext(
            config=self.config,
            config_path=self.config_path,
        )

    def _validate_enabled_step_ids(self) -> None:
        """
        Validate enabled workflow IDs before looking up registry metadata.
        """
        if not self.enabled_step_ids:
            raise WorkflowEngineError(
                "No workflow steps are enabled in the configuration."
            )

        seen: Set[str] = set()
        duplicates: List[str] = []

        for step_id in self.enabled_step_ids:
            if not isinstance(step_id, str) or not step_id.strip():
                raise WorkflowEngineError(
                    "Enabled workflow step IDs must be non-empty strings."
                )

            if step_id in seen and step_id not in duplicates:
                duplicates.append(step_id)

            seen.add(step_id)

        if duplicates:
            duplicate_text = ", ".join(sorted(duplicates))

            raise WorkflowEngineError(
                f"Workflow contains duplicate step IDs: {duplicate_text}. "
                "Each step may occur only once."
            )

        unknown_registry_steps = [
            step_id
            for step_id in self.enabled_step_ids
            if step_id not in WORKFLOW_STEPS
        ]

        if unknown_registry_steps:
            unknown_text = ", ".join(sorted(unknown_registry_steps))
            available = ", ".join(sorted(WORKFLOW_STEPS.keys()))

            raise WorkflowEngineError(
                f"Workflow contains step IDs that are not registered: "
                f"{unknown_text}. Registered steps: {available}"
            )

    def _validate_registry_factory_sync(self) -> None:
        """
        Ensure every enabled registry step has an executable factory target.

        This validation is static and does not import step modules, so optional
        heavy dependencies remain lazily loaded.
        """
        factory_steps = set(list_available_steps())

        missing_from_factory = [
            step_id
            for step_id in self.enabled_step_ids
            if step_id not in factory_steps
        ]

        if missing_from_factory:
            missing_text = ", ".join(sorted(missing_from_factory))

            raise WorkflowEngineError(
                "Workflow registry / pipeline factory mismatch. "
                "The following enabled step IDs are registered but have no "
                f"executable factory mapping: {missing_text}"
            )

        for workflow_step in self.workflow_steps:
            try:
                module_path, class_name = get_step_import_target(
                    workflow_step.step_id
                )
            except KeyError as exc:
                raise WorkflowEngineError(
                    f"Workflow step '{workflow_step.step_id}' has no "
                    "factory import target."
                ) from exc

            if not module_path or not class_name:
                raise WorkflowEngineError(
                    f"Factory target for step "
                    f"'{workflow_step.step_id}' is incomplete."
                )

    def _validate_workflow_dependencies(self) -> None:
        """
        Validate declared workflow dependencies and execution order.

        A dependency listed in workflow_registry.py must:
        - exist in the registry;
        - be enabled in the current workflow;
        - appear before the dependent step.

        Steps intentionally designed to consume external user inputs should
        declare no unconditional producer dependency in the registry.
        """
        enabled_positions = {
            step_id: index
            for index, step_id in enumerate(self.enabled_step_ids)
        }

        for step in self.workflow_steps:
            dependencies = list(step.dependencies or [])

            for dependency in dependencies:
                if dependency not in WORKFLOW_STEPS:
                    raise WorkflowEngineError(
                        f"Workflow registry error: step '{step.step_id}' "
                        f"declares unknown dependency '{dependency}'."
                    )

                if dependency not in enabled_positions:
                    raise WorkflowEngineError(
                        f"Workflow step '{step.step_id}' requires "
                        f"dependency '{dependency}', but that dependency "
                        "is not enabled in the current workflow."
                    )

                if enabled_positions[dependency] >= enabled_positions[step.step_id]:
                    raise WorkflowEngineError(
                        f"Workflow order is invalid: step '{step.step_id}' "
                        f"depends on '{dependency}', but the dependency does "
                        "not appear earlier in the execution order."
                    )

    def _get_config_input_mapping(self) -> Dict[str, Any]:
        """
        Return the configured external input mapping.
        """
        input_cfg = self.config.get("input", {})

        if not isinstance(input_cfg, Mapping):
            raise WorkflowEngineError(
                "Configuration section 'input' must be a mapping."
            )

        return dict(input_cfg)

    def _collect_upstream_output_names(
        self,
        stop_before_step_id: str,
    ) -> Set[str]:
        """
        Return output names declared by enabled steps appearing before a step.
        """
        output_names: Set[str] = set()

        for step in self.workflow_steps:
            if step.step_id == stop_before_step_id:
                break

            for output_name in step.outputs or []:
                if isinstance(output_name, str) and output_name.strip():
                    output_names.add(output_name.strip())

        return output_names

    def _validate_required_inputs(self) -> None:
        """
        Validate required inputs declared by enabled workflow steps.

        A required input is considered satisfiable if it is either:
        - explicitly available through the configuration input aliases; or
        - declared as an output of an earlier enabled step.

        This is a metadata-level preflight check. Individual PipelineStep
        wrappers remain responsible for detailed path, format, and content
        validation at runtime.
        """
        for step in self.workflow_steps:
            required_inputs = list(step.required_inputs or [])

            if not required_inputs:
                continue

            upstream_outputs = self._collect_upstream_output_names(
                stop_before_step_id=step.step_id
            )

            missing: List[str] = []

            for input_name in required_inputs:
                if has_config_input(self.config, input_name):
                    continue

                if input_name in upstream_outputs:
                    continue

                missing.append(input_name)

            if missing:
                missing_text = ", ".join(sorted(missing))

                raise WorkflowEngineError(
                    f"Workflow step '{step.step_id}' is missing required "
                    f"input(s): {missing_text}. Provide them in the "
                    "configuration using a supported input name/alias or "
                    "enable an earlier step that produces them."
                )

    def prepare_directories(self) -> None:
        """
        Create runtime output directories before real execution.
        """
        self.context.prepare_directories()

    def print_plan(self) -> None:
        """
        Print the validated workflow overview.
        """
        print("\nPlantOmicsGWAS Compute Engine")
        print("=" * 60)
        print(f"Project : {self.context.project_name}")
        print(f"Config  : {self.config_path}")
        print(f"Output  : {self.context.output_dir}")

        print("\nWorkflow:")

        for idx, step in enumerate(self.workflow_steps, start=1):
            print(
                f"{idx:02d}. "
                f"[{step.category}] "
                f"{step.step_id} "
                f"- {step.name}"
            )

        print("=" * 60)

    def _format_input_sources(
        self,
        step: WorkflowStep,
    ) -> List[str]:
        """
        Describe how each required input is expected to be satisfied.
        """
        upstream_outputs = self._collect_upstream_output_names(
            stop_before_step_id=step.step_id
        )

        lines: List[str] = []

        for input_name in step.required_inputs or []:
            if has_config_input(self.config, input_name):
                lines.append(
                    f"{input_name} <- config input"
                )
            elif input_name in upstream_outputs:
                lines.append(
                    f"{input_name} <- upstream workflow output"
                )
            else:
                lines.append(
                    f"{input_name} <- unresolved"
                )

        return lines

    def dry_run(self) -> None:
        """
        Print a validated execution plan without creating directories or
        importing executable step modules.

        Dry-run intentionally remains read-only and does not instantiate
        PipelineStep classes or load optional heavy Python dependencies.
        """
        self.print_plan()

        print("\nExecution Plan")
        print("=" * 60)

        for idx, step in enumerate(self.workflow_steps, start=1):
            module_path, class_name = get_step_import_target(
                step.step_id
            )

            print(f"{idx:02d}. {step.step_id}")
            print(
                f"     Executable : "
                f"{module_path}.{class_name}"
            )

            registry_module = getattr(step, "module", None)

            if registry_module:
                print(
                    f"     Registry   : {registry_module}"
                )

            if step.dependencies:
                print(
                    f"     Depends    : "
                    f"{', '.join(step.dependencies)}"
                )
            else:
                print("     Depends    : none")

            if step.required_inputs:
                print(
                    f"     Required   : "
                    f"{', '.join(step.required_inputs)}"
                )

                for source_line in self._format_input_sources(step):
                    print(
                        f"                  {source_line}"
                    )
            else:
                print("     Required   : none")

            if step.optional_inputs:
                print(
                    f"     Optional   : "
                    f"{', '.join(step.optional_inputs)}"
                )

            if step.outputs:
                print(
                    f"     Outputs    : "
                    f"{', '.join(step.outputs)}"
                )

            print()

        print("=" * 60)
        print(
            "Dry-run validation completed successfully. "
            "No workflow steps were executed."
        )

    def _create_pipeline_steps(self):
        """
        Instantiate executable PipelineStep objects for real execution only.
        """
        try:
            return create_steps(
                self.enabled_step_ids
            )
        except (
            PipelineFactoryError,
            ImportError,
            KeyError,
        ) as exc:
            raise WorkflowEngineError(
                f"Failed to construct executable workflow: {exc}"
            ) from exc

    def run(self) -> None:
        """
        Execute the validated workflow.
        """
        self.prepare_directories()
        self.print_plan()

        pipeline_steps = self._create_pipeline_steps()

        runner = PipelineRunner(
            context=self.context,
            steps=pipeline_steps,
            stop_on_error=True,
        )

        result = runner.run()

        if not result.success:
            raise WorkflowEngineError(
                "Workflow execution failed. Review the failed step "
                "result and preceding execution messages for details."
            )

        print("\nWorkflow completed successfully.")


def run_workflow(
    config_path: str | Path,
    dry_run: bool = False,
) -> None:
    """
    Run or preview a PlantOmicsGWAS workflow from a configuration file.
    """
    engine = WorkflowEngine(
        config_path
    )

    if dry_run:
        engine.dry_run()
    else:
        engine.run()


__all__ = [
    "WorkflowEngineError",
    "WorkflowEngine",
    "run_workflow",
]