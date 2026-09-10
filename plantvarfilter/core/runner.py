"""
PlantOmicsGWAS Core

Pipeline Runner

Executes a sequence of PipelineStep objects while supporting safe
checkpoint-based resume, runtime output propagation, collision protection,
and pipeline-level result reporting.
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, List, Mapping

from .checkpoint import CheckpointManager
from .context import PipelineContext, PipelineContextError
from .results import PipelineResult, StepResult
from .step import PipelineStep


class PipelineRunnerError(RuntimeError):
    """Raised when pipeline execution cannot proceed safely."""


class PipelineRunner:
    """
    Execute a workflow of PipelineStep objects.

    Responsibilities
    ----------------
    - execute steps in configured order;
    - support validated checkpoint resume;
    - propagate successful outputs into runtime inputs;
    - prevent silent runtime input collisions;
    - save resumable checkpoints only after successful execution;
    - stop on failure when configured;
    - produce a PipelineResult summary.
    """

    def __init__(
        self,
        context: PipelineContext,
        steps: Iterable[PipelineStep],
        stop_on_error: bool = True,
    ):
        if not isinstance(context, PipelineContext):
            raise TypeError(
                "PipelineRunner context must be a PipelineContext instance."
            )

        self.context = context
        self.steps: List[PipelineStep] = list(steps)
        self.stop_on_error = self._parse_bool(
            stop_on_error,
            "stop_on_error",
        )

        self._validate_steps()

        self.result = PipelineResult(
            project_name=self.context.project_name
        )

        self.checkpoints = CheckpointManager(
            output_dir=self.context.output_dir,
            enabled=self.context.resume,
        )

    @staticmethod
    def _parse_bool(value: Any, label: str) -> bool:
        """
        Parse a strict boolean runtime option.

        This avoids Python truthiness problems such as bool("false") == True.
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

        raise PipelineRunnerError(
            f"Invalid {label} value: {value!r}. Expected a boolean."
        )

    def _validate_steps(self) -> None:
        """
        Validate the executable step sequence before runtime.
        """
        seen = set()

        for index, step in enumerate(self.steps, start=1):
            if not isinstance(step, PipelineStep):
                raise TypeError(
                    f"Pipeline step at position {index} is not a "
                    f"PipelineStep instance: {type(step).__name__}"
                )

            if not isinstance(step.step_id, str) or not step.step_id.strip():
                raise PipelineRunnerError(
                    f"Pipeline step at position {index} has an invalid step_id."
                )

            if step.step_id in seen:
                raise PipelineRunnerError(
                    f"Duplicate executable step_id '{step.step_id}' "
                    "in PipelineRunner."
                )

            seen.add(step.step_id)

    def _config_fingerprint(
        self,
        step: PipelineStep,
    ) -> str:
        """
        Compute a stable configuration fingerprint for checkpoint validation.

        Runtime-propagated inputs are excluded here and fingerprinted
        separately.
        """
        config_for_fingerprint: Dict[str, Any] = {}

        for key, value in self.context.config.items():
            if key == "input":
                continue

            config_for_fingerprint[key] = value

        config_for_fingerprint["_step_id"] = step.step_id
        config_for_fingerprint["_step_version"] = step.version

        return self.checkpoints.fingerprint_data(
            config_for_fingerprint
        )

    def _input_fingerprint(
        self,
        step: PipelineStep,
    ) -> str:
        """
        Compute the current runtime input fingerprint for one step.

        All currently available runtime inputs are included so changes in
        user inputs or upstream outputs invalidate stale checkpoints.
        """
        input_snapshot = self.context.runtime_inputs_snapshot()

        fingerprint_payload = {
            "step_id": step.step_id,
            "inputs": input_snapshot,
        }

        return self.checkpoints.fingerprint_inputs(
            fingerprint_payload
        )

    def _checkpoint_skip_result(
        self,
        step: PipelineStep,
        checkpoint_data: Mapping[str, Any],
    ) -> StepResult:
        """
        Build a skipped StepResult from a validated checkpoint.
        """
        result = StepResult(
            step_id=step.step_id
        )

        outputs = checkpoint_data.get(
            "outputs",
            {},
        )

        if not isinstance(outputs, Mapping):
            raise PipelineRunnerError(
                f"Validated checkpoint for step '{step.step_id}' "
                "contains invalid outputs."
            )

        for key, value in outputs.items():
            result.add_output(
                str(key),
                value,
            )

        stored_message = checkpoint_data.get(
            "message"
        )

        if stored_message:
            message = (
                "Skipped because a valid checkpoint exists. "
                f"Previous result: {stored_message}"
            )
        else:
            message = (
                "Skipped because a valid checkpoint exists."
            )

        result.skip(
            message=message
        )

        return result

    def _validate_output_propagation(
        self,
        step_result: StepResult,
        *,
        source: str,
    ) -> None:
        """
        Validate output propagation without mutating the runtime context.

        This allows checkpoint saving to occur only after we know the outputs
        can safely enter the runtime namespace, while also preventing runtime
        outputs from leaking into the context if checkpoint saving fails.
        """
        if not step_result.outputs:
            return

        current_inputs = self.context.runtime_inputs_snapshot()
        collisions = []

        for key, value in step_result.outputs.items():
            if not isinstance(key, str) or not key.strip():
                raise PipelineRunnerError(
                    f"Step '{step_result.step_id}' produced an invalid "
                    f"output key during {source}: {key!r}."
                )

            if key not in current_inputs:
                continue

            existing = current_inputs[key]

            if not self.context._values_equal(existing, value):
                collisions.append(
                    (
                        key,
                        existing,
                        value,
                    )
                )

        if collisions:
            details = "; ".join(
                f"{key}: existing={existing!r}, new={new!r}"
                for key, existing, new in collisions
            )

            raise PipelineRunnerError(
                f"Could not propagate outputs from step "
                f"'{step_result.step_id}' ({source}): "
                f"runtime input collision detected: {details}"
            )

    def _propagate_outputs(
        self,
        step_result: StepResult,
        *,
        source: str,
    ) -> None:
        """
        Propagate successful step outputs into the runtime input namespace.

        Collision protection is enforced by PipelineContext.update_inputs().
        """
        if not step_result.outputs:
            return

        try:
            self.context.update_inputs(
                step_result.outputs,
                overwrite=False,
            )
        except PipelineContextError as exc:
            raise PipelineRunnerError(
                f"Could not propagate outputs from step "
                f"'{step_result.step_id}' ({source}): {exc}"
            ) from exc

    def _invalidate_checkpoint(
        self,
        step: PipelineStep,
        reasons: List[str],
    ) -> None:
        """
        Remove an invalid checkpoint so the step can execute normally.
        """
        reason_text = "; ".join(
            reason
            for reason in reasons
            if reason
        )

        if reason_text:
            print(
                f"Checkpoint for '{step.step_id}' is not reusable: "
                f"{reason_text}"
            )
        else:
            print(
                f"Checkpoint for '{step.step_id}' is not reusable."
            )

        try:
            deleted = self.checkpoints.delete(
                step.step_id
            )
        except Exception as exc:
            raise PipelineRunnerError(
                f"Checkpoint for step '{step.step_id}' is invalid, "
                f"but it could not be removed: {exc}"
            ) from exc

        if deleted:
            print(
                f"Invalid checkpoint removed for '{step.step_id}'."
            )

    def _save_checkpoint(
        self,
        step: PipelineStep,
        step_result: StepResult,
        *,
        config_fingerprint: str,
        input_fingerprint: str,
    ) -> None:
        """
        Save a successful step result as a resumable checkpoint.
        """
        try:
            self.checkpoints.save(
                step_id=step.step_id,
                status="success",
                message=step_result.message,
                outputs=step_result.outputs,
                runtime=step_result.runtime,
                step_version=step.version,
                config_fingerprint=config_fingerprint,
                input_fingerprint=input_fingerprint,
                metadata={
                    "step_name": step.name,
                    "step_class": step.__class__.__name__,
                },
            )
        except Exception as exc:
            raise PipelineRunnerError(
                f"Step '{step.step_id}' completed successfully, "
                f"but its checkpoint could not be saved: {exc}"
            ) from exc

    def _print_step_result(
        self,
        step_result: StepResult,
    ) -> None:
        """
        Print one step execution summary.
        """
        print(
            f"Status : {step_result.status} | "
            f"Runtime: {step_result.runtime:.2f}s"
        )

        if step_result.message:
            print(
                f"Message: {step_result.message}"
            )

        if step_result.warnings:
            for warning in step_result.warnings:
                print(
                    f"Warning: {warning}"
                )

        if step_result.errors:
            for error in step_result.errors:
                print(
                    f"Error  : {error}"
                )

        if step_result.outputs:
            print("Outputs:")

            for key, value in step_result.outputs.items():
                print(
                    f"  - {key}: {value}"
                )

    def _run_step(
        self,
        step: PipelineStep,
    ) -> StepResult:
        """
        Execute one step with checkpoint handling.
        """
        pre_step_config_fingerprint = self._config_fingerprint(
            step
        )

        pre_step_input_fingerprint = self._input_fingerprint(
            step
        )

        if (
            self.context.resume
            and self.checkpoints.exists(step.step_id)
        ):
            validation = self.checkpoints.validate(
                step_id=step.step_id,
                step_version=step.version,
                config_fingerprint=pre_step_config_fingerprint,
                input_fingerprint=pre_step_input_fingerprint,
                require_output_artifacts=True,
            )

            if validation.valid:
                resumed_result = self._checkpoint_skip_result(
                    step,
                    validation.data,
                )

                self._validate_output_propagation(
                    resumed_result,
                    source="checkpoint resume",
                )

                self._propagate_outputs(
                    resumed_result,
                    source="checkpoint resume",
                )

                return resumed_result

            self._invalidate_checkpoint(
                step,
                validation.reasons,
            )

        step_result = step.run(
            self.context
        )

        if not isinstance(
            step_result,
            StepResult,
        ):
            raise PipelineRunnerError(
                f"Step '{step.step_id}' returned "
                f"{type(step_result).__name__} instead of StepResult."
            )

        if step_result.step_id != step.step_id:
            raise PipelineRunnerError(
                f"Step result identity mismatch: executable step "
                f"'{step.step_id}' returned result for "
                f"'{step_result.step_id}'."
            )

        if step_result.success:
            self._validate_output_propagation(
                step_result,
                source="step execution",
            )

            self._save_checkpoint(
                step,
                step_result,
                config_fingerprint=pre_step_config_fingerprint,
                input_fingerprint=pre_step_input_fingerprint,
            )

            self._propagate_outputs(
                step_result,
                source="step execution",
            )

        return step_result

    def run(self) -> PipelineResult:
        """
        Execute the complete workflow.
        """
        self.context.prepare_directories()

        self.result = PipelineResult(
            project_name=self.context.project_name
        )

        print("\nPlantOmicsGWAS Core Runner")
        print("=" * 50)
        print(
            f"Project: {self.context.project_name}"
        )
        print(
            f"Output : {self.context.output_dir}"
        )
        print(
            f"Steps  : {len(self.steps)}"
        )
        print(
            f"Resume : {self.context.resume}"
        )
        print(
            f"Stop on error: {self.stop_on_error}"
        )
        print("=" * 50)

        try:
            for index, step in enumerate(
                self.steps,
                start=1,
            ):
                print(
                    f"\n[{index}/{len(self.steps)}] "
                    f"{step.step_id} - {step.name}"
                )

                try:
                    step_result = self._run_step(
                        step
                    )
                except Exception as exc:
                    message = str(exc).strip()

                    if not message:
                        message = (
                            f"{exc.__class__.__name__} raised while "
                            f"running step '{step.step_id}'."
                        )

                    step_result = StepResult(
                        step_id=step.step_id
                    )

                    step_result.add_error(
                        message
                    )

                    step_result.finish(
                        success=False,
                        return_code=1,
                        message=message,
                    )

                self.result.add_step(
                    step_result
                )

                self._print_step_result(
                    step_result
                )

                if (
                    not step_result.success
                    and self.stop_on_error
                ):
                    print(
                        "\nPipeline stopped because a step failed."
                    )
                    break

        finally:
            self.result.finish()

        print("\nPipeline Summary")
        print("=" * 50)
        print(
            f"Success          : {self.result.success}"
        )
        print(
            f"Total steps      : {len(self.result.steps)}"
        )
        print(
            f"Successful steps : {self.result.successful_steps}"
        )
        print(
            f"Failed steps     : {self.result.failed_steps}"
        )
        print(
            f"Skipped steps    : {self.result.skipped_steps}"
        )
        print(
            f"Runtime seconds  : {self.result.runtime:.2f}"
        )
        print("=" * 50)

        return self.result


__all__ = [
    "PipelineRunnerError",
    "PipelineRunner",
]