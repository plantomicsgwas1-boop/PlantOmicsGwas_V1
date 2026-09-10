"""
PlantOmicsGWAS Core

Base Pipeline Step

Defines the common execution contract used by every executable workflow
step in PlantOmicsGWAS.
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from typing import Any

from .context import PipelineContext
from .results import StepResult


class PipelineStep(ABC):
    """
    Base class for every executable analysis step.

    Every concrete pipeline step must define a stable ``step_id`` and
    implement ``execute()``.

    A new StepResult object is created for every call to ``run()`` so the
    same PipelineStep instance cannot accidentally reuse outputs, warnings,
    errors, timing information, or status from an earlier execution.
    """

    step_id: str = "unknown"
    name: str = "Unknown Step"
    description: str = ""
    version: str = "1.0"

    def __init__(self) -> None:
        self._validate_identity()
        self.result = StepResult(step_id=self.step_id)

    def _validate_identity(self) -> None:
        """
        Validate the basic identity contract of the concrete step.
        """
        if not isinstance(self.step_id, str) or not self.step_id.strip():
            raise ValueError(
                "PipelineStep.step_id must be a non-empty string."
            )

        if self.step_id == "unknown":
            raise ValueError(
                f"{self.__class__.__name__} must define a concrete step_id."
            )

        if not isinstance(self.name, str) or not self.name.strip():
            raise ValueError(
                f"Pipeline step '{self.step_id}' must define a non-empty name."
            )

        if not isinstance(self.version, str) or not self.version.strip():
            raise ValueError(
                f"Pipeline step '{self.step_id}' must define a non-empty version."
            )

    def _new_result(self) -> StepResult:
        """
        Create a fresh result object for one execution attempt.
        """
        return StepResult(step_id=self.step_id)

    def before_run(self, context: PipelineContext) -> None:
        """
        Optional hook executed immediately before ``execute()``.
        """
        pass

    @abstractmethod
    def execute(self, context: PipelineContext) -> None:
        """
        Execute the concrete analysis step.

        Implementations should raise an exception when execution cannot
        complete successfully. Outputs, warnings, and descriptive messages
        may be added through the helper methods on this base class.
        """
        raise NotImplementedError

    def after_run(self, context: PipelineContext) -> None:
        """
        Optional hook executed after ``execute()`` completes successfully.
        """
        pass

    def run(self, context: PipelineContext) -> StepResult:
        """
        Execute the complete lifecycle of one pipeline step.

        Lifecycle:
            before_run()
            execute()
            after_run()

        Exceptions raised by any lifecycle hook are converted into a failed
        StepResult so the workflow runner can apply its failure policy.

        Messages explicitly set by concrete steps are preserved. A generic
        success message is used only when the step did not provide one.
        """
        if not isinstance(context, PipelineContext):
            raise TypeError(
                "PipelineStep.run() expects a PipelineContext instance."
            )

        self.result = self._new_result()

        try:
            self.before_run(context)
            self.execute(context)
            self.after_run(context)

            if self.result.errors:
                error_message = "; ".join(
                    str(error)
                    for error in self.result.errors
                )

                self.result.finish(
                    success=False,
                    return_code=1,
                    message=self.result.message or error_message,
                )

                return self.result

            self.result.finish(
                success=True,
                return_code=0,
                message=self.result.message or "Completed successfully.",
            )

        except Exception as exc:
            message = str(exc).strip()

            if not message:
                message = (
                    f"{exc.__class__.__name__} raised while executing "
                    f"step '{self.step_id}'."
                )

            if message not in self.result.errors:
                self.result.add_error(message)

            self.result.finish(
                success=False,
                return_code=1,
                message=message,
            )

        return self.result

    def skip(self, reason: str) -> StepResult:
        """
        Mark this step as skipped without executing it.

        Direct step-level callers may use this method. Workflow checkpoint
        resume is handled separately by PipelineRunner so checkpoint skips
        do not mutate an executable PipelineStep instance.
        """
        self.result = self._new_result()

        self.result.skip(
            message=str(reason),
        )

        return self.result

    def add_output(
        self,
        name: str,
        value: Any,
    ) -> None:
        """
        Add one output while preserving its native Python type.
        """
        self.result.add_output(
            name,
            value,
        )

    def set_message(
        self,
        message: str,
    ) -> None:
        """
        Set the descriptive result message for this step.

        The message is preserved when ``run()`` marks the step successful.
        """
        self.result.message = str(message)

    def warning(
        self,
        message: str,
    ) -> None:
        """
        Add a non-fatal warning to the current result.
        """
        self.result.add_warning(
            str(message)
        )

    def error(
        self,
        message: str,
    ) -> None:
        """
        Record an error in the current result.

        Recorded errors cause ``run()`` to return a failed StepResult even
        when ``execute()`` itself does not raise an exception.
        """
        self.result.add_error(
            str(message)
        )

    def __repr__(self) -> str:
        return (
            f"<{self.__class__.__name__} "
            f"step_id={self.step_id!r} "
            f"version={self.version!r}>"
        )


__all__ = [
    "PipelineStep",
]