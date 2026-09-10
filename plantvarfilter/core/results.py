"""
PlantOmicsGWAS Core

Pipeline Result Objects

Result objects preserve native Python output types so downstream workflow
steps, checkpoint serialization, reporting, and validation do not lose
semantic information by coercing every value to a string.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Optional


@dataclass
class StepResult:
    """
    Represents the result of one workflow step.

    Notes
    -----
    ``outputs`` intentionally stores ``Any`` rather than ``str``. Workflow
    outputs may legitimately be paths, numbers, booleans, lists, mappings,
    or other JSON-compatible values.

    Conversion to a display string belongs in presentation code, while
    conversion to JSON-safe values belongs in checkpoint/reporting code.
    """

    step_id: str
    success: bool = False
    skipped: bool = False
    return_code: int = 0
    start_time: float = field(default_factory=time.time)
    end_time: float = 0.0
    runtime: float = 0.0
    command: Optional[List[str]] = None
    outputs: Dict[str, Any] = field(default_factory=dict)
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    log_file: Optional[Path] = None
    message: str = ""

    def __post_init__(self) -> None:
        """
        Validate basic result identity.
        """
        if not isinstance(self.step_id, str) or not self.step_id.strip():
            raise ValueError(
                "StepResult.step_id must be a non-empty string."
            )

        self.step_id = self.step_id.strip()

    def finish(
        self,
        success: bool,
        return_code: int = 0,
        message: Optional[str] = None,
    ) -> None:
        """
        Mark the step as finished.

        Parameters
        ----------
        success
            Final success state.

        return_code
            Process-style return code associated with the step.

        message
            Optional final message. If ``None``, an existing message already
            set by the step implementation is preserved.
        """
        self.success = bool(success)
        self.skipped = False

        try:
            self.return_code = int(return_code)
        except (TypeError, ValueError) as exc:
            raise ValueError(
                f"Invalid step return code: {return_code!r}."
            ) from exc

        if message is not None:
            self.message = str(message)

        self.end_time = time.time()
        self.runtime = max(
            0.0,
            self.end_time - self.start_time,
        )

    def skip(
        self,
        message: str = "Skipped.",
    ) -> None:
        """
        Mark the step as successfully skipped.
        """
        self.success = True
        self.skipped = True
        self.return_code = 0
        self.message = str(message)

        self.end_time = time.time()
        self.runtime = max(
            0.0,
            self.end_time - self.start_time,
        )

    def add_output(
        self,
        key: str,
        value: Any,
    ) -> None:
        """
        Store one workflow output without coercing its type.
        """
        if not isinstance(key, str) or not key.strip():
            raise ValueError(
                "Step output key must be a non-empty string."
            )

        self.outputs[key.strip()] = value

    def add_warning(
        self,
        message: str,
    ) -> None:
        """
        Add a non-fatal warning to the step result.
        """
        text = str(message).strip()

        if text:
            self.warnings.append(text)

    def add_error(
        self,
        message: str,
    ) -> None:
        """
        Add an error message to the step result.
        """
        text = str(message).strip()

        if text:
            self.errors.append(text)

    @property
    def status(self) -> str:
        """
        Return a stable human-readable status label.
        """
        if self.skipped:
            return "SKIPPED"

        if self.success:
            return "SUCCESS"

        return "FAILED"


@dataclass
class PipelineResult:
    """
    Represents the result of the complete pipeline.
    """

    project_name: str
    start_time: float = field(default_factory=time.time)
    end_time: float = 0.0
    runtime: float = 0.0
    steps: List[StepResult] = field(default_factory=list)
    success: bool = True

    def __post_init__(self) -> None:
        """
        Validate pipeline result identity.
        """
        if not isinstance(self.project_name, str):
            raise TypeError(
                "PipelineResult.project_name must be a string."
            )

        project_name = self.project_name.strip()

        if not project_name:
            raise ValueError(
                "PipelineResult.project_name must be non-empty."
            )

        self.project_name = project_name

    def add_step(
        self,
        result: StepResult,
    ) -> None:
        """
        Add one step result and update pipeline success state.
        """
        if not isinstance(result, StepResult):
            raise TypeError(
                "PipelineResult.add_step() expects a StepResult instance."
            )

        self.steps.append(result)

        if not result.success and not result.skipped:
            self.success = False

    def finish(self) -> None:
        """
        Mark the complete pipeline as finished.
        """
        self.end_time = time.time()
        self.runtime = max(
            0.0,
            self.end_time - self.start_time,
        )

    @property
    def successful_steps(self) -> int:
        """
        Return the number of successfully executed, non-skipped steps.
        """
        return sum(
            1
            for step in self.steps
            if step.success and not step.skipped
        )

    @property
    def failed_steps(self) -> int:
        """
        Return the number of failed steps.
        """
        return sum(
            1
            for step in self.steps
            if not step.success and not step.skipped
        )

    @property
    def skipped_steps(self) -> int:
        """
        Return the number of successfully skipped steps.
        """
        return sum(
            1
            for step in self.steps
            if step.skipped
        )

    def summary(self) -> Dict[str, Any]:
        """
        Return a compact JSON-friendly pipeline summary.
        """
        return {
            "project": self.project_name,
            "success": self.success,
            "runtime_seconds": round(
                self.runtime,
                2,
            ),
            "total_steps": len(self.steps),
            "successful_steps": self.successful_steps,
            "failed_steps": self.failed_steps,
            "skipped_steps": self.skipped_steps,
        }


__all__ = [
    "StepResult",
    "PipelineResult",
]