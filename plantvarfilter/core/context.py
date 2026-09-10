"""
PlantOmicsGWAS Core

Pipeline Execution Context

Provides a single runtime context shared by all pipeline steps.

The context owns the project configuration, runtime input namespace,
output directories, compute settings, and external tool configuration.

Runtime outputs produced by completed workflow steps can be propagated
into the input namespace through explicit helper methods rather than by
modifying config["input"] directly throughout the execution engine.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Mapping, Optional


class PipelineContextError(RuntimeError):
    """Raised when the pipeline context contains invalid runtime state."""


@dataclass
class PipelineContext:
    """
    Shared execution context for PlantOmicsGWAS pipeline steps.

    Parameters
    ----------
    config
        Complete project configuration.

    config_path
        Optional path to the configuration file used to create the context.
    """

    config: Dict[str, Any]
    config_path: Optional[str] = None

    def __post_init__(self) -> None:
        if not isinstance(self.config, dict):
            raise TypeError(
                "PipelineContext config must be a dictionary."
            )

        self._validate_section("project")
        self._validate_section("input")
        self._validate_section("output")
        self._validate_section("compute")
        self._validate_section("tools")

    def _validate_section(self, name: str) -> None:
        """
        Validate that a configuration section is mapping-like when present.
        """
        value = self.config.get(name)

        if value is None:
            return

        if not isinstance(value, Mapping):
            raise PipelineContextError(
                f"Configuration section '{name}' must be a mapping."
            )

    def _section(self, name: str) -> Dict[str, Any]:
        """
        Return a mutable configuration section.

        Missing or None sections are initialized as empty dictionaries.
        """
        value = self.config.get(name)

        if value is None:
            section: Dict[str, Any] = {}
            self.config[name] = section
            return section

        if not isinstance(value, dict):
            if isinstance(value, Mapping):
                section = dict(value)
                self.config[name] = section
                return section

            raise PipelineContextError(
                f"Configuration section '{name}' must be a mapping."
            )

        return value

    @staticmethod
    def _parse_bool(value: Any, label: str) -> bool:
        """
        Parse a strict boolean configuration value.

        Accepts:
            True / False
            1 / 0
            common textual boolean forms

        Raises PipelineContextError for ambiguous values rather than relying
        on Python truthiness, where strings such as "false" evaluate to True.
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

        raise PipelineContextError(
            f"Invalid {label} value: {value!r}. Expected a boolean."
        )

    @property
    def project(self) -> Dict[str, Any]:
        return self._section("project")

    @property
    def input(self) -> Dict[str, Any]:
        """
        Return the mutable runtime input namespace.

        The namespace initially contains user-configured inputs and may later
        receive outputs from completed upstream workflow steps.
        """
        return self._section("input")

    @property
    def output(self) -> Dict[str, Any]:
        return self._section("output")

    @property
    def compute(self) -> Dict[str, Any]:
        return self._section("compute")

    @property
    def tools(self) -> Dict[str, Any]:
        return self._section("tools")

    @property
    def project_name(self) -> str:
        value = self.project.get(
            "name",
            "plantomicsgwas_project",
        )

        if value is None:
            return "plantomicsgwas_project"

        name = str(value).strip()

        if not name:
            return "plantomicsgwas_project"

        return name

    @property
    def output_dir(self) -> Path:
        value = self.output.get(
            "dir",
            "results",
        )

        if value is None or str(value).strip() == "":
            value = "results"

        return Path(value).expanduser()

    @property
    def logs_dir(self) -> Path:
        value = self.output.get("logs_dir")

        if value is None or str(value).strip() == "":
            return self.output_dir / "logs"

        return Path(value).expanduser()

    @property
    def reports_dir(self) -> Path:
        value = self.output.get("reports_dir")

        if value is None or str(value).strip() == "":
            return self.output_dir / "reports"

        return Path(value).expanduser()

    @property
    def plots_dir(self) -> Path:
        value = self.output.get("plots_dir")

        if value is None or str(value).strip() == "":
            return self.output_dir / "plots"

        return Path(value).expanduser()

    @property
    def threads(self) -> int:
        value = self.compute.get(
            "threads",
            1,
        )

        try:
            threads = int(value)
        except (TypeError, ValueError) as exc:
            raise PipelineContextError(
                f"Invalid compute.threads value: {value!r}. "
                "Expected a positive integer."
            ) from exc

        if threads < 1:
            raise PipelineContextError(
                f"Invalid compute.threads value: {threads}. "
                "Expected a positive integer."
            )

        return threads

    @property
    def resume(self) -> bool:
        """
        Return whether checkpoint-based resume is enabled.

        The default is False and is shared by PipelineRunner so the context
        and runner cannot disagree about implicit resume behavior.
        """
        return self._parse_bool(
            self.compute.get(
                "resume",
                False,
            ),
            "compute.resume",
        )

    @property
    def overwrite(self) -> bool:
        return self._parse_bool(
            self.compute.get(
                "overwrite",
                False,
            ),
            "compute.overwrite",
        )

    def prepare_directories(self) -> None:
        """
        Create standard runtime directories.
        """
        directories = {
            self.output_dir,
            self.logs_dir,
            self.reports_dir,
            self.plots_dir,
        }

        for directory in directories:
            directory.mkdir(
                parents=True,
                exist_ok=True,
            )

    def get_input(
        self,
        key: str,
        default: Any = None,
    ) -> Any:
        """
        Return one value from the runtime input namespace.
        """
        return self.input.get(
            key,
            default,
        )

    def has_input(
        self,
        key: str,
    ) -> bool:
        """
        Return True when a non-empty runtime input exists for ``key``.
        """
        if key not in self.input:
            return False

        value = self.input[key]

        return value is not None and value != ""

    def set_input(
        self,
        key: str,
        value: Any,
        *,
        overwrite: bool = False,
    ) -> None:
        """
        Add one value to the runtime input namespace.

        Existing non-identical values are protected by default. This prevents
        an upstream step output from silently replacing a user-supplied input
        or another step's output.

        Parameters
        ----------
        key
            Runtime input name.

        value
            Value to store.

        overwrite
            If True, explicitly allow replacement of an existing value.
        """
        if not isinstance(key, str) or not key.strip():
            raise ValueError(
                "Runtime input key must be a non-empty string."
            )

        if key in self.input and not overwrite:
            existing = self.input[key]

            if not self._values_equal(
                existing,
                value,
            ):
                raise PipelineContextError(
                    f"Runtime input collision for '{key}'. "
                    f"Existing value {existing!r} would be replaced "
                    f"by {value!r}."
                )

            return

        self.input[key] = value

    def update_inputs(
        self,
        values: Mapping[str, Any],
        *,
        overwrite: bool = False,
    ) -> None:
        """
        Add multiple values to the runtime input namespace.

        Validation is performed for the complete update before any value is
        written, preventing partially applied updates when a collision is
        detected.
        """
        if not isinstance(values, Mapping):
            raise TypeError(
                "Runtime input update must be a mapping."
            )

        normalized: Dict[str, Any] = {}

        for key, value in values.items():
            if not isinstance(key, str) or not key.strip():
                raise ValueError(
                    "Runtime input keys must be non-empty strings."
                )

            normalized[key] = value

        if not overwrite:
            collisions = []

            for key, value in normalized.items():
                if key not in self.input:
                    continue

                existing = self.input[key]

                if not self._values_equal(
                    existing,
                    value,
                ):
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

                raise PipelineContextError(
                    f"Runtime input collision detected: {details}"
                )

        self.input.update(normalized)

    def get_output(
        self,
        key: str,
        default: Any = None,
    ) -> Any:
        """
        Return one value from the static output configuration.
        """
        return self.output.get(
            key,
            default,
        )

    def get_tool(
        self,
        key: str,
        default: Any = None,
    ) -> Any:
        """
        Return one configured external tool value.
        """
        return self.tools.get(
            key,
            default,
        )

    def runtime_inputs_snapshot(self) -> Dict[str, Any]:
        """
        Return a shallow snapshot of the current runtime input namespace.

        The checkpoint layer can fingerprint this snapshot without receiving
        a mutable reference to the context dictionary.
        """
        return dict(self.input)

    @staticmethod
    def _values_equal(
        left: Any,
        right: Any,
    ) -> bool:
        """
        Compare runtime values safely.

        Equality operations from third-party array-like objects may return
        non-boolean objects or raise exceptions. In those cases the values
        are conservatively treated as different unless they are the same
        object.
        """
        if left is right:
            return True

        try:
            result = left == right
        except Exception:
            return False

        if isinstance(
            result,
            bool,
        ):
            return result

        try:
            return bool(result)
        except Exception:
            return False


__all__ = [
    "PipelineContextError",
    "PipelineContext",
]