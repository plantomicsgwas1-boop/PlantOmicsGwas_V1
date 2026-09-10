"""
PlantOmicsGWAS Compute Engine - Step Executor

Runs workflow commands and stores a dedicated log for each step.
External executables are resolved through the central tool resolver.
"""

from __future__ import annotations

import os
import re
import subprocess
from pathlib import Path
from typing import Any, Mapping, Optional, Sequence

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


class StepExecutionError(RuntimeError):
    """Raised when a workflow step cannot be executed successfully."""


class StepExecutor:
    def __init__(
        self,
        logs_dir: str | Path,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.logs_dir = Path(logs_dir).expanduser().resolve()
        self.logs_dir.mkdir(parents=True, exist_ok=True)
        self._tools = tools

    @staticmethod
    def _safe_step_id(step_id: str) -> str:
        value = str(step_id).strip()

        if not value:
            raise StepExecutionError("step_id cannot be empty.")

        safe = re.sub(r"[^A-Za-z0-9._-]+", "_", value)
        safe = safe.strip("._")

        if not safe:
            raise StepExecutionError(
                f"Invalid step_id: {step_id!r}"
            )

        return safe

    def _resolve_command(self, command: Sequence[str]) -> list[str]:
        if isinstance(command, (str, bytes)):
            raise StepExecutionError(
                "command must be an argv sequence, not a shell command string."
            )

        resolved = [str(item) for item in command]

        if not resolved:
            raise StepExecutionError("command cannot be empty.")

        executable = resolved[0]

        if not executable.strip():
            raise StepExecutionError(
                "Command executable cannot be empty."
            )

        if not os.path.isabs(executable) and os.sep not in executable:
            try:
                executable = require_tool(
                    executable,
                    tools=self._tools,
                )
            except ExternalToolError as exc:
                raise StepExecutionError(
                    f"Could not resolve executable '{resolved[0]}': {exc}"
                ) from exc

            resolved[0] = executable

        return resolved

    def run(
        self,
        step_id: str,
        command: Optional[Sequence[str]],
        dry_run: bool = False,
    ) -> bool:
        safe_step_id = self._safe_step_id(step_id)

        if command is None:
            print(f"[SKIP] {step_id}: no command implemented yet.")
            return True

        resolved_command = self._resolve_command(command)

        print(f"\n[RUN] {step_id}")
        print(" ".join(resolved_command))

        if dry_run:
            return True

        log_file = self.logs_dir / f"{safe_step_id}.log"

        try:
            with log_file.open(
                "w",
                encoding="utf-8",
            ) as log:
                log.write(f"Step: {step_id}\n")
                log.write(
                    f"Command: {' '.join(resolved_command)}\n"
                )
                log.write("=" * 80 + "\n\n")
                log.flush()

                process = subprocess.run(
                    resolved_command,
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                    env=get_tool_environment(
                        resolved_command[0]
                    ),
                    check=False,
                    shell=False,
                )

                log.write(
                    "\n"
                    + "=" * 80
                    + "\n"
                    + f"Exit code: {process.returncode}\n"
                )

        except OSError as exc:
            raise StepExecutionError(
                f"Could not execute step '{step_id}': {exc}"
            ) from exc

        except Exception as exc:
            if isinstance(exc, StepExecutionError):
                raise

            raise StepExecutionError(
                f"Failed while executing step '{step_id}': {exc}"
            ) from exc

        if process.returncode != 0:
            raise StepExecutionError(
                f"Step '{step_id}' failed with exit code "
                f"{process.returncode}. Check log file: {log_file}"
            )

        print(
            f"[DONE] {step_id} | log: {log_file}"
        )

        return True


__all__ = [
    "StepExecutionError",
    "StepExecutor",
]