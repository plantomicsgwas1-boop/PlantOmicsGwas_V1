"""
PlantOmicsGWAS Linux compatibility helpers.

External-tool resolution is implemented centrally in
``plantvarfilter.core.tools``. Since release 1.3 no executables are bundled
here; tools come from conda (environment.yml) or the system PATH.

This module remains only as a backward-compatible import layer for older
code that imports ``plantvarfilter.linux.resolve_tool``.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Optional

from plantvarfilter.core.tools import (
    ExternalToolError,
    ToolNotFoundError,
    ToolValidationError,
    get_tool_environment,
    get_tool_version,
    require_tool as _require_tool,
    resolve_tool as _resolve_tool,
    resolve_tool_info,
)


BIN_DIR = Path(__file__).resolve().parent
LIB_DIR = BIN_DIR / "lib"


def resolve_tool(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
) -> Optional[str]:
    """
    Resolve an external executable using the central PlantOmicsGWAS
    tool-resolution system.

    This function preserves the historical Linux-module behavior:
    a tool that simply cannot be found returns ``None``.

    Invalid explicit configuration or a discovered-but-invalid executable
    is not silently ignored and is allowed to raise its central resolver
    error.

    New code should import ``resolve_tool`` directly from
    ``plantvarfilter.core.tools``.
    """
    try:
        return _resolve_tool(name, tools=tools)
    except ToolNotFoundError:
        return None


def require_tool(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
) -> str:
    """
    Resolve an external executable or raise a clear error.

    New code should import ``require_tool`` directly from
    ``plantvarfilter.core.tools``.
    """
    return _require_tool(name, tools=tools)


__all__ = [
    "BIN_DIR",
    "LIB_DIR",
    "ExternalToolError",
    "ToolNotFoundError",
    "ToolValidationError",
    "resolve_tool",
    "require_tool",
    "resolve_tool_info",
    "get_tool_environment",
    "get_tool_version",
]