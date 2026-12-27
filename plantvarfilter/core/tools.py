"""
PlantOmicsGWAS External Tool Resolution

Centralized discovery, validation, and version reporting for external
command-line tools used by PlantOmicsGWAS.

Resolution precedence
---------------------
1. Explicit executable configured by the user.
2. Executables on the current system PATH, in PATH order.
3. Compatible executable bundled with PlantOmicsGWAS (none are shipped
   since release 1.3; tools come from conda, see environment.yml).
4. Clear ToolNotFoundError with installation instructions.

Every candidate is identified from its version output, not only started:
another program with the same name (for example PuTTY's ``plink`` SSH
client, or PLINK 2 installed as ``plink``) is skipped and the next
candidate on PATH is tried. An explicitly configured executable that is
not the expected tool is an error.

This module intentionally contains no scientific workflow logic. It provides
one consistent external-tool contract for all pipeline wrappers.
"""

from __future__ import annotations

import os
import platform
import re
import shutil
import stat
import subprocess
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence, Tuple


class ExternalToolError(RuntimeError):
    """Base exception for external-tool resolution and execution checks."""


class ToolNotFoundError(ExternalToolError):
    """Raised when a required external executable cannot be resolved."""


class ToolValidationError(ExternalToolError):
    """Raised when an executable is found but cannot be used safely."""


@dataclass(frozen=True)
class ToolSpec:
    """
    Static metadata describing an external command-line tool.
    """

    name: str
    executable_names: Tuple[str, ...]
    config_keys: Tuple[str, ...]
    version_args: Tuple[str, ...]
    bundled: bool = True
    # Regular expression that the version output must match (multiline,
    # case-sensitive). None accepts any executable that starts.
    identity: Optional[str] = None
    # Conda package that provides the tool (conda-forge / bioconda).
    conda_package: Optional[str] = None


@dataclass(frozen=True)
class ResolvedTool:
    """
    Information about one successfully resolved executable.
    """

    name: str
    path: str
    source: str
    version: Optional[str] = None

    def __str__(self) -> str:
        return self.path


PACKAGE_DIR = Path(__file__).resolve().parents[1]

TOOL_SPECS: Dict[str, ToolSpec] = {
    "bcftools": ToolSpec(
        name="bcftools",
        executable_names=("bcftools",),
        config_keys=("bcftools",),
        version_args=("--version",),
        identity=r"^bcftools \d",
        conda_package="bcftools",
    ),
    "samtools": ToolSpec(
        name="samtools",
        executable_names=("samtools",),
        config_keys=("samtools",),
        version_args=("--version",),
        identity=r"^samtools \d",
        conda_package="samtools",
    ),
    "bgzip": ToolSpec(
        name="bgzip",
        executable_names=("bgzip",),
        config_keys=("bgzip",),
        version_args=("--version",),
        identity=r"^bgzip \(htslib\)",
        conda_package="htslib",
    ),
    "tabix": ToolSpec(
        name="tabix",
        executable_names=("tabix",),
        config_keys=("tabix",),
        version_args=("--version",),
        identity=r"^tabix \(htslib\)",
        conda_package="htslib",
    ),
    "minimap2": ToolSpec(
        name="minimap2",
        executable_names=("minimap2",),
        config_keys=("minimap2",),
        version_args=("--version",),
        identity=r"^\d+\.\d+(?:-r\d+)?\s*$",
        conda_package="minimap2",
    ),
    "bowtie2": ToolSpec(
        name="bowtie2",
        executable_names=("bowtie2",),
        config_keys=("bowtie2",),
        version_args=("--version",),
        identity=r"bowtie2-align-[sl](?:-\S+)? version \d",
        conda_package="bowtie2",
    ),
    "bowtie2-build": ToolSpec(
        name="bowtie2-build",
        executable_names=("bowtie2-build",),
        config_keys=("bowtie2-build", "bowtie2_build"),
        version_args=("--version",),
        identity=r"bowtie2-build-[sl](?:-\S+)? version \d",
        conda_package="bowtie2",
    ),
    "plink": ToolSpec(
        name="plink",
        executable_names=("plink",),
        config_keys=("plink", "plink1"),
        version_args=("--version",),
        identity=r"^PLINK v1\.9",
        conda_package="plink",
    ),
    "plink2": ToolSpec(
        name="plink2",
        executable_names=("plink2",),
        config_keys=("plink2",),
        version_args=("--version",),
        identity=r"^PLINK v2\.",
        conda_package="plink2",
    ),
    "fastqc": ToolSpec(
        name="fastqc",
        executable_names=("fastqc",),
        config_keys=("fastqc",),
        version_args=("--version",),
        bundled=False,
        identity=r"^FastQC v\d",
        conda_package="fastqc",
    ),
    "minigraph": ToolSpec(
        name="minigraph",
        executable_names=("minigraph",),
        config_keys=("minigraph",),
        version_args=("--version",),
        bundled=False,
        identity=r"^\d+\.\d+(?:-r\d+)?\s*$",
        conda_package="minigraph",
    ),
    "vg": ToolSpec(
        name="vg",
        executable_names=("vg",),
        config_keys=("vg",),
        version_args=("version",),
        bundled=False,
        identity=r"^vg version v\d",
        conda_package="vg",
    ),
}


_TOOL_ALIASES = {
    "bowtie2_build": "bowtie2-build",
    "bowtie2-build": "bowtie2-build",
    "plink1": "plink",
}


def _normalize_tool_name(name: str) -> str:
    """
    Normalize a tool identifier to its canonical PlantOmicsGWAS name.
    """
    if not isinstance(name, str) or not name.strip():
        raise ToolValidationError(
            "Tool name must be a non-empty string."
        )

    normalized = name.strip().lower()

    return _TOOL_ALIASES.get(
        normalized,
        normalized,
    )


def _get_tool_spec(name: str) -> ToolSpec:
    """
    Return registered metadata for a tool.

    Unknown tools are still supported using generic defaults. This allows
    third-party or future command-line tools to use the same resolver without
    requiring an immediate change to TOOL_SPECS.
    """
    canonical_name = _normalize_tool_name(name)

    registered = TOOL_SPECS.get(
        canonical_name
    )

    if registered is not None:
        return registered

    return ToolSpec(
        name=canonical_name,
        executable_names=(canonical_name,),
        config_keys=(canonical_name,),
        version_args=("--version",),
        bundled=False,
    )


def _extract_tools_mapping(
    tools: Optional[Mapping[str, Any]],
) -> Mapping[str, Any]:
    """
    Normalize either a direct tools mapping or a full configuration mapping.

    Accepted forms
    --------------
    Direct tools mapping:
        {
            "bcftools": "/opt/bin/bcftools",
            "samtools": "/opt/bin/samtools",
        }

    Full configuration:
        {
            "tools": {
                "bcftools": "/opt/bin/bcftools"
            }
        }
    """
    if tools is None:
        return {}

    if not isinstance(tools, Mapping):
        raise ToolValidationError(
            "External-tool configuration must be a mapping."
        )

    nested_tools = tools.get("tools")

    if isinstance(nested_tools, Mapping):
        return nested_tools

    return tools


def _configured_tool_value(
    spec: ToolSpec,
    tools: Optional[Mapping[str, Any]],
) -> Optional[Any]:
    """
    Return the explicit configured value for a tool, if supplied.
    """
    tools_mapping = _extract_tools_mapping(
        tools
    )

    for key in spec.config_keys:
        if key not in tools_mapping:
            continue

        value = tools_mapping[key]

        if value is None:
            continue

        if isinstance(value, str) and not value.strip():
            continue

        return value

    return None


def _configured_path(
    spec: ToolSpec,
    tools: Optional[Mapping[str, Any]],
) -> Optional[str]:
    """
    Resolve an explicit executable path from configuration.

    A configured tool may be represented either as a string:

        tools:
          bcftools: /opt/bin/bcftools

    or as a mapping:

        tools:
          bcftools:
            path: /opt/bin/bcftools

    If the user explicitly configures an invalid path, the resolver fails
    instead of silently falling back to another executable.
    """
    value = _configured_tool_value(
        spec,
        tools,
    )

    if value is None:
        return None

    if isinstance(value, Mapping):
        value = value.get(
            "path",
            value.get(
                "executable"
            ),
        )

    if not isinstance(value, (str, os.PathLike)):
        raise ToolValidationError(
            f"Configured value for tool '{spec.name}' must be an "
            "executable path string or a mapping containing 'path' "
            "or 'executable'."
        )

    raw_value = str(value).strip()

    if not raw_value:
        raise ToolValidationError(
            f"Configured executable for tool '{spec.name}' is empty."
        )

    expanded = Path(
        os.path.expandvars(raw_value)
    ).expanduser()

    contains_path_separator = (
        os.sep in raw_value
        or (os.altsep is not None and os.altsep in raw_value)
        or expanded.is_absolute()
    )

    if contains_path_separator:
        if not expanded.exists():
            raise ToolNotFoundError(
                f"Configured executable for tool '{spec.name}' "
                f"does not exist: {expanded}"
            )

        if not expanded.is_file():
            raise ToolValidationError(
                f"Configured executable for tool '{spec.name}' "
                f"is not a file: {expanded}"
            )

        return str(
            expanded.resolve()
        )

    resolved_from_path = shutil.which(
        raw_value
    )

    if resolved_from_path:
        return str(
            Path(resolved_from_path).resolve()
        )

    raise ToolNotFoundError(
        f"Configured executable '{raw_value}' for tool "
        f"'{spec.name}' was not found on PATH."
    )


def _platform_bundle_directory() -> Optional[Path]:
    """
    Return the bundled executable directory for the current operating system.
    """
    system = platform.system().strip().lower()

    if system == "linux":
        return PACKAGE_DIR / "linux"

    if system == "windows":
        return PACKAGE_DIR / "windows"

    if system == "darwin":
        return PACKAGE_DIR / "mac"

    return None


def _candidate_executable_names(
    spec: ToolSpec,
) -> Tuple[str, ...]:
    """
    Return executable filename candidates appropriate for this platform.
    """
    names = list(
        spec.executable_names
    )

    if platform.system().lower() == "windows":
        expanded = []

        for name in names:
            expanded.append(
                name
            )

            if not name.lower().endswith(".exe"):
                expanded.append(
                    f"{name}.exe"
                )

        names = expanded

    result = []

    for name in names:
        if name not in result:
            result.append(
                name
            )

    return tuple(
        result
    )


def _path_candidates(
    spec: ToolSpec,
) -> Tuple[str, ...]:
    """
    All executables on PATH with one of the tool's names, in PATH order.

    Several programs can share a name, so later candidates are kept for
    when an earlier one is not the expected tool.
    """
    found = []
    seen = set()

    for directory in os.environ.get("PATH", "").split(os.pathsep):
        if not directory:
            continue

        for executable_name in _candidate_executable_names(spec):
            resolved = shutil.which(executable_name, path=directory)

            if not resolved:
                continue

            real = str(Path(resolved).resolve())

            if real not in seen:
                seen.add(real)
                found.append(real)

    return tuple(found)


def _resolve_from_path(
    spec: ToolSpec,
) -> Optional[str]:
    """
    Return the first executable on PATH with one of the tool's names.
    """
    candidates = _path_candidates(spec)
    return candidates[0] if candidates else None


def _identity_matches(
    spec: ToolSpec,
    process: subprocess.CompletedProcess,
) -> bool:
    """Whether the version output identifies the expected tool."""
    if not spec.identity:
        return True

    text = "\n".join(
        part for part in (process.stdout, process.stderr) if part
    )
    lines = "\n".join(line.strip() for line in text.splitlines())
    return re.search(spec.identity, lines, re.MULTILINE) is not None


def install_hint(name: str) -> str:
    """How to install a tool with conda, for error messages."""
    spec = _get_tool_spec(name)
    package = spec.conda_package or spec.name
    return (
        f"Install it with 'conda install -c conda-forge -c bioconda {package}', "
        "or create the PlantOmicsGWAS environment from environment.yml."
    )


def _ensure_bundled_executable_permission(
    path: Path,
) -> None:
    """
    Ensure a bundled executable has executable permission on POSIX systems.

    Permission modification is attempted only for package-bundled files and
    never for system executables or user-configured paths.
    """
    if os.name == "nt":
        return

    try:
        current_mode = path.stat().st_mode

        executable_mode = (
            current_mode
            | stat.S_IXUSR
            | stat.S_IXGRP
            | stat.S_IXOTH
        )

        if executable_mode != current_mode:
            path.chmod(
                executable_mode
            )

    except OSError as exc:
        raise ToolValidationError(
            f"Unable to set executable permission on bundled tool "
            f"'{path}': {exc}"
        ) from exc


def _resolve_bundled(
    spec: ToolSpec,
) -> Optional[str]:
    """
    Resolve a package-bundled executable for the current platform.
    """
    if not spec.bundled:
        return None

    bundle_dir = _platform_bundle_directory()

    if bundle_dir is None or not bundle_dir.is_dir():
        return None

    for executable_name in _candidate_executable_names(
        spec
    ):
        candidate = bundle_dir / executable_name

        if not candidate.is_file():
            continue

        _ensure_bundled_executable_permission(
            candidate
        )

        return str(
            candidate.resolve()
        )

    return None


def _build_execution_environment(
    executable_path: str,
) -> Dict[str, str]:
    """
    Build an execution environment for an external executable.

    For bundled Linux binaries, an optional adjacent ``linux/lib`` directory
    is prepended to LD_LIBRARY_PATH. System and explicitly configured tools
    otherwise inherit the current environment unchanged.
    """
    env = os.environ.copy()

    executable = Path(
        executable_path
    )

    linux_bundle_dir = PACKAGE_DIR / "linux"
    linux_lib_dir = linux_bundle_dir / "lib"

    try:
        is_linux_bundle = (
            platform.system().lower() == "linux"
            and executable.parent.resolve() == linux_bundle_dir.resolve()
        )
    except OSError:
        is_linux_bundle = False

    if is_linux_bundle and linux_lib_dir.is_dir():
        current_ld_path = env.get(
            "LD_LIBRARY_PATH",
            "",
        )

        if current_ld_path:
            env["LD_LIBRARY_PATH"] = (
                f"{linux_lib_dir}{os.pathsep}{current_ld_path}"
            )
        else:
            env["LD_LIBRARY_PATH"] = str(
                linux_lib_dir
            )

    return env


def _validate_executable_file(
    executable_path: str,
    tool_name: str,
) -> None:
    """
    Validate that a resolved executable path points to a usable file.
    """
    path = Path(
        executable_path
    )

    if not path.exists():
        raise ToolValidationError(
            f"Resolved executable for tool '{tool_name}' "
            f"does not exist: {path}"
        )

    if not path.is_file():
        raise ToolValidationError(
            f"Resolved executable for tool '{tool_name}' "
            f"is not a file: {path}"
        )

    if os.name != "nt" and not os.access(path, os.X_OK):
        raise ToolValidationError(
            f"Resolved executable for tool '{tool_name}' "
            f"is not executable: {path}"
        )


def _run_version_command(
    spec: ToolSpec,
    executable_path: str,
    timeout: float,
) -> subprocess.CompletedProcess[str]:
    """
    Execute the registered version command for an external tool.
    """
    if timeout <= 0:
        raise ToolValidationError(
            "External-tool validation timeout must be greater than zero."
        )

    command = [
        executable_path,
        *spec.version_args,
    ]

    try:
        return subprocess.run(
            command,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
            encoding="utf-8",
            errors="replace",
            env=_build_execution_environment(
                executable_path
            ),
            timeout=timeout,
            check=False,
            shell=False,
        )

    except subprocess.TimeoutExpired as exc:
        raise ToolValidationError(
            f"Tool '{spec.name}' did not respond to its version "
            f"check within {timeout:g} seconds: {executable_path}"
        ) from exc

    except OSError as exc:
        raise ToolValidationError(
            f"Tool '{spec.name}' could not be executed at "
            f"'{executable_path}': {exc}"
        ) from exc


def _extract_version_text(
    process: subprocess.CompletedProcess[str],
) -> Optional[str]:
    """
    Extract a concise version string from stdout/stderr.
    """
    combined = []

    if process.stdout:
        combined.extend(
            line.strip()
            for line in process.stdout.splitlines()
            if line.strip()
        )

    if process.stderr:
        combined.extend(
            line.strip()
            for line in process.stderr.splitlines()
            if line.strip()
        )

    if not combined:
        return None

    return combined[0]


def validate_tool(
    name: str,
    executable_path: str | Path,
    timeout: float = 10.0,
) -> ResolvedTool:
    """
    Validate that an external executable starts successfully.

    This function performs a lightweight version check and does not execute
    any scientific analysis.
    """
    spec = _get_tool_spec(
        name
    )

    executable = str(
        Path(executable_path).expanduser()
    )

    _validate_executable_file(
        executable,
        spec.name,
    )

    process = _run_version_command(
        spec=spec,
        executable_path=executable,
        timeout=timeout,
    )

    if process.returncode != 0:
        stdout = (
            process.stdout.strip()
            if process.stdout
            else ""
        )

        stderr = (
            process.stderr.strip()
            if process.stderr
            else ""
        )

        details = stderr or stdout or "no diagnostic output"

        raise ToolValidationError(
            f"Tool '{spec.name}' was found at '{executable}', but its "
            f"version check failed with exit code {process.returncode}: "
            f"{details}"
        )

    if not _identity_matches(spec, process):
        first = _extract_version_text(process) or "no version output"
        raise ToolValidationError(
            f"'{executable}' is not {spec.name}: its version output was '{first}'."
        )

    return ResolvedTool(
        name=spec.name,
        path=str(
            Path(executable).resolve()
        ),
        source="validated",
        version=_extract_version_text(
            process
        ),
    )


def resolve_tool_info(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
    verify: bool = True,
    timeout: float = 10.0,
) -> Optional[ResolvedTool]:
    """
    Resolve an external tool and return detailed resolution information.

    Resolution order
    ----------------
    1. Explicit configuration.
    2. System PATH.
    3. PlantOmicsGWAS bundled executable.

    Parameters
    ----------
    name
        Canonical or supported alias of the tool name.

    tools
        Either ``config["tools"]`` or a full configuration mapping.

    verify
        If True, run a lightweight version command before accepting the
        executable.

    timeout
        Maximum number of seconds allowed for version validation.

    Returns
    -------
    ResolvedTool or None
        None means the tool was not configured, present on PATH, or available
        as a supported bundled executable.

    Notes
    -----
    An explicitly configured but invalid executable raises an exception.
    PlantOmicsGWAS does not silently fall back from a broken explicit path,
    because doing so would violate reproducibility.
    """
    spec = _get_tool_spec(
        name
    )

    configured = _configured_path(
        spec,
        tools,
    )

    if configured is not None:
        return _finalize_resolved_tool(
            spec=spec,
            executable_path=configured,
            source="config",
            verify=verify,
            timeout=timeout,
        )

    rejected = []

    for system_path in _path_candidates(spec):
        if not verify:
            return _finalize_resolved_tool(
                spec=spec,
                executable_path=system_path,
                source="PATH",
                verify=False,
                timeout=timeout,
            )

        try:
            return _finalize_resolved_tool(
                spec=spec,
                executable_path=system_path,
                source="PATH",
                verify=True,
                timeout=timeout,
            )
        except ToolValidationError as exc:
            rejected.append(f"{system_path}: {exc}")

    _REJECTED[spec.name] = tuple(rejected)

    bundled_path = _resolve_bundled(
        spec
    )

    if bundled_path is not None:
        return _finalize_resolved_tool(
            spec=spec,
            executable_path=bundled_path,
            source="bundled",
            verify=verify,
            timeout=timeout,
        )

    if rejected and verify:
        raise ToolValidationError(
            f"No usable '{spec.name}' was found. Executables named "
            f"'{spec.name}' on PATH are not the expected tool or do not run:\n  "
            + "\n  ".join(rejected)
            + "\n" + install_hint(spec.name)
        )

    return None


# Last rejected PATH candidates per tool (diagnostics).
_REJECTED: Dict[str, Tuple[str, ...]] = {}


def _finalize_resolved_tool(
    spec: ToolSpec,
    executable_path: str,
    source: str,
    verify: bool,
    timeout: float,
) -> ResolvedTool:
    """
    Validate and construct a ResolvedTool instance.
    """
    _validate_executable_file(
        executable_path,
        spec.name,
    )

    version = None

    if verify:
        process = _run_version_command(
            spec=spec,
            executable_path=executable_path,
            timeout=timeout,
        )

        if process.returncode != 0:
            stdout = (
                process.stdout.strip()
                if process.stdout
                else ""
            )

            stderr = (
                process.stderr.strip()
                if process.stderr
                else ""
            )

            details = stderr or stdout or "no diagnostic output"

            raise ToolValidationError(
                f"Resolved tool '{spec.name}' from {source} at "
                f"'{executable_path}', but its version check failed "
                f"with exit code {process.returncode}: {details}"
            )

        if not _identity_matches(spec, process):
            first = _extract_version_text(process) or "no version output"
            raise ToolValidationError(
                f"'{executable_path}' (from {source}) is not {spec.name}: "
                f"its version output was '{first}'."
            )

        version = _extract_version_text(
            process
        )

    return ResolvedTool(
        name=spec.name,
        path=str(
            Path(executable_path).resolve()
        ),
        source=source,
        version=version,
    )


def resolve_tool(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
    verify: bool = True,
    timeout: float = 10.0,
) -> Optional[str]:
    """
    Resolve an external executable and return its absolute path.

    Returns None when the tool is unavailable. Use ``require_tool`` when the
    executable is mandatory for the requested pipeline step.
    """
    resolved = resolve_tool_info(
        name=name,
        tools=tools,
        verify=verify,
        timeout=timeout,
    )

    if resolved is None:
        return None

    return resolved.path


def require_tool(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
    verify: bool = True,
    timeout: float = 10.0,
) -> str:
    """
    Resolve a mandatory external executable.

    Raises ToolNotFoundError if no valid configured, PATH, or bundled
    executable can be found.
    """
    spec = _get_tool_spec(
        name
    )

    resolved = resolve_tool_info(
        name=spec.name,
        tools=tools,
        verify=verify,
        timeout=timeout,
    )

    if resolved is not None:
        return resolved.path

    searched_names = ", ".join(
        _candidate_executable_names(
            spec
        )
    )

    raise ToolNotFoundError(
        f"Required external tool '{spec.name}' could not be found. "
        f"Searched executable name(s): {searched_names}. "
        f"{install_hint(spec.name)} An explicit path can also be set "
        "under config['tools']."
    )


def is_tool_available(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
    verify: bool = True,
    timeout: float = 10.0,
) -> bool:
    """
    Return whether an external tool can be resolved and validated.

    Invalid explicit configuration still raises an exception instead of being
    silently treated as unavailable.
    """
    return (
        resolve_tool_info(
            name=name,
            tools=tools,
            verify=verify,
            timeout=timeout,
        )
        is not None
    )


def get_tool_version(
    name: str,
    tools: Optional[Mapping[str, Any]] = None,
    timeout: float = 10.0,
) -> Optional[str]:
    """
    Resolve a tool and return the first line of its version output.

    Returns None if the tool is not available.
    """
    resolved = resolve_tool_info(
        name=name,
        tools=tools,
        verify=True,
        timeout=timeout,
    )

    if resolved is None:
        return None

    return resolved.version


def get_tool_environment(
    executable_path: str | Path,
) -> Dict[str, str]:
    """
    Return the environment that should be used when executing a resolved tool.

    Wrappers executing bundled Linux binaries should use this environment so
    optional package-bundled shared libraries remain discoverable.
    """
    if not isinstance(executable_path, (str, os.PathLike)):
        raise ToolValidationError(
            "Executable path must be a string or path-like object."
        )

    return _build_execution_environment(
        str(
            Path(executable_path).expanduser()
        )
    )


def resolve_tools(
    names: Sequence[str],
    tools: Optional[Mapping[str, Any]] = None,
    required: bool = True,
    verify: bool = True,
    timeout: float = 10.0,
) -> Dict[str, Optional[str]]:
    """
    Resolve multiple tools using the same centralized policy.

    Parameters
    ----------
    names
        Tool names to resolve.

    tools
        Direct tools mapping or full project configuration.

    required
        If True, every requested tool is mandatory.

    verify
        Perform lightweight executable/version validation.

    timeout
        Per-tool validation timeout.
    """
    if isinstance(names, (str, bytes)) or not isinstance(names, Sequence):
        raise ToolValidationError(
            "'names' must be a sequence of tool names."
        )

    resolved: Dict[str, Optional[str]] = {}

    for name in names:
        canonical_name = _normalize_tool_name(
            name
        )

        if required:
            path = require_tool(
                name=canonical_name,
                tools=tools,
                verify=verify,
                timeout=timeout,
            )
        else:
            path = resolve_tool(
                name=canonical_name,
                tools=tools,
                verify=verify,
                timeout=timeout,
            )

        resolved[canonical_name] = path

    return resolved


def list_registered_tools() -> Tuple[str, ...]:
    """
    Return canonical names of tools with explicit PlantOmicsGWAS metadata.
    """
    return tuple(
        sorted(
            TOOL_SPECS.keys()
        )
    )


__all__ = [
    "install_hint",
    "ExternalToolError",
    "ToolNotFoundError",
    "ToolValidationError",
    "ToolSpec",
    "ResolvedTool",
    "TOOL_SPECS",
    "resolve_tool",
    "resolve_tool_info",
    "require_tool",
    "validate_tool",
    "is_tool_available",
    "get_tool_version",
    "get_tool_environment",
    "resolve_tools",
    "list_registered_tools",
]