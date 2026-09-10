"""
PlantOmicsGWAS Core Checkpoint Manager

Provides safe resume/checkpoint support for long-running workflows.

A checkpoint records the state required to decide whether a previously
completed step can be reused safely.

Checkpoints are not considered valid merely because a ``.done.json`` file
exists. Validation can also check:

- checkpoint schema version;
- step identity;
- successful completion status;
- step implementation version;
- configuration fingerprint;
- input fingerprint;
- existence of output artifacts that existed when the checkpoint was saved.

Example
-------
results/
  checkpoints/
    alignment.done.json
    variant_calling.done.json
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import re
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional


CHECKPOINT_SCHEMA_VERSION = 2


class CheckpointError(RuntimeError):
    """Raised when a checkpoint cannot be read, written, or validated."""


@dataclass
class CheckpointValidationResult:
    """
    Result returned by CheckpointManager.validate().

    Attributes
    ----------
    valid
        True only when the checkpoint is safe to reuse.

    reasons
        Human-readable reasons explaining why validation failed.

    data
        Loaded checkpoint payload, when available.
    """

    valid: bool
    reasons: List[str] = field(default_factory=list)
    data: Dict[str, Any] = field(default_factory=dict)


class CheckpointManager:
    """
    Manage per-step workflow checkpoints.

    Notes
    -----
    ``exists()`` answers only whether a checkpoint file exists.

    ``validate()`` must be used by workflow resume logic when deciding
    whether a completed step can actually be skipped.
    """

    def __init__(
        self,
        output_dir: str | Path,
        enabled: bool = True,
    ):
        self.output_dir = Path(output_dir).expanduser()
        self.enabled = self._parse_bool(
            enabled,
            "checkpoint enabled",
        )
        self.checkpoint_dir = self.output_dir / "checkpoints"

        if self.enabled:
            self.checkpoint_dir.mkdir(
                parents=True,
                exist_ok=True,
            )

    @staticmethod
    def _parse_bool(
        value: Any,
        label: str,
    ) -> bool:
        """
        Parse a strict boolean value.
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

        raise CheckpointError(
            f"Invalid {label} value: {value!r}. Expected a boolean."
        )

    # ------------------------------------------------------------------
    # Paths
    # ------------------------------------------------------------------

    @staticmethod
    def _safe_step_id(step_id: str) -> str:
        """
        Convert a workflow step ID into a safe checkpoint filename stem.
        """
        if not isinstance(step_id, str) or not step_id.strip():
            raise ValueError(
                "Checkpoint step_id must be a non-empty string."
            )

        safe = re.sub(
            r"[^A-Za-z0-9_.-]+",
            "_",
            step_id.strip(),
        ).strip("._")

        if not safe:
            raise ValueError(
                f"Checkpoint step_id '{step_id}' does not contain "
                "any usable filename characters."
            )

        return safe

    def checkpoint_path(
        self,
        step_id: str,
    ) -> Path:
        safe_step_id = self._safe_step_id(step_id)
        return self.checkpoint_dir / f"{safe_step_id}.done.json"

    # ------------------------------------------------------------------
    # JSON normalization / fingerprinting
    # ------------------------------------------------------------------

    @classmethod
    def _json_safe(
        cls,
        value: Any,
    ) -> Any:
        """
        Convert common Python values into deterministic JSON-safe values.
        """
        if value is None:
            return None

        if isinstance(value, bool):
            return value

        if isinstance(value, int):
            return value

        if isinstance(value, float):
            if not math.isfinite(value):
                return None

            return value

        if isinstance(value, str):
            return value

        if isinstance(value, Path):
            return str(value)

        if isinstance(value, Mapping):
            return {
                str(key): cls._json_safe(item)
                for key, item in value.items()
            }

        if isinstance(value, (list, tuple)):
            return [
                cls._json_safe(item)
                for item in value
            ]

        if isinstance(value, set):
            normalized = [
                cls._json_safe(item)
                for item in value
            ]

            return sorted(
                normalized,
                key=lambda item: json.dumps(
                    item,
                    sort_keys=True,
                    ensure_ascii=False,
                    default=str,
                ),
            )

        item_method = getattr(
            value,
            "item",
            None,
        )

        if callable(item_method):
            try:
                return cls._json_safe(
                    item_method()
                )
            except Exception:
                pass

        tolist_method = getattr(
            value,
            "tolist",
            None,
        )

        if callable(tolist_method):
            try:
                return cls._json_safe(
                    tolist_method()
                )
            except Exception:
                pass

        return str(value)

    @classmethod
    def fingerprint_data(
        cls,
        value: Any,
    ) -> str:
        """
        Return a deterministic SHA-256 fingerprint for JSON-like data.

        This helper does not inspect filesystem metadata. It is appropriate
        for static configuration fingerprints.
        """
        normalized = cls._json_safe(value)

        serialized = json.dumps(
            normalized,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        )

        return hashlib.sha256(
            serialized.encode("utf-8")
        ).hexdigest()

    @classmethod
    def _normalize_input_for_fingerprint(
        cls,
        value: Any,
    ) -> Any:
        """
        Normalize input values while incorporating metadata for paths that
        currently exist.

        Existing files include:
        - resolved path;
        - object type;
        - size;
        - modification time in nanoseconds.

        Existing directories include:
        - resolved path;
        - object type;
        - modification time in nanoseconds.
        """
        if isinstance(value, Path):
            return cls._path_fingerprint_record(
                value
            )

        if isinstance(value, str):
            candidate = Path(value).expanduser()

            try:
                if candidate.exists():
                    return cls._path_fingerprint_record(
                        candidate
                    )
            except (OSError, ValueError):
                pass

            return value

        if isinstance(value, Mapping):
            return {
                str(key): cls._normalize_input_for_fingerprint(item)
                for key, item in value.items()
            }

        if isinstance(value, (list, tuple)):
            return [
                cls._normalize_input_for_fingerprint(item)
                for item in value
            ]

        if isinstance(value, set):
            normalized = [
                cls._normalize_input_for_fingerprint(item)
                for item in value
            ]

            return sorted(
                normalized,
                key=lambda item: json.dumps(
                    cls._json_safe(item),
                    sort_keys=True,
                    ensure_ascii=False,
                    default=str,
                ),
            )

        return cls._json_safe(value)

    @classmethod
    def _path_fingerprint_record(
        cls,
        path: str | Path,
    ) -> Dict[str, Any]:
        """
        Build a lightweight filesystem fingerprint record for one path.
        """
        p = Path(path).expanduser()

        try:
            resolved = p.resolve(
                strict=False
            )
        except OSError:
            resolved = p.absolute()

        record: Dict[str, Any] = {
            "__path__": str(resolved),
        }

        try:
            stat = p.stat()
        except OSError:
            record["exists"] = False
            return record

        record["exists"] = True

        if p.is_file():
            record.update(
                {
                    "type": "file",
                    "size": int(stat.st_size),
                    "mtime_ns": int(stat.st_mtime_ns),
                }
            )

        elif p.is_dir():
            record.update(
                {
                    "type": "directory",
                    "mtime_ns": int(stat.st_mtime_ns),
                }
            )

        else:
            record.update(
                {
                    "type": "other",
                    "size": int(stat.st_size),
                    "mtime_ns": int(stat.st_mtime_ns),
                }
            )

        return record

    @classmethod
    def fingerprint_inputs(
        cls,
        inputs: Any,
    ) -> str:
        """
        Return a deterministic input fingerprint.

        Existing filesystem paths include lightweight stat metadata so
        changing, replacing, or deleting an input invalidates stale
        checkpoints.
        """
        normalized = cls._normalize_input_for_fingerprint(
            inputs
        )

        return cls.fingerprint_data(
            normalized
        )

    # ------------------------------------------------------------------
    # Output artifact tracking
    # ------------------------------------------------------------------

    @classmethod
    def _collect_existing_output_paths(
        cls,
        value: Any,
    ) -> List[str]:
        """
        Find filesystem paths represented by output values that exist at
        checkpoint-save time.

        Only existing paths are recorded. Ordinary textual values such as
        ``"Pass"`` or ``"SNP"`` are therefore not treated as artifacts.
        """
        discovered: List[str] = []

        def visit(item: Any) -> None:
            if isinstance(item, Path):
                cls._append_if_existing_path(
                    discovered,
                    item,
                )
                return

            if isinstance(item, str):
                cls._append_if_existing_path(
                    discovered,
                    item,
                )
                return

            if isinstance(item, Mapping):
                for child in item.values():
                    visit(child)

                return

            if isinstance(item, (list, tuple, set)):
                for child in item:
                    visit(child)

        visit(value)

        return sorted(
            set(discovered)
        )

    @staticmethod
    def _append_if_existing_path(
        target: List[str],
        value: str | Path,
    ) -> None:
        try:
            candidate = Path(
                value
            ).expanduser()
        except (TypeError, ValueError):
            return

        try:
            if not candidate.exists():
                return
        except OSError:
            return

        try:
            resolved = candidate.resolve(
                strict=False
            )
        except OSError:
            resolved = candidate.absolute()

        target.append(
            str(resolved)
        )

    # ------------------------------------------------------------------
    # Basic checkpoint operations
    # ------------------------------------------------------------------

    def exists(
        self,
        step_id: str,
    ) -> bool:
        """
        Return whether the checkpoint file exists.

        Existence alone does not mean the checkpoint is valid.
        """
        if not self.enabled:
            return False

        path = self.checkpoint_path(
            step_id
        )

        return path.is_file()

    def save(
        self,
        step_id: str,
        status: str = "success",
        message: str = "",
        outputs: Optional[Dict[str, Any]] = None,
        runtime: Optional[float] = None,
        step_version: Optional[str] = None,
        config_fingerprint: Optional[str] = None,
        input_fingerprint: Optional[str] = None,
        metadata: Optional[Dict[str, Any]] = None,
    ) -> str:
        """
        Save a checkpoint atomically.
        """
        if not self.enabled:
            return ""

        if not isinstance(step_id, str) or not step_id.strip():
            raise ValueError(
                "Checkpoint step_id must be a non-empty string."
            )

        normalized_status = str(
            status
        ).strip()

        if not normalized_status:
            raise ValueError(
                "Checkpoint status must be non-empty."
            )

        normalized_outputs: Dict[str, Any] = {}

        if outputs is not None:
            if not isinstance(outputs, Mapping):
                raise TypeError(
                    "Checkpoint outputs must be a mapping."
                )

            normalized_outputs = {
                str(key): self._json_safe(value)
                for key, value in outputs.items()
            }

        if runtime is not None:
            try:
                normalized_runtime = float(
                    runtime
                )
            except (TypeError, ValueError) as exc:
                raise ValueError(
                    f"Invalid checkpoint runtime: {runtime!r}."
                ) from exc

            if not math.isfinite(normalized_runtime):
                raise ValueError(
                    f"Invalid checkpoint runtime: {runtime!r}."
                )

            if normalized_runtime < 0:
                raise ValueError(
                    "Checkpoint runtime cannot be negative."
                )
        else:
            normalized_runtime = None

        output_artifacts = self._collect_existing_output_paths(
            normalized_outputs
        )

        payload: Dict[str, Any] = {
            "schema_version": CHECKPOINT_SCHEMA_VERSION,
            "step_id": step_id.strip(),
            "status": normalized_status,
            "message": str(message or ""),
            "outputs": normalized_outputs,
            "output_artifacts": output_artifacts,
            "runtime": normalized_runtime,
            "timestamp": time.time(),
            "step_version": (
                str(step_version)
                if step_version is not None
                else None
            ),
            "config_fingerprint": (
                str(config_fingerprint)
                if config_fingerprint is not None
                else None
            ),
            "input_fingerprint": (
                str(input_fingerprint)
                if input_fingerprint is not None
                else None
            ),
            "metadata": self._json_safe(
                metadata or {}
            ),
        }

        path = self.checkpoint_path(
            step_id
        )

        path.parent.mkdir(
            parents=True,
            exist_ok=True,
        )

        temp_path = path.with_name(
            f".{path.name}.{os.getpid()}.tmp"
        )

        try:
            serialized = json.dumps(
                payload,
                indent=2,
                ensure_ascii=False,
                allow_nan=False,
            )

            with temp_path.open(
                "w",
                encoding="utf-8",
            ) as handle:
                handle.write(
                    serialized
                )
                handle.flush()
                os.fsync(
                    handle.fileno()
                )

            os.replace(
                temp_path,
                path,
            )

        except Exception as exc:
            try:
                if temp_path.exists():
                    temp_path.unlink()
            except OSError:
                pass

            raise CheckpointError(
                f"Failed to save checkpoint for step "
                f"'{step_id}' at '{path}': {exc}"
            ) from exc

        return str(
            path
        )

    def load(
        self,
        step_id: str,
    ) -> Dict[str, Any]:
        """
        Load and minimally validate one checkpoint payload.
        """
        path = self.checkpoint_path(
            step_id
        )

        if not path.is_file():
            raise FileNotFoundError(
                f"Checkpoint not found: {path}"
            )

        try:
            raw = path.read_text(
                encoding="utf-8"
            )

            data = json.loads(
                raw
            )

        except json.JSONDecodeError as exc:
            raise CheckpointError(
                f"Checkpoint for step '{step_id}' contains invalid JSON: "
                f"{path}"
            ) from exc

        except OSError as exc:
            raise CheckpointError(
                f"Could not read checkpoint for step "
                f"'{step_id}': {path}"
            ) from exc

        if not isinstance(data, dict):
            raise CheckpointError(
                f"Checkpoint for step '{step_id}' must contain "
                f"a JSON object: {path}"
            )

        stored_step_id = data.get(
            "step_id"
        )

        if stored_step_id != step_id:
            raise CheckpointError(
                f"Checkpoint identity mismatch at '{path}': "
                f"requested step '{step_id}', but checkpoint stores "
                f"step_id='{stored_step_id}'."
            )

        return data

    def get_outputs(
        self,
        step_id: str,
    ) -> Dict[str, Any]:
        """
        Return checkpoint outputs.

        The caller should validate the checkpoint before using these outputs
        for workflow resume.
        """
        if not self.exists(
            step_id
        ):
            return {}

        data = self.load(
            step_id
        )

        outputs = data.get(
            "outputs",
            {},
        )

        if outputs is None:
            return {}

        if not isinstance(
            outputs,
            dict,
        ):
            raise CheckpointError(
                f"Checkpoint outputs for step '{step_id}' "
                "must be a mapping."
            )

        return dict(
            outputs
        )

    # ------------------------------------------------------------------
    # Validation
    # ------------------------------------------------------------------

    @staticmethod
    def _successful_status(
        status: Any,
    ) -> bool:
        if not isinstance(
            status,
            str,
        ):
            return False

        return status.strip().lower() in {
            "success",
            "successful",
            "completed",
        }

    def validate(
        self,
        step_id: str,
        *,
        step_version: Optional[str] = None,
        config_fingerprint: Optional[str] = None,
        input_fingerprint: Optional[str] = None,
        require_output_artifacts: bool = True,
    ) -> CheckpointValidationResult:
        """
        Validate whether a checkpoint is safe to reuse.
        """
        reasons: List[str] = []

        if not self.enabled:
            return CheckpointValidationResult(
                valid=False,
                reasons=[
                    "Checkpoint/resume support is disabled."
                ],
            )

        if not self.exists(
            step_id
        ):
            return CheckpointValidationResult(
                valid=False,
                reasons=[
                    f"No checkpoint exists for step '{step_id}'."
                ],
            )

        try:
            data = self.load(
                step_id
            )

        except (
            CheckpointError,
            FileNotFoundError,
            OSError,
            ValueError,
        ) as exc:
            return CheckpointValidationResult(
                valid=False,
                reasons=[
                    str(exc)
                ],
            )

        schema_version = data.get(
            "schema_version"
        )

        if schema_version != CHECKPOINT_SCHEMA_VERSION:
            reasons.append(
                f"Unsupported or legacy checkpoint schema for "
                f"step '{step_id}': stored={schema_version!r}, "
                f"expected={CHECKPOINT_SCHEMA_VERSION}."
            )

        stored_step_id = data.get(
            "step_id"
        )

        if stored_step_id != step_id:
            reasons.append(
                f"Checkpoint step identity mismatch: "
                f"stored='{stored_step_id}', expected='{step_id}'."
            )

        if not self._successful_status(
            data.get("status")
        ):
            reasons.append(
                f"Checkpoint does not represent a successful "
                f"completion. Stored status: "
                f"{data.get('status')!r}."
            )

        outputs = data.get(
            "outputs"
        )

        if not isinstance(
            outputs,
            dict,
        ):
            reasons.append(
                "Checkpoint outputs are missing or are not a mapping."
            )

        runtime = data.get(
            "runtime"
        )

        if runtime is not None:
            try:
                runtime_value = float(
                    runtime
                )

                if (
                    not math.isfinite(runtime_value)
                    or runtime_value < 0
                ):
                    raise ValueError

            except (TypeError, ValueError):
                reasons.append(
                    "Checkpoint runtime is invalid."
                )

        if step_version is not None:
            stored_version = data.get(
                "step_version"
            )

            if stored_version is None:
                reasons.append(
                    "Checkpoint does not contain a step version."
                )

            elif str(stored_version) != str(step_version):
                reasons.append(
                    f"Step version changed: "
                    f"checkpoint={stored_version!r}, "
                    f"current={step_version!r}."
                )

        if config_fingerprint is not None:
            stored_config_fingerprint = data.get(
                "config_fingerprint"
            )

            if stored_config_fingerprint is None:
                reasons.append(
                    "Checkpoint does not contain a configuration fingerprint."
                )

            elif (
                stored_config_fingerprint
                != config_fingerprint
            ):
                reasons.append(
                    "Configuration fingerprint changed."
                )

        if input_fingerprint is not None:
            stored_input_fingerprint = data.get(
                "input_fingerprint"
            )

            if stored_input_fingerprint is None:
                reasons.append(
                    "Checkpoint does not contain an input fingerprint."
                )

            elif (
                stored_input_fingerprint
                != input_fingerprint
            ):
                reasons.append(
                    "Input fingerprint changed."
                )

        try:
            validate_artifacts = self._parse_bool(
                require_output_artifacts,
                "require_output_artifacts",
            )
        except CheckpointError as exc:
            reasons.append(
                str(exc)
            )
            validate_artifacts = False

        if validate_artifacts:
            output_artifacts = data.get(
                "output_artifacts",
                [],
            )

            if not isinstance(
                output_artifacts,
                list,
            ):
                reasons.append(
                    "Checkpoint output_artifacts field is invalid."
                )

            else:
                for artifact in output_artifacts:
                    if not isinstance(
                        artifact,
                        str,
                    ):
                        reasons.append(
                            "Checkpoint contains a non-string "
                            "output artifact path."
                        )
                        continue

                    try:
                        exists = Path(
                            artifact
                        ).exists()

                    except OSError:
                        exists = False

                    if not exists:
                        reasons.append(
                            f"Checkpoint output artifact is missing: "
                            f"{artifact}"
                        )

        return CheckpointValidationResult(
            valid=not reasons,
            reasons=reasons,
            data=data,
        )

    # ------------------------------------------------------------------
    # Removal / inspection
    # ------------------------------------------------------------------

    def delete(
        self,
        step_id: str,
    ) -> bool:
        """
        Delete one checkpoint.
        """
        path = self.checkpoint_path(
            step_id
        )

        try:
            if path.is_file():
                path.unlink()
                return True

        except OSError as exc:
            raise CheckpointError(
                f"Failed to delete checkpoint "
                f"'{path}': {exc}"
            ) from exc

        return False

    def clear(
        self,
    ) -> int:
        """
        Delete all PlantOmicsGWAS step checkpoint files.
        """
        if not self.checkpoint_dir.exists():
            return 0

        count = 0

        for path in self.checkpoint_dir.glob(
            "*.done.json"
        ):
            try:
                if path.is_file():
                    path.unlink()
                    count += 1

            except OSError as exc:
                raise CheckpointError(
                    f"Failed to delete checkpoint "
                    f"'{path}': {exc}"
                ) from exc

        return count

    def list_checkpoints(
        self,
    ) -> List[Dict[str, Any]]:
        """
        Return metadata for all checkpoint files.

        Corrupt checkpoints are included with status ``unknown`` rather than
        being silently discarded.
        """
        if not self.checkpoint_dir.exists():
            return []

        checkpoints: List[Dict[str, Any]] = []

        for path in sorted(
            self.checkpoint_dir.glob(
                "*.done.json"
            )
        ):
            if not path.is_file():
                continue

            try:
                data = json.loads(
                    path.read_text(
                        encoding="utf-8"
                    )
                )

                if not isinstance(
                    data,
                    dict,
                ):
                    raise ValueError(
                        "checkpoint payload is not a JSON object"
                    )

                item = dict(
                    data
                )
                item["_path"] = str(
                    path
                )

                checkpoints.append(
                    item
                )

            except Exception as exc:
                checkpoints.append(
                    {
                        "step_id": path.name.removesuffix(
                            ".done.json"
                        ),
                        "status": "unknown",
                        "schema_version": None,
                        "_path": str(path),
                        "_error": str(exc),
                    }
                )

        return checkpoints


__all__ = [
    "CHECKPOINT_SCHEMA_VERSION",
    "CheckpointError",
    "CheckpointValidationResult",
    "CheckpointManager",
]