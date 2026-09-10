# bigfile_handler.py

from __future__ import annotations

import gzip
import hashlib
import io
import json
import os
import shutil
import subprocess
import tempfile
from concurrent.futures import Future, ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from threading import Lock
from typing import Any, Callable, Dict, Iterator, List, Mapping, Optional, Sequence, Tuple

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


LogFn = Callable[[str], None]


@dataclass
class LargeFileSettings:
    enabled: bool = True
    chunk_lines: int = 500_000
    max_workers: int = 2
    temp_dir: Optional[str] = None
    resume: bool = True
    merge_strategy: str = "bcftools"
    compress_level: int = 5
    io_buffer_bytes: int = 2 * 1024 * 1024

    def __post_init__(self) -> None:
        self.chunk_lines = int(self.chunk_lines)
        self.max_workers = int(self.max_workers)
        self.compress_level = int(self.compress_level)
        self.io_buffer_bytes = int(self.io_buffer_bytes)

        if self.chunk_lines < 1:
            raise ValueError("chunk_lines must be >= 1.")
        if self.max_workers < 1:
            raise ValueError("max_workers must be >= 1.")
        if not 0 <= self.compress_level <= 9:
            raise ValueError("compress_level must be between 0 and 9.")
        if self.io_buffer_bytes < 1:
            raise ValueError("io_buffer_bytes must be >= 1.")

        strategy = str(self.merge_strategy).strip().lower()
        if strategy not in {"bcftools", "cat"}:
            raise ValueError("merge_strategy must be either 'bcftools' or 'cat'.")
        self.merge_strategy = strategy

        if self.temp_dir:
            self.temp_dir = str(Path(self.temp_dir).expanduser().resolve())


class BigFileError(RuntimeError):
    """Raised when large-file processing fails."""


class TempManager:
    def __init__(self, base: Optional[str] = None, prefix: str = "pvf_"):
        root = Path(base).expanduser() if base else Path(tempfile.gettempdir())
        root.mkdir(parents=True, exist_ok=True)
        self._root = str(root.resolve())
        self._dir = tempfile.mkdtemp(prefix=prefix, dir=self._root)
        self._alive = True

    @property
    def path(self) -> str:
        return self._dir

    def cleanup(self) -> None:
        if self._alive:
            try:
                shutil.rmtree(self._dir, ignore_errors=True)
            finally:
                self._alive = False

    def __enter__(self) -> "TempManager":
        return self

    def __exit__(self, exc_type, exc, tb) -> None:
        self.cleanup()

    def __del__(self):
        try:
            self.cleanup()
        except Exception:
            pass


class Checkpoint:
    """Small atomic checkpoint used only by the large-file chunk processor."""

    def __init__(self, path: str):
        self.path = str(Path(path).expanduser().resolve())
        self.state: Dict[str, Any] = {"done": {}, "meta": {}}
        self._lock = Lock()
        self._load()

    def _load(self) -> None:
        if not os.path.exists(self.path):
            return

        try:
            with open(self.path, "r", encoding="utf-8") as handle:
                raw = json.load(handle)
        except (OSError, json.JSONDecodeError) as exc:
            raise BigFileError(f"Could not read checkpoint '{self.path}': {exc}") from exc

        if not isinstance(raw, dict):
            raise BigFileError(f"Invalid checkpoint structure: {self.path}")

        done = raw.get("done", {})
        meta = raw.get("meta", {})

        # Backward compatibility with the old {"done": ["chunk", ...]} format.
        if isinstance(done, list):
            done = {str(key): None for key in done}

        if not isinstance(done, dict) or not isinstance(meta, dict):
            raise BigFileError(f"Invalid checkpoint structure: {self.path}")

        self.state = {"done": done, "meta": meta}

    def save(self) -> None:
        parent = os.path.dirname(self.path) or "."
        os.makedirs(parent, exist_ok=True)

        fd, tmp_path = tempfile.mkstemp(prefix=".checkpoint_", suffix=".json", dir=parent, text=True)

        try:
            with os.fdopen(fd, "w", encoding="utf-8") as handle:
                json.dump(self.state, handle, ensure_ascii=False, indent=2)
                handle.flush()
                os.fsync(handle.fileno())
            os.replace(tmp_path, self.path)
        except Exception as exc:
            try:
                os.unlink(tmp_path)
            except OSError:
                pass
            raise BigFileError(f"Could not save checkpoint '{self.path}': {exc}") from exc

    def mark_done(self, key: str, output_path: Optional[str] = None) -> None:
        with self._lock:
            self.state["done"][str(key)] = output_path
            self.save()

    def get_output(self, key: str) -> Optional[str]:
        value = self.state["done"].get(str(key))
        return str(value) if value else None

    def is_done(self, key: str) -> bool:
        return str(key) in self.state["done"]


class ExternalRunner:
    @staticmethod
    def run(
        cmd: Sequence[str],
        log: LogFn,
        check: bool = True,
        tools: Optional[Mapping[str, Any]] = None,
    ) -> int:
        command = [str(item) for item in cmd]

        if not command:
            raise BigFileError("External command cannot be empty.")

        executable = command[0]

        if not os.path.isabs(executable) and os.sep not in executable:
            try:
                executable = require_tool(executable, tools=tools)
            except ExternalToolError as exc:
                raise BigFileError(str(exc)) from exc
            command[0] = executable

        log("[CMD] " + " ".join(command))

        try:
            process = subprocess.run(
                command,
                text=True,
                encoding="utf-8",
                errors="replace",
                capture_output=True,
                env=get_tool_environment(command[0]),
                check=False,
                shell=False,
            )
        except OSError as exc:
            raise BigFileError(f"Could not execute command: {' '.join(command)}\n{exc}") from exc

        if process.stdout:
            for line in process.stdout.splitlines():
                log(line)

        if process.stderr:
            for line in process.stderr.splitlines():
                log(line)

        if check and process.returncode != 0:
            raise BigFileError(
                f"Command failed with exit code {process.returncode}: {' '.join(command)}"
            )

        return process.returncode


class BigFileProcessor:
    """
    Large-file helper for:
      - streaming and chunking VCF/VCF.GZ files;
      - mapping a processing function over chunks;
      - checkpoint/resume;
      - bounded parallel chunk processing;
      - merging processed VCF chunks.

    External executable resolution is delegated to plantvarfilter.core.tools.
    """

    def __init__(
        self,
        settings: LargeFileSettings,
        logger: LogFn = print,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.s = settings
        self.log = logger
        self._tools = tools
        self.tmp = TempManager(self.s.temp_dir, prefix="pvf_big_")

    def cleanup(self) -> None:
        self.tmp.cleanup()

    @staticmethod
    def _is_gzip(path: str) -> bool:
        return str(path).lower().endswith(".gz")

    @staticmethod
    def _hash_path(path: str) -> str:
        absolute = os.path.realpath(os.path.expanduser(path))
        digest = hashlib.sha1(absolute.encode("utf-8", errors="ignore")).hexdigest()
        return digest[:10]

    @staticmethod
    def _validate_file(path: str, label: str = "file", nonempty: bool = True) -> str:
        resolved = str(Path(path).expanduser().resolve())

        if not os.path.isfile(resolved):
            raise BigFileError(f"{label} not found: {resolved}")

        if nonempty and os.path.getsize(resolved) == 0:
            raise BigFileError(f"{label} is empty: {resolved}")

        return resolved

    def _open_text(self, path: str):
        if self._is_gzip(path):
            raw = gzip.open(path, "rb")
            return io.TextIOWrapper(
                raw,
                encoding="utf-8",
                errors="strict",
                newline="",
            )

        return open(
            path,
            "r",
            encoding="utf-8",
            errors="strict",
            newline="",
            buffering=self.s.io_buffer_bytes,
        )

    def _resolve_bcftools(self, explicit_path: Optional[str] = None) -> str:
        tool_config: Optional[Mapping[str, Any]] = self._tools

        if explicit_path is not None and str(explicit_path).strip():
            tool_config = {"bcftools": str(explicit_path).strip()}

        try:
            return require_tool("bcftools", tools=tool_config)
        except ExternalToolError as exc:
            raise BigFileError(str(exc)) from exc

    def _read_vcf_header(self, path: str) -> List[str]:
        path = self._validate_file(path, "VCF")
        header: List[str] = []
        found_chrom = False

        try:
            with self._open_text(path) as handle:
                for line in handle:
                    if not line.startswith("#"):
                        break

                    header.append(line)

                    if line.startswith("#CHROM"):
                        found_chrom = True
        except (OSError, EOFError, UnicodeError) as exc:
            raise BigFileError(f"Could not read VCF header '{path}': {exc}") from exc

        if not header:
            raise BigFileError(f"Invalid VCF: missing header lines: {path}")

        if not found_chrom:
            raise BigFileError(f"Invalid VCF: missing #CHROM header: {path}")

        return header

    def _iter_vcf_records(self, path: str) -> Iterator[str]:
        path = self._validate_file(path, "VCF")

        try:
            with self._open_text(path) as handle:
                for line in handle:
                    if line and not line.startswith("#"):
                        yield line
        except (OSError, EOFError, UnicodeError) as exc:
            raise BigFileError(f"Could not stream VCF '{path}': {exc}") from exc

    def chunk_vcf_by_lines(
        self,
        input_vcf: str,
        chunk_lines: Optional[int] = None,
    ) -> List[str]:
        input_vcf = self._validate_file(input_vcf, "Input VCF")
        clines = int(chunk_lines if chunk_lines is not None else self.s.chunk_lines)

        if clines < 1:
            raise BigFileError("chunk_lines must be >= 1.")

        header = self._read_vcf_header(input_vcf)
        base = os.path.basename(input_vcf)

        if base.lower().endswith(".vcf.gz"):
            stem = base[:-7]
        elif base.lower().endswith(".vcf"):
            stem = base[:-4]
        else:
            stem = Path(base).stem

        out_paths: List[str] = []
        index = 0
        written = 0
        writer = None
        gzip_handle = None

        def new_chunk_path(i: int) -> str:
            return os.path.join(self.tmp.path, f"{stem}.part{i:05d}.vcf.gz")

        try:
            for record in self._iter_vcf_records(input_vcf):
                if writer is None:
                    part_path = new_chunk_path(index)

                    try:
                        gzip_handle = gzip.open(
                            part_path,
                            "wb",
                            compresslevel=self.s.compress_level,
                        )
                        writer = io.TextIOWrapper(gzip_handle, encoding="utf-8", newline="")
                    except OSError as exc:
                        raise BigFileError(f"Could not create chunk '{part_path}': {exc}") from exc

                    for header_line in header:
                        writer.write(header_line)

                    out_paths.append(part_path)
                    written = 0

                writer.write(record)
                written += 1

                if written >= clines:
                    writer.flush()
                    writer.close()
                    writer = None
                    gzip_handle = None
                    index += 1

            if writer is not None:
                writer.flush()
                writer.close()
                writer = None
                gzip_handle = None

        except Exception:
            if writer is not None:
                try:
                    writer.close()
                except Exception:
                    pass
            elif gzip_handle is not None:
                try:
                    gzip_handle.close()
                except Exception:
                    pass
            raise

        if not out_paths:
            raise BigFileError(f"Input VCF contains no variant records: {input_vcf}")

        for chunk in out_paths:
            self._validate_file(chunk, "VCF chunk")

        self.log(f"[BigFile] Chunked VCF: {len(out_paths)} part(s)")
        return out_paths

    def merge_vcfs(
        self,
        vcfs: List[str],
        out_vcf_gz: str,
        bcftools_path: Optional[str] = None,
    ) -> str:
        if not vcfs:
            raise BigFileError("No VCFs to merge.")

        validated_vcfs = [self._validate_file(path, "Processed VCF chunk") for path in vcfs]

        output = str(Path(out_vcf_gz).expanduser().resolve())
        os.makedirs(os.path.dirname(output) or ".", exist_ok=True)

        if self.s.merge_strategy == "bcftools":
            bcftools = self._resolve_bcftools(bcftools_path)

            ExternalRunner.run(
                [bcftools, "concat", "-a", "-Oz", "-o", output, *validated_vcfs],
                self.log,
                check=True,
                tools=self._tools,
            )

            self._validate_file(output, "Merged VCF")

            ExternalRunner.run(
                [bcftools, "index", "-f", "-p", "vcf", output],
                self.log,
                check=True,
                tools=self._tools,
            )

            index_candidates = [output + ".tbi", output + ".csi"]

            if not any(os.path.isfile(path) for path in index_candidates):
                raise BigFileError(
                    "bcftools indexing completed but no VCF index was created: "
                    f"{output}"
                )

            return output

        header = self._read_vcf_header(validated_vcfs[0])

        try:
            with gzip.open(output, "wb", compresslevel=self.s.compress_level) as raw:
                with io.TextIOWrapper(raw, encoding="utf-8", newline="") as writer:
                    for header_line in header:
                        writer.write(header_line)

                    for path in validated_vcfs:
                        with self._open_text(path) as handle:
                            for line in handle:
                                if line and not line.startswith("#"):
                                    writer.write(line)

                    writer.flush()
        except (OSError, EOFError, UnicodeError) as exc:
            raise BigFileError(f"Could not concatenate VCF chunks into '{output}': {exc}") from exc

        self._validate_file(output, "Merged VCF")
        return output

    @staticmethod
    def _guess_output_path(chunk_path: str) -> Optional[str]:
        if chunk_path.endswith(".vcf.gz"):
            return chunk_path[:-7] + ".proc.vcf.gz"
        return None

    def _resume_output(self, checkpoint: Checkpoint, key: str, part: str) -> Optional[str]:
        if not self.s.resume or not checkpoint.is_done(key):
            return None

        output = checkpoint.get_output(key)

        if not output:
            output = self._guess_output_path(part)

        if output and os.path.isfile(output) and os.path.getsize(output) > 0:
            return output

        self.log(f"[BigFile] Checkpoint exists but output is missing; reprocessing: {key}")
        return None

    def map_chunks(
        self,
        chunk_paths: List[str],
        fn: Callable[[str], str],
        checkpoint_key: str,
        checkpoint_dir: Optional[str] = None,
    ) -> List[str]:
        if not chunk_paths:
            return []

        chunks = [self._validate_file(path, "VCF chunk") for path in chunk_paths]

        ck_dir = str(
            Path(checkpoint_dir or self.tmp.path)
            .expanduser()
            .resolve()
        )
        os.makedirs(ck_dir, exist_ok=True)

        checkpoint = Checkpoint(os.path.join(ck_dir, f"{checkpoint_key}.json"))
        total = len(chunks)
        results: Dict[int, str] = {}
        pending: List[Tuple[int, str, str]] = []

        for index, part in enumerate(chunks):
            key = os.path.basename(part)
            resumed = self._resume_output(checkpoint, key, part)

            if resumed:
                self.log(f"[BigFile] Skip (resume): {key} ({index + 1}/{total})")
                results[index] = resumed
            else:
                pending.append((index, part, key))

        def process(index: int, part: str, key: str) -> Tuple[int, str]:
            self.log(f"[BigFile] Processing: {key} ({index + 1}/{total})")
            output = fn(part)

            if not output:
                raise BigFileError(f"Chunk processor returned no output for: {part}")

            output = self._validate_file(output, "Processed VCF chunk")
            checkpoint.mark_done(key, output)
            return index, output

        workers = min(self.s.max_workers, len(pending)) if pending else 0

        if workers <= 1:
            for index, part, key in pending:
                result_index, output = process(index, part, key)
                results[result_index] = output
        else:
            with ThreadPoolExecutor(max_workers=workers, thread_name_prefix="pvf-big") as executor:
                futures: Dict[Future, Tuple[int, str]] = {
                    executor.submit(process, index, part, key): (index, key)
                    for index, part, key in pending
                }

                try:
                    for future in as_completed(futures):
                        result_index, output = future.result()
                        results[result_index] = output
                except Exception:
                    for future in futures:
                        future.cancel()
                    raise

        if len(results) != len(chunks):
            raise BigFileError(
                f"Chunk processing incomplete: expected {len(chunks)} outputs, "
                f"received {len(results)}."
            )

        return [results[index] for index in range(len(chunks))]

    def preprocess_vcf_in_chunks(
        self,
        input_vcf: str,
        out_prefix: str,
        build_chunk_cmd: Callable[[str, str], List[str]],
        bcftools_path: Optional[str] = None,
    ) -> Tuple[str, List[str]]:
        """
        Generic chunked VCF preprocessing:

          1. Split the input VCF into record chunks.
          2. Run build_chunk_cmd(part_vcf, output_vcf) for each chunk.
          3. Validate and index every processed chunk.
          4. Merge chunks in their original genomic/input order.

        build_chunk_cmd must return an argv list, not a shell command string.
        """
        input_vcf = self._validate_file(input_vcf, "Input VCF")
        bcftools = self._resolve_bcftools(bcftools_path)

        chunks = self.chunk_vcf_by_lines(input_vcf, self.s.chunk_lines)

        def apply_chunk(part: str) -> str:
            out_part = (
                part[:-7] + ".proc.vcf.gz"
                if part.endswith(".vcf.gz")
                else part + ".proc.vcf.gz"
            )

            command = build_chunk_cmd(part, out_part)

            if not isinstance(command, (list, tuple)) or not command:
                raise BigFileError(
                    "build_chunk_cmd must return a non-empty argv list or tuple."
                )

            ExternalRunner.run(
                command,
                self.log,
                check=True,
                tools=self._tools,
            )

            self._validate_file(out_part, "Processed VCF chunk")

            ExternalRunner.run(
                [bcftools, "index", "-f", "-p", "vcf", out_part],
                self.log,
                check=True,
                tools=self._tools,
            )

            if not (
                os.path.isfile(out_part + ".tbi")
                or os.path.isfile(out_part + ".csi")
            ):
                raise BigFileError(
                    "Chunk indexing completed but no index was created: "
                    f"{out_part}"
                )

            return out_part

        checkpoint_key = f"ck_{self._hash_path(input_vcf)}"

        outputs = self.map_chunks(
            chunks,
            apply_chunk,
            checkpoint_key=checkpoint_key,
        )

        final_out = (
            out_prefix
            if str(out_prefix).endswith(".vcf.gz")
            else str(out_prefix) + ".vcf.gz"
        )

        merged = self.merge_vcfs(
            outputs,
            final_out,
            bcftools_path=bcftools,
        )

        self.log(f"[BigFile] Final merged: {merged}")
        return merged, outputs


__all__ = [
    "LargeFileSettings",
    "BigFileError",
    "TempManager",
    "Checkpoint",
    "ExternalRunner",
    "BigFileProcessor",
]