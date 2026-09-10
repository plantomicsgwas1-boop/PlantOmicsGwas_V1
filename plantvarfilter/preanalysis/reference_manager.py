# plantvarfilter/preanalysis/reference_manager.py

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence
import os
import shutil
import subprocess

from plantvarfilter.core.tools import (
    ExternalToolError,
    ToolNotFoundError,
    get_tool_environment,
    get_tool_version,
    resolve_tool,
)


@dataclass
class ReferenceIndexStatus:
    """Summary of reference indexing artifacts and tool availability."""

    fasta: str
    reference_dir: str
    faidx: Optional[str]
    dict: Optional[str]
    mmi: Optional[str]
    bt2_prefix: Optional[str]
    tools: Dict[str, Dict[str, Optional[str]]]
    ok: bool


class ReferenceManager:
    """
    Build and validate reference indexes used by downstream steps.

    Artifacts are co-located in a dedicated reference directory:

      - FASTA copy/hardlink
      - <fasta>.fai                   samtools faidx
      - <fasta_stem>.dict             samtools dict or Picard
      - <fasta_stem>.mmi              minimap2 index
      - <fasta_stem>_bt2.*.bt2[l]?    bowtie2-build index
    """

    def __init__(
        self,
        logger=print,
        workspace: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self.log = logger
        self.workspace = Path(workspace).expanduser().resolve() if workspace else None
        self._tools = tools

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def build_indices(
        self,
        fasta: str,
        out_dir: Optional[str] = None,
        build_mmi: bool = True,
        build_bt2: bool = True,
        build_dict: bool = True,
    ) -> ReferenceIndexStatus:
        """
        Build any requested missing indexes for the supplied FASTA.

        Returns
        -------
        ReferenceIndexStatus
            Snapshot of generated reference artifacts and available tools.
        """

        fa_src = self._require_nonempty_file(fasta, "Reference FASTA")

        ref_dir = Path(
            out_dir or self._default_reference_dir_for(fa_src)
        ).expanduser().resolve()

        ref_dir.mkdir(parents=True, exist_ok=True)

        # --------------------------------------------------------------
        # Place FASTA inside the managed reference directory
        # --------------------------------------------------------------

        fa_dst = ref_dir / fa_src.name

        if os.path.realpath(fa_src) != os.path.realpath(fa_dst):
            if not fa_dst.exists():
                try:
                    os.link(str(fa_src), str(fa_dst))
                    self.log(f"[REF] Linked FASTA -> {fa_dst}")

                except OSError:
                    shutil.copy2(str(fa_src), str(fa_dst))
                    self.log(f"[REF] Copied FASTA -> {fa_dst}")

        self._require_nonempty_file(str(fa_dst), "Managed reference FASTA")

        # --------------------------------------------------------------
        # samtools faidx
        # --------------------------------------------------------------

        samtools = self._tool_path("samtools")

        fai = Path(str(fa_dst) + ".fai")

        if samtools:
            if not self._is_nonempty_file(fai):
                self._run(
                    [samtools, "faidx", str(fa_dst)],
                    tag="samtools faidx",
                )

            self._require_nonempty_file(
                str(fai),
                "samtools FASTA index",
            )

        else:
            self.log(
                "[REF] samtools is unavailable; FASTA .fai index will not be generated."
            )

        # --------------------------------------------------------------
        # Sequence dictionary
        # --------------------------------------------------------------

        if build_dict:
            dict_path = ref_dir / f"{fa_dst.stem}.dict"

            if not self._is_nonempty_file(dict_path):
                if samtools and self._supports_samtools_dict(samtools):
                    try:
                        self._run(
                            [
                                samtools,
                                "dict",
                                str(fa_dst),
                                "-o",
                                str(dict_path),
                            ],
                            tag="samtools dict",
                        )

                    except Exception as exc:
                        self.log(
                            f"[REF] samtools dict failed ({exc}). "
                            "Trying Picard if available."
                        )

                        self._safe_remove(dict_path)

                        self._try_picard_dict(
                            fa_dst,
                            dict_path,
                        )

                else:
                    self._try_picard_dict(
                        fa_dst,
                        dict_path,
                    )

        # --------------------------------------------------------------
        # Minimap2 index
        # --------------------------------------------------------------

        if build_mmi:
            minimap2 = self._tool_path("minimap2")
            mmi = ref_dir / f"{fa_dst.stem}.mmi"

            if minimap2:
                if not self._is_nonempty_file(mmi):
                    self._run(
                        [
                            minimap2,
                            "-d",
                            str(mmi),
                            str(fa_dst),
                        ],
                        tag="minimap2",
                    )

                self._require_nonempty_file(
                    str(mmi),
                    "Minimap2 reference index",
                )

            else:
                self.log(
                    "[REF] minimap2 is unavailable; .mmi index will not be generated."
                )

        # --------------------------------------------------------------
        # Bowtie2 index
        # --------------------------------------------------------------

        if build_bt2:
            bt2_build = self._tool_path("bowtie2-build")
            bt2_prefix = ref_dir / f"{fa_dst.stem}_bt2"

            if bt2_build:
                if not self._bowtie2_index_exists(bt2_prefix):
                    self._run(
                        [
                            bt2_build,
                            str(fa_dst),
                            str(bt2_prefix),
                        ],
                        tag="bowtie2-build",
                    )

                if not self._bowtie2_index_exists(bt2_prefix):
                    raise RuntimeError(
                        "[REF] bowtie2-build completed but a complete "
                        f"Bowtie2 index was not created for prefix: {bt2_prefix}"
                    )

            else:
                self.log(
                    "[REF] bowtie2-build is unavailable; Bowtie2 index will not be generated."
                )

        return self.check_status(str(fa_dst))

    def check_status(
        self,
        fasta_in_reference_dir: str,
    ) -> ReferenceIndexStatus:
        """Return a status snapshot of all reference artifacts and tools."""

        fa = self._require_nonempty_file(
            fasta_in_reference_dir,
            "Reference FASTA",
        )

        ref_dir = fa.parent

        tools = {
            "samtools": self._tool_info("samtools"),
            "minimap2": self._tool_info("minimap2"),
            "bowtie2-build": self._tool_info("bowtie2-build"),
            "picard": self._tool_info("picard"),
        }

        faidx = Path(str(fa) + ".fai")
        dict_path = ref_dir / f"{fa.stem}.dict"
        mmi = ref_dir / f"{fa.stem}.mmi"
        bt2_prefix = ref_dir / f"{fa.stem}_bt2"

        faidx_path = str(faidx) if self._is_nonempty_file(faidx) else None
        dict_result = str(dict_path) if self._is_nonempty_file(dict_path) else None
        mmi_result = str(mmi) if self._is_nonempty_file(mmi) else None

        bt2_result = (
            str(bt2_prefix)
            if self._bowtie2_index_exists(bt2_prefix)
            else None
        )

        status = ReferenceIndexStatus(
            fasta=str(fa),
            reference_dir=str(ref_dir),
            faidx=faidx_path,
            dict=dict_result,
            mmi=mmi_result,
            bt2_prefix=bt2_result,
            tools=tools,
            ok=False,
        )

        status.ok = bool(
            status.faidx
            and (
                status.mmi
                or status.bt2_prefix
            )
        )

        return status

    # ------------------------------------------------------------------
    # Tool resolution
    # ------------------------------------------------------------------

    def _tool_path(
        self,
        name: str,
    ) -> Optional[str]:
        """
        Resolve an optional external tool through the centralized resolver.

        Missing optional tools return None. Invalid explicit configuration
        remains a hard error and is not silently ignored.
        """

        try:
            path = resolve_tool(
                name,
                tools=self._tools,
            )

        except ToolNotFoundError:
            return None

        except ExternalToolError as exc:
            raise RuntimeError(
                f"[REF] Failed to resolve external tool '{name}': {exc}"
            ) from exc

        return str(path) if path else None

    def _tool_info(
        self,
        name: str,
    ) -> Dict[str, Optional[str]]:
        path = self._tool_path(name)

        if not path:
            return {
                "path": None,
                "version": None,
            }

        version = self._probe_version(
            name,
            path,
        )

        return {
            "path": path,
            "version": version,
        }

    def _probe_version(
        self,
        name: str,
        path: str,
    ) -> Optional[str]:
        """
        Probe the executable version without changing tool-resolution policy.
        """

        try:
            version = get_tool_version(
                name,
                tools={name: path},
            )

            if version:
                return str(version).strip() or None

        except Exception:
            pass

        # Picard does not always provide a conventional --version interface.
        if name == "picard":
            try:
                proc = subprocess.run(
                    [path],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.STDOUT,
                    text=True,
                    encoding="utf-8",
                    errors="replace",
                    env=get_tool_environment(path),
                    check=False,
                    shell=False,
                    timeout=10,
                )

                output = proc.stdout or ""

                for line in output.splitlines():
                    line = line.strip()

                    if line:
                        return line

            except (
                OSError,
                subprocess.TimeoutExpired,
            ):
                pass

        return None

    # ------------------------------------------------------------------
    # Command execution
    # ------------------------------------------------------------------

    def _run(
        self,
        cmd: Sequence[str],
        tag: str = "cmd",
    ) -> None:
        command = [
            str(value)
            for value in cmd
        ]

        if not command:
            raise RuntimeError(
                "[REF] Cannot execute an empty command."
            )

        self.log(
            "[REF] $ " + " ".join(command)
        )

        try:
            proc = subprocess.run(
                command,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(command[0]),
                check=False,
                shell=False,
            )

        except OSError as exc:
            raise RuntimeError(
                f"[REF] Could not execute {tag}:\n"
                f"{' '.join(command)}\n"
                f"{exc}"
            ) from exc

        output = proc.stdout or ""

        if output.strip():
            self.log(
                output.strip()
            )

        if proc.returncode != 0:
            raise RuntimeError(
                f"[REF] {tag} failed with exit code {proc.returncode}:\n"
                f"{' '.join(command)}\n"
                f"{output.strip()}"
            )

    # ------------------------------------------------------------------
    # Sequence dictionary
    # ------------------------------------------------------------------

    def _supports_samtools_dict(
        self,
        samtools_path: str,
    ) -> bool:
        try:
            proc = subprocess.run(
                [
                    samtools_path,
                    "dict",
                    "-h",
                ],
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(samtools_path),
                check=False,
                shell=False,
                timeout=10,
            )

            return proc.returncode == 0

        except (
            OSError,
            subprocess.TimeoutExpired,
        ):
            return False

    def _try_picard_dict(
        self,
        fa_dst: Path,
        dict_path: Path,
    ) -> None:
        picard = self._tool_path(
            "picard"
        )

        if not picard:
            self.log(
                "[REF] Picard is unavailable; sequence dictionary creation skipped."
            )

            return

        try:
            self._run(
                [
                    picard,
                    "CreateSequenceDictionary",
                    f"R={fa_dst}",
                    f"O={dict_path}",
                ],
                tag="picard CreateSequenceDictionary",
            )

        except Exception as exc:
            self._safe_remove(
                dict_path
            )

            self.log(
                f"[REF] Picard dictionary creation failed: {exc}"
            )

            return

        if not self._is_nonempty_file(dict_path):
            self.log(
                "[REF] Picard completed but no usable sequence dictionary "
                f"was created: {dict_path}"
            )

    # ------------------------------------------------------------------
    # Bowtie2 index validation
    # ------------------------------------------------------------------

    def _bowtie2_index_exists(
        self,
        prefix: Path,
    ) -> bool:
        """
        Return True only when a complete small or large Bowtie2 index exists.
        """

        base = prefix.parent / prefix.name

        small_index = [
            Path(f"{base}.1.bt2"),
            Path(f"{base}.2.bt2"),
            Path(f"{base}.3.bt2"),
            Path(f"{base}.4.bt2"),
            Path(f"{base}.rev.1.bt2"),
            Path(f"{base}.rev.2.bt2"),
        ]

        large_index = [
            Path(f"{base}.1.bt2l"),
            Path(f"{base}.2.bt2l"),
            Path(f"{base}.3.bt2l"),
            Path(f"{base}.4.bt2l"),
            Path(f"{base}.rev.1.bt2l"),
            Path(f"{base}.rev.2.bt2l"),
        ]

        return (
            self._all_nonempty_files(small_index)
            or self._all_nonempty_files(large_index)
        )

    # ------------------------------------------------------------------
    # Filesystem helpers
    # ------------------------------------------------------------------

    def _default_reference_dir_for(
        self,
        fasta: Path,
    ) -> str:
        if self.workspace:
            return str(
                self.workspace
                / "reference"
            )

        return str(
            fasta.parent
            / "reference"
        )

    @staticmethod
    def _require_nonempty_file(
        path: str,
        description: str,
    ) -> Path:
        candidate = Path(
            path
        ).expanduser().resolve()

        if not candidate.exists():
            raise FileNotFoundError(
                f"{description} not found: {candidate}"
            )

        if not candidate.is_file():
            raise RuntimeError(
                f"{description} is not a regular file: {candidate}"
            )

        if candidate.stat().st_size <= 0:
            raise RuntimeError(
                f"{description} is empty: {candidate}"
            )

        return candidate

    @staticmethod
    def _is_nonempty_file(
        path: Path,
    ) -> bool:
        try:
            return (
                path.exists()
                and path.is_file()
                and path.stat().st_size > 0
            )

        except OSError:
            return False

    def _all_nonempty_files(
        self,
        paths: Sequence[Path],
    ) -> bool:
        return all(
            self._is_nonempty_file(path)
            for path in paths
        )

    @staticmethod
    def _safe_remove(
        path: Path,
    ) -> None:
        try:
            path.unlink(
                missing_ok=True
            )

        except OSError:
            pass


__all__ = [
    "ReferenceManager",
    "ReferenceIndexStatus",
]