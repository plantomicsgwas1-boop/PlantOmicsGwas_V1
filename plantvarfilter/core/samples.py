"""
PlantOmicsGWAS Core - Multi-sample read inputs

A population GWAS starts from reads of many samples. This module resolves the
samples of a workflow run and runs a single-sample pipeline step once per
sample.

Samples come from, in order of priority:

1. ``reads1`` / ``reads2`` inputs: one explicitly named sample;
2. ``samples_file``: a TSV or CSV table with the columns ``sample``,
   ``reads1`` and optionally ``reads2`` (paths relative to the table);
3. ``fastq_dir``: every FASTQ file in the folder, paired by mate token
   (``_R1``/``_R2``, ``_1``/``_2``, ``.1``/``.2``, ``-R1``/``-R2``, with an
   optional Illumina ``_001`` suffix). A file without a mate token is a
   single-end sample; for long reads every file is one sample.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional

FASTQ_SUFFIX = re.compile(r"\.(?:fastq|fq)(?:\.gz)?$", re.IGNORECASE)
MATE_PATTERN = re.compile(
    r"^(?P<sample>.+?)[._-](?:R)?(?P<mate>[12])(?:_001)?\.(?:fastq|fq)(?:\.gz)?$",
    re.IGNORECASE,
)
SAMPLE_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")


class SampleSheetError(ValueError):
    """Raised when the samples of a run cannot be resolved safely."""


@dataclass(frozen=True)
class FastqSample:
    name: str
    reads1: str
    reads2: Optional[str] = None


def _check_name(name: str, origin: str) -> str:
    name = str(name).strip()
    if not SAMPLE_NAME.match(name):
        raise SampleSheetError(
            f"Invalid sample name {name!r} in {origin}. Use letters, digits, "
            "'.', '_' or '-', starting with a letter or digit."
        )
    return name


def _check_file(path: Path, label: str) -> str:
    path = path.expanduser().resolve()
    if not path.is_file():
        raise SampleSheetError(f"{label} not found: {path}")
    if path.stat().st_size <= 0:
        raise SampleSheetError(f"{label} is empty: {path}")
    return str(path)


def read_samples_file(path: str | Path) -> List[FastqSample]:
    """Read a sample sheet (TSV or CSV) with sample, reads1[, reads2]."""
    sheet = Path(str(path)).expanduser().resolve()
    if not sheet.is_file():
        raise SampleSheetError(f"samples_file not found: {sheet}")

    text = sheet.read_text().splitlines()
    rows = [line for line in text if line.strip() and not line.lstrip().startswith("#")]
    if not rows:
        raise SampleSheetError(f"samples_file is empty: {sheet}")

    delimiter = "\t" if "\t" in rows[0] else ","
    reader = csv.DictReader(rows, delimiter=delimiter)
    fields = [str(f).strip().lower() for f in (reader.fieldnames or [])]
    if "sample" not in fields or "reads1" not in fields:
        raise SampleSheetError(
            f"samples_file must have the columns 'sample' and 'reads1' "
            f"(and optionally 'reads2'): {sheet}"
        )

    samples: List[FastqSample] = []
    seen = set()
    for line_no, raw in enumerate(reader, start=2):
        row = {str(k).strip().lower(): (v or "").strip() for k, v in raw.items() if k}
        name = _check_name(row.get("sample", ""), f"{sheet.name} line {line_no}")
        if name in seen:
            raise SampleSheetError(f"Duplicate sample {name!r} in {sheet}")
        seen.add(name)

        r1 = row.get("reads1", "")
        if not r1:
            raise SampleSheetError(f"Sample {name!r} has no reads1 in {sheet}")
        r1_path = _check_file(sheet.parent / r1, f"reads1 of sample {name!r}")

        r2 = row.get("reads2", "")
        r2_path = _check_file(sheet.parent / r2, f"reads2 of sample {name!r}") if r2 else None

        samples.append(FastqSample(name, r1_path, r2_path))

    if not samples:
        raise SampleSheetError(f"samples_file lists no samples: {sheet}")
    return samples


def discover_fastq_samples(fastq_dir: str | Path, long_reads: bool = False) -> List[FastqSample]:
    """Group the FASTQ files of a folder into samples."""
    folder = Path(str(fastq_dir)).expanduser().resolve()
    if not folder.is_dir():
        raise SampleSheetError(f"FASTQ directory not found: {folder}")

    files = sorted(p for p in folder.iterdir() if p.is_file() and FASTQ_SUFFIX.search(p.name))
    if not files:
        raise SampleSheetError(f"No FASTQ files found in: {folder}")

    if long_reads:
        names = [FASTQ_SUFFIX.sub("", p.name) for p in files]
        if len(set(names)) != len(names):
            raise SampleSheetError(f"Two FASTQ files give the same sample name in {folder}")
        return [FastqSample(_check_name(n, p.name), _check_file(p, "FASTQ")) for n, p in zip(names, files)]

    mates: Dict[str, Dict[str, Path]] = {}
    for path in files:
        match = MATE_PATTERN.match(path.name)
        if match:
            name, mate = match.group("sample"), match.group("mate")
        else:
            name, mate = FASTQ_SUFFIX.sub("", path.name), "1"
        slot = mates.setdefault(name, {})
        if mate in slot:
            raise SampleSheetError(
                f"Sample {name!r} has more than one mate-{mate} file in {folder} "
                f"({slot[mate].name}, {path.name}). Use a samples_file instead."
            )
        slot[mate] = path

    samples = []
    for name in sorted(mates):
        slot = mates[name]
        if "1" not in slot:
            raise SampleSheetError(f"Sample {name!r} has a mate-2 file but no mate-1 file in {folder}")
        samples.append(
            FastqSample(
                _check_name(name, folder.name),
                _check_file(slot["1"], f"reads1 of sample {name!r}"),
                _check_file(slot["2"], f"reads2 of sample {name!r}") if "2" in slot else None,
            )
        )
    return samples


def resolve_fastq_samples(context: Any, long_reads: bool = False) -> Optional[List[FastqSample]]:
    """Return the samples of a multi-sample run, or None for one sample.

    None means the step should use its single-sample behaviour (explicit
    reads1/reads2, or a folder holding exactly one sample).
    """
    if context.get_input("reads1"):
        return None

    sheet = context.get_input("samples_file")
    if sheet:
        return read_samples_file(sheet)

    fastq_dir = context.get_input("fastq_dir")
    if not fastq_dir:
        return None

    samples = discover_fastq_samples(fastq_dir, long_reads=long_reads)
    return samples if len(samples) > 1 else None


class _SampleContext:
    """A view of the pipeline context with per-sample input overrides."""

    def __init__(self, base: Any, overrides: Mapping[str, Any], output_dir: Optional[Path] = None):
        object.__setattr__(self, "_base", base)
        object.__setattr__(self, "_overrides", dict(overrides))
        object.__setattr__(self, "_output_dir", output_dir)

    @property
    def output_dir(self) -> Path:
        return self._output_dir if self._output_dir is not None else self._base.output_dir

    def get_input(self, key: str, default: Any = None) -> Any:
        if key in self._overrides:
            value = self._overrides[key]
            return default if value is None else value
        return self._base.get_input(key, default)

    def has_input(self, key: str) -> bool:
        if key in self._overrides:
            return self._overrides[key] not in (None, "")
        return self._base.has_input(key)

    def __getattr__(self, name: str) -> Any:
        return getattr(self._base, name)


def run_per_sample(
    step: Any,
    context: Any,
    samples: List[Any],
    overrides: Callable[[Any], Mapping[str, Any]],
    output_dir: Optional[Callable[[Any], Path]] = None,
    label: Callable[[Any], str] = lambda s: s.name,
) -> List[Dict[str, Any]]:
    """Run a single-sample step once per sample and return each run's outputs.

    A fresh instance of the step's class runs each sample against a view of
    the context in which ``overrides(sample)`` replace the matching inputs,
    so the single-sample code path is reused unchanged.
    """
    results = []
    for index, sample in enumerate(samples, start=1):
        name = label(sample)
        print(f"[{step.step_id}] sample {index}/{len(samples)}: {name}")
        runner = type(step)()
        runner.result = runner._new_result()
        view = _SampleContext(
            context,
            overrides(sample),
            output_dir(sample) if output_dir else None,
        )
        try:
            runner.execute(view)
        except Exception as exc:
            raise RuntimeError(f"{step.step_id} failed for sample {name!r}: {exc}") from exc
        for warning in getattr(runner.result, "warnings", []) or []:
            step.warning(f"{name}: {warning}")
        results.append(dict(runner.result.outputs))
    return results


__all__ = [
    "FastqSample",
    "SampleSheetError",
    "discover_fastq_samples",
    "read_samples_file",
    "resolve_fastq_samples",
    "run_per_sample",
]