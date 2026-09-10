# plantvarfilter/ld_utils.py

from __future__ import annotations

import csv
import os
import re
import subprocess
from typing import Any, Dict, List, Mapping, Optional, Tuple

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


class LDAnalysisError(Exception):
    """Raised when LD/diversity analysis cannot be completed safely."""


def _resolve_plink(plink_bin: Optional[str] = None, tools: Optional[Mapping[str, Any]] = None) -> str:
    """Resolve PLINK through the centralized external-tool resolver."""
    tool_config: Optional[Mapping[str, Any]] = tools

    if plink_bin is not None and str(plink_bin).strip():
        tool_config = {"plink": str(plink_bin).strip()}

    try:
        return require_tool("plink", tools=tool_config)
    except ExternalToolError as exc:
        raise LDAnalysisError(f"PLINK executable could not be resolved: {exc}") from exc


def _run(cmd: List[str]) -> str:
    """Run an external command using the centralized tool environment."""
    if not cmd:
        raise LDAnalysisError("External command cannot be empty.")

    command = [str(x) for x in cmd]

    try:
        proc = subprocess.run(
            command,
            text=True,
            capture_output=True,
            encoding="utf-8",
            errors="replace",
            env=get_tool_environment(command[0]),
            check=False,
            shell=False,
        )
    except OSError as exc:
        raise LDAnalysisError(f"Could not execute command: {' '.join(command)}\n{exc}") from exc

    if proc.returncode != 0:
        raise LDAnalysisError(
            f"Command failed ({proc.returncode}): {' '.join(command)}\n"
            f"STDOUT:\n{proc.stdout or ''}\n"
            f"STDERR:\n{proc.stderr or ''}"
        )

    return proc.stdout or ""


def _parse_region(region: Optional[str]) -> Tuple[Optional[str], Optional[int], Optional[int]]:
    if not region or not str(region).strip():
        return None, None, None

    match = re.match(r"^(\w+):(\d+)[-:](\d+)$", region.replace(",", ""))

    if not match:
        raise LDAnalysisError("Region must look like: chr1:100000-200000")

    chrom, start, end = match.group(1), int(match.group(2)), int(match.group(3))

    if end < start:
        start, end = end, start

    return chrom, start, end


def _ensure_dir(path: str) -> None:
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)


class LDAnalyzer:
    def __init__(
        self,
        plink_bin: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ):
        self._tools = tools
        self.plink = _resolve_plink(plink_bin=plink_bin, tools=tools)

    def _plink_base(
        self,
        bfile_prefix: Optional[str] = None,
        vcf_path: Optional[str] = None,
        out_prefix: Optional[str] = None,
        keep_samples: Optional[str] = None,
        region: Optional[str] = None,
    ) -> List[str]:
        if not out_prefix:
            raise LDAnalysisError("out_prefix is required")

        _ensure_dir(out_prefix + ".x")

        cmd = [
            self.plink,
            "--allow-no-sex",
            "--silent",
            "--out",
            out_prefix,
        ]

        if bfile_prefix:
            cmd += ["--bfile", bfile_prefix]
        elif vcf_path:
            cmd += ["--vcf", vcf_path, "--vcf-half-call", "missing"]
        else:
            raise LDAnalysisError("Either bfile_prefix or vcf_path must be provided")

        if keep_samples:
            cmd += ["--keep", keep_samples]

        if region:
            chrom, start, end = _parse_region(region)

            if chrom:
                cmd += [
                    "--chr",
                    str(chrom),
                    "--from-bp",
                    str(start),
                    "--to-bp",
                    str(end),
                ]

        return cmd

    # ---------- LD decay ----------
    def ld_decay(
        self,
        out_prefix: str,
        bfile_prefix: Optional[str] = None,
        vcf_path: Optional[str] = None,
        window_kb: int = 500,
        window_snps: int = 5000,
        max_dist_kb: int = 1000,
        min_r2: float = 0.1,
        region: Optional[str] = None,
        keep_samples: Optional[str] = None,
    ) -> Dict[str, str]:
        """
        Produces:
          - <out_prefix>.ld.gz        (pairwise LD list)
          - <out_prefix>.decay.csv    (binned mean r^2 vs distance)
          - <out_prefix>.decay.png    (plot)
        """

        cmd = self._plink_base(
            bfile_prefix=bfile_prefix,
            vcf_path=vcf_path,
            out_prefix=out_prefix,
            keep_samples=keep_samples,
            region=region,
        )

        cmd += [
            "--r2",
            "yes-really",
            "gz",
            "--ld-window-kb",
            str(window_kb),
            "--ld-window",
            str(window_snps),
            "--ld-window-r2",
            str(min_r2),
        ]

        _run(cmd)

        ld_gz = out_prefix + ".ld.gz"

        if not os.path.exists(ld_gz):
            raise LDAnalysisError("plink did not create .ld.gz")

        import gzip

        dists: List[int] = []
        r2s: List[float] = []

        with gzip.open(ld_gz, "rt") as fh:
            header = fh.readline().strip().split()

            r2_key = "R2" if "R2" in header else "R^2"

            try:
                idx_bp_a = header.index("BP_A")
                idx_bp_b = header.index("BP_B")
                idx_r2 = header.index(r2_key)
            except ValueError as exc:
                raise LDAnalysisError(
                    f"Unexpected PLINK LD header in {ld_gz}: {' '.join(header)}"
                ) from exc

            for line in fh:
                parts = line.strip().split()

                try:
                    distance = abs(int(parts[idx_bp_b]) - int(parts[idx_bp_a]))
                    r2 = float(parts[idx_r2])
                except Exception:
                    continue

                dists.append(distance)
                r2s.append(r2)

        if not dists:
            raise LDAnalysisError("No LD pairs returned by plink (check filters/region)")

        max_bp = max(dists)
        bin_size_bp = max(1, int(max(1000, max_bp // 50)))

        bins: Dict[int, List[float]] = {}

        for distance, r2 in zip(dists, r2s):
            bin_start = (distance // bin_size_bp) * bin_size_bp
            bins.setdefault(bin_start, []).append(r2)

        rows: List[Tuple[float, float]] = []

        for bin_start in sorted(bins):
            values = bins[bin_start]
            mean_r2 = sum(values) / len(values)
            distance_kb = bin_start / 1000.0
            rows.append((distance_kb, mean_r2))

        decay_csv = out_prefix + ".decay.csv"

        with open(decay_csv, "w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["distance_kb", "mean_r2"])

            for distance_kb, r2 in rows:
                writer.writerow([f"{distance_kb:.6f}", f"{r2:.6f}"])

        try:
            import matplotlib

            matplotlib.use("Agg")

            import matplotlib.pyplot as plt

            xs = [row[0] for row in rows]
            ys = [row[1] for row in rows]

            plt.figure(figsize=(6, 4))
            plt.plot(xs, ys)
            plt.xlabel("Distance (kb)")
            plt.ylabel("Mean r²")
            plt.title("LD decay")
            plt.tight_layout()

            decay_png = out_prefix + ".decay.png"
            plt.savefig(decay_png, dpi=150)
            plt.close()

        except Exception:
            decay_png = ""

        return {
            "pairs_gz": ld_gz,
            "decay_csv": decay_csv,
            "decay_png": decay_png,
        }

    # ---------- LD heatmap ----------
    def ld_heatmap(
        self,
        out_prefix: str,
        bfile_prefix: Optional[str] = None,
        vcf_path: Optional[str] = None,
        region: Optional[str] = None,
        window_snps: int = 1000,
        min_r2: float = 0.0,
        keep_samples: Optional[str] = None,
        max_snps_for_plot: int = 500,
    ) -> Dict[str, str]:
        """
        Produces a square r^2 matrix heatmap for the given region.
        If region is None, PLINK will use all SNPs up to window_snps.
        """

        cmd = self._plink_base(
            bfile_prefix=bfile_prefix,
            vcf_path=vcf_path,
            out_prefix=out_prefix,
            keep_samples=keep_samples,
            region=region,
        )

        cmd += [
            "--r2",
            "yes-really",
            "gz",
            "--ld-window",
            str(window_snps),
            "--ld-window-r2",
            str(min_r2),
        ]

        _run(cmd)

        ld_gz = out_prefix + ".ld.gz"

        if not os.path.exists(ld_gz):
            raise LDAnalysisError("plink did not create .ld.gz")

        import gzip

        snp_index: Dict[str, int] = {}
        pairs: List[Tuple[int, int, float]] = []

        with gzip.open(ld_gz, "rt") as fh:
            header = fh.readline().strip().split()

            r2_key = "R2" if "R2" in header else "R^2"

            try:
                idx_snp_a = header.index("SNP_A")
                idx_snp_b = header.index("SNP_B")
                idx_r2 = header.index(r2_key)
            except ValueError as exc:
                raise LDAnalysisError(
                    f"Unexpected PLINK LD header in {ld_gz}: {' '.join(header)}"
                ) from exc

            for line in fh:
                parts = line.strip().split()

                try:
                    snp_a = parts[idx_snp_a]
                    snp_b = parts[idx_snp_b]
                    r2 = float(parts[idx_r2])
                except Exception:
                    continue

                if snp_a not in snp_index:
                    snp_index[snp_a] = len(snp_index)

                if snp_b not in snp_index:
                    snp_index[snp_b] = len(snp_index)

                pairs.append(
                    (
                        snp_index[snp_a],
                        snp_index[snp_b],
                        r2,
                    )
                )

        n = len(snp_index)

        if n > max_snps_for_plot:
            keep = set(range(max_snps_for_plot))
            pairs = [
                (i, j, r2)
                for i, j, r2 in pairs
                if i in keep and j in keep
            ]
            n = max_snps_for_plot

        import numpy as np

        matrix = np.full(
            (n, n),
            np.nan,
            dtype=float,
        )

        for i, j, r2 in pairs:
            if i < n and j < n:
                matrix[i, j] = r2
                matrix[j, i] = r2

        for i in range(n):
            matrix[i, i] = 1.0

        try:
            import matplotlib

            matplotlib.use("Agg")

            import matplotlib.pyplot as plt

            plt.figure(figsize=(6, 5))

            image = plt.imshow(
                matrix,
                interpolation="nearest",
                origin="lower",
                vmin=0.0,
                vmax=1.0,
            )

            plt.colorbar(
                image,
                fraction=0.046,
                pad=0.04,
                label="r²",
            )

            plt.title("LD heatmap")
            plt.tight_layout()

            heat_png = out_prefix + ".heatmap.png"
            plt.savefig(heat_png, dpi=150)
            plt.close()

        except Exception:
            heat_png = ""

        return {
            "pairs_gz": ld_gz,
            "heat_png": heat_png,
        }

    # ---------- Diversity metrics ----------
    def diversity(
        self,
        out_prefix: str,
        bfile_prefix: Optional[str] = None,
        vcf_path: Optional[str] = None,
        keep_samples: Optional[str] = None,
        region: Optional[str] = None,
    ) -> Dict[str, str]:
        """
        Uses PLINK to compute common per-variant and per-sample metrics:
          --freq  (MAF)
          --hardy (HWE)
          --het   (observed/expected het per individual)

        Produces:
          <out_prefix>.frq
          <out_prefix>.hwe
          <out_prefix>.het
          <out_prefix>.diversity.csv
        """

        base = self._plink_base(
            bfile_prefix=bfile_prefix,
            vcf_path=vcf_path,
            out_prefix=out_prefix,
            keep_samples=keep_samples,
            region=region,
        )

        _run(base + ["--freq"])
        _run(base + ["--hardy"])
        _run(base + ["--het"])

        frq = out_prefix + ".frq"
        hwe = out_prefix + ".hwe"
        het = out_prefix + ".het"
        summary_csv = out_prefix + ".diversity.csv"

        try:
            import pandas as pd

            df_frq = (
                pd.read_csv(frq, sep=r"\s+", engine="python")
                if os.path.exists(frq)
                else None
            )

            df_hwe = (
                pd.read_csv(hwe, sep=r"\s+", engine="python")
                if os.path.exists(hwe)
                else None
            )

            df_het = (
                pd.read_csv(het, sep=r"\s+", engine="python")
                if os.path.exists(het)
                else None
            )

            rows: List[Tuple[str, float]] = []

            if df_frq is not None and "MAF" in df_frq.columns:
                maf = pd.to_numeric(
                    df_frq["MAF"].replace(".", "0"),
                    errors="coerce",
                )

                mean_maf = float(maf.mean())
                low05 = float((maf < 0.05).mean())

                rows.append(("mean_maf", mean_maf))
                rows.append(("fraction_maf_lt_0.05", low05))

            if df_hwe is not None and "P" in df_hwe.columns:
                p_values = pd.to_numeric(
                    df_hwe["P"].replace(".", "1"),
                    errors="coerce",
                )

                fails = float((p_values < 1e-6).mean())
                rows.append(("hwe_fail_fraction_p_lt_1e-6", fails))

            if df_het is not None and "F" in df_het.columns:
                f_values = pd.to_numeric(
                    df_het["F"],
                    errors="coerce",
                )

                mean_f = float(f_values.mean())
                rows.append(("mean_inbreeding_coeff_F", mean_f))

            with open(
                summary_csv,
                "w",
                newline="",
                encoding="utf-8",
            ) as handle:
                writer = csv.writer(handle)
                writer.writerow(["metric", "value"])

                for key, value in rows:
                    writer.writerow([key, f"{value:.6g}"])

        except Exception:
            with open(
                summary_csv,
                "w",
                newline="",
                encoding="utf-8",
            ) as handle:
                csv.writer(handle).writerow(["metric", "value"])

        return {
            "frq": frq,
            "hwe": hwe,
            "het": het,
            "summary_csv": summary_csv,
        }


__all__ = [
    "LDAnalysisError",
    "LDAnalyzer",
]