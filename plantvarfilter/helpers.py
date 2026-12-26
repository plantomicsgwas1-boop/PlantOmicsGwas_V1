# plantvarfilter/helpers.py

from __future__ import annotations

import configparser
import os
import shutil
import subprocess
from datetime import datetime
from typing import Any, Mapping, Optional, Sequence

import numpy as np
import pandas as pd

from plantvarfilter.core.tools import ExternalToolError, get_tool_environment, require_tool


class HELPERS:
    COMMON_PLINK_FLAGS = ["--allow-extra-chr", "--chr-set", "26"]

    def __init__(self, tools: Optional[Mapping[str, Any]] = None):
        self._tools = tools

    def replace_with_integers(self, input_file):
        """Map non-numeric chromosome labels in a .bim file to numeric codes.

        Numeric labels keep their own value. Non-numeric labels (e.g. "1A",
        "scaffold_12") get codes above the largest numeric label in the file,
        in order of first appearance, so no two chromosomes share a code.
        """
        labels = []
        seen = set()
        max_numeric = 0

        with open(input_file, "r", errors="ignore") as infile:
            for line in infile:
                parts = line.split()
                if not parts:
                    continue
                label = parts[0]
                if label in seen:
                    continue
                seen.add(label)
                try:
                    max_numeric = max(max_numeric, int(label))
                except ValueError:
                    labels.append(label)

        mapping = {}
        current_integer = float(max_numeric + 1)
        for label in labels:
            mapping[label] = current_integer
            current_integer += 1
        return mapping

    def get_timestamp(self):
        now = datetime.now()
        return now.strftime("%d%m%Y_%H%M%S")

    def save_raw_data(self, bed, pheno):
        np.save("snp", bed.read().val)
        np.savez_compressed("snp.npz", bed.read().val)
        np.save("pheno", pheno.read().val)

    def save_settings(self, default_path):
        config = configparser.ConfigParser()
        config["DefaultSettings"] = {
            "path": default_path,
            "algorithm": "FaST-LMM",
        }

        with open("settings.ini", "w") as configfile:
            config.write(configfile)

    def get_settings(self, setting):
        config = configparser.ConfigParser()
        config.read("settings.ini")
        return config["DefaultSettings"][setting]

    def _safe_copy(self, src_path, dst_dir, add_log):
        if not src_path:
            return False

        if os.path.exists(src_path):
            try:
                os.makedirs(dst_dir, exist_ok=True)
                dst_path = os.path.join(dst_dir, os.path.basename(src_path))
                shutil.copy(src_path, dst_path)
                add_log(f"File saved: {os.path.basename(src_path)}")
                return True
            except Exception as exc:
                add_log(f"[SAVE] Could not copy {src_path}: {exc}", error=True)

        return False

    def _make_top_snps_csv(self, gwas_result_path, out_path, add_log, top_n=100):
        try:
            if not (gwas_result_path and os.path.exists(gwas_result_path)):
                return

            df = pd.read_csv(gwas_result_path)

            if "PValue" in df.columns:
                df2 = df.dropna(subset=["PValue"]).sort_values("PValue", ascending=True).head(top_n)
            elif "SNP effect" in df.columns:
                df2 = df.dropna(subset=["SNP effect"]).sort_values("SNP effect", ascending=False).head(top_n)
            else:
                df2 = df.head(top_n)

            df2.to_csv(out_path, index=False)
            add_log(f"File saved: {os.path.basename(out_path)}")

        except Exception as exc:
            add_log(f"[TopSNPs] Failed to create top SNPs: {exc}", warn=True)

    def save_results(
        self,
        current_dir,
        save_dir,
        gwas_result_name,
        gwas_result_name_top,
        manhatten_plot_name,
        qq_plot_name,
        algorithm,
        genomic_predict_name,
        gp_plot_name,
        gp_plot_name_scatter,
        add_log,
        settings_lst,
        pheno_stats_name,
        geno_stats_name,
    ):
        def _is_writable(path: str) -> bool:
            try:
                if not path:
                    return False

                path = os.path.abspath(path)
                return os.path.isdir(path) and os.access(path, os.W_OK)
            except Exception:
                return False

        base_dir_candidates = [
            save_dir,
            current_dir,
            os.path.expanduser("~/Desktop"),
            os.path.expanduser("~"),
        ]

        base_dir = None

        for candidate in base_dir_candidates:
            if _is_writable(candidate) and os.path.abspath(candidate) != "/":
                base_dir = os.path.abspath(candidate)
                break

        if base_dir is None:
            base_dir = os.getcwd()
            add_log(
                f"[SAVE] No writable directory found, falling back to {base_dir}",
                warn=True,
            )
        elif save_dir and os.path.abspath(save_dir) != base_dir:
            add_log(
                f"[SAVE] Selected folder not writable; using {base_dir} instead.",
                warn=True,
            )

        safe_algo = str(algorithm or "Run").replace(" ", "_")
        timestamp = self.get_timestamp() + "_" + safe_algo
        dest_dir = os.path.join(base_dir, timestamp)

        try:
            os.makedirs(dest_dir, exist_ok=True)
        except Exception as exc:
            add_log(
                f"Can not create folder '{dest_dir}': {exc}",
                error=True,
            )
            return base_dir

        def _abs_or_join(path):
            if not path:
                return None

            if os.path.isabs(path):
                return path

            return os.path.join(
                current_dir,
                os.path.basename(path),
            )

        try:
            if gwas_result_name and os.path.exists(gwas_result_name):
                df = pd.read_csv(gwas_result_name)
                df.head(10000).to_csv(
                    os.path.join(dest_dir, "gwas_results_top10000.csv"),
                    index=False,
                )

        except Exception as exc:
            add_log(
                f"[SAVE] Could not create top 10000 GWAS CSV: {exc}",
                warn=True,
            )

        try:
            top_snps_path = os.path.join(
                dest_dir,
                "gwas_top_snps.csv",
            )

            self._make_top_snps_csv(
                gwas_result_name,
                top_snps_path,
                add_log,
                top_n=100,
            )

        except Exception as exc:
            add_log(
                f"[TopSNPs] Could not generate: {exc}",
                warn=True,
            )

        manh_high = _abs_or_join(
            str(manhatten_plot_name or "").replace(
                "manhatten_plot",
                "manhatten_plot_high",
            )
        )

        qq_high = _abs_or_join(
            str(qq_plot_name or "").replace(
                "qq_plot",
                "qq_plot_high",
            )
        )

        gp_scatter_high = _abs_or_join(
            str(gp_plot_name_scatter or "").replace(
                "GP_scatter_plot",
                "GP_scatter_plot_high",
            )
        )

        gp_ba_high = _abs_or_join(
            str(gp_plot_name or "").replace(
                "Bland_Altman_plot",
                "Bland_Altman_plot_high",
            )
        )

        gp_validation = _abs_or_join(
            str(genomic_predict_name or "").replace(
                ".csv",
                "_valdation.csv",
            )
        )

        src_files = [
            _abs_or_join(gwas_result_name),
            _abs_or_join(genomic_predict_name),
            _abs_or_join(manhatten_plot_name),
            _abs_or_join(qq_plot_name),
            _abs_or_join(gp_plot_name),
            _abs_or_join(gp_plot_name_scatter),
            manh_high,
            qq_high,
            gp_scatter_high,
            gp_ba_high,
            gp_validation,
            _abs_or_join(pheno_stats_name),
            _abs_or_join(geno_stats_name),
        ]

        for src in src_files:
            self._safe_copy(
                src,
                dest_dir,
                add_log,
            )

        try:
            log_path = os.path.join(
                dest_dir,
                "log.txt",
            )

            with open(
                log_path,
                "w",
                encoding="utf-8",
            ) as log_file:

                def _get(index, default=""):
                    try:
                        return settings_lst[index]
                    except Exception:
                        return default

                log_file.write(
                    "Algorithm: " + str(_get(0, "N/A"))
                )

                log_file.write(
                    "\nBed file used: " + str(_get(1, "N/A"))
                )

                log_file.write(
                    "\nPheno file used: " + str(_get(2, "N/A"))
                )

                try:
                    training_size = 100 - (
                        100 * float(_get(3, 0.3))
                    )
                except Exception:
                    training_size = "N/A"

                log_file.write(
                    "\nTraining size: " + str(training_size)
                )

                log_file.write(
                    "\nNr of trees: " + str(_get(4, "N/A"))
                )

                log_file.write(
                    "\nNr of models: " + str(_get(5, "N/A"))
                )

                log_file.write(
                    "\nMax depth: " + str(_get(6, "N/A"))
                )

        except Exception as exc:
            add_log(
                f"[SAVE] Could not write log.txt: {exc}",
                warn=True,
            )

        add_log(
            f"[INFO] Results saved in: {dest_dir}"
        )

        return dest_dir

    def merge_gp_models(self, dataframes):
        df_combined = pd.concat(dataframes)

        df_result = (
            df_combined
            .groupby(["ID1", "BED_ID2"])["Predicted_Value"]
            .mean()
            .reset_index()
        )

        df_result = pd.merge(
            dataframes[0],
            df_result,
            on="ID1",
            how="left",
        )

        df_result = df_result.drop(
            [
                "Predicted_Value_x",
                "BED_ID2_y",
                "Pheno_ID2",
            ],
            axis=1,
        )

        df_result = df_result.rename(
            columns={
                "Predicted_Value_y": "Mean_Predicted_Value",
            }
        )

        df_result["Difference"] = (
            df_result["Pheno_Value"]
            - df_result["Mean_Predicted_Value"]
        ).abs()

        df_result["Difference"] = (
            df_result["Difference"]
            .round(decimals=3)
        )

        df_result["Mean_Predicted_Value"] = (
            df_result["Mean_Predicted_Value"]
            .round(decimals=3)
        )

        return df_result

    def merge_models(self, dataframes, method):
        df_combined = pd.concat(dataframes)
        df_combined = df_combined[df_combined["PValue"] > 0]

        df_grouped = (
            df_combined
            .groupby(
                [
                    "SNP",
                    "Chr",
                    "ChrPos",
                ]
            )["PValue"]
            .agg(
                [
                    method,
                    "std",
                ]
            )
            .reset_index()
        )

        df_grouped = df_grouped.rename(
            columns={
                method: "PValue_x",
                "std": "PValue_sd",
            }
        )

        df_result = df_grouped.rename(
            columns={
                "PValue_x": "PValue",
            }
        )

        df_result["Chr"] = df_result["Chr"].astype(int)
        df_result["ChrPos"] = df_result["ChrPos"].astype(int)

        df_result = df_result.sort_values(
            by=[
                "Chr",
                "ChrPos",
            ]
        )

        return df_result

    def plink_bin(
        self,
        explicit_path: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ) -> str:
        """
        Resolve PLINK 1 through the centralized external-tool resolver.

        Resolution precedence is handled entirely by core.tools:
            explicit override/config -> PATH -> supported bundled executable.

        Invalid explicit configuration is never silently ignored.
        """

        tool_config: Optional[Mapping[str, Any]] = (
            tools
            if tools is not None
            else self._tools
        )

        if explicit_path is not None and str(explicit_path).strip():
            tool_config = {
                "plink": str(explicit_path).strip(),
            }

        try:
            return require_tool(
                "plink",
                tools=tool_config,
            )

        except ExternalToolError as exc:
            raise RuntimeError(
                f"PLINK executable could not be resolved: {exc}"
            ) from exc

    def run_plink(
        self,
        cmd: Sequence[str],
        log=print,
        *,
        plink_bin: Optional[str] = None,
        tools: Optional[Mapping[str, Any]] = None,
    ) -> subprocess.CompletedProcess:
        """
        Execute a PLINK command using the centralized resolver/environment.

        If cmd begins with ``plink`` or ``plink1``, that token is replaced
        with the centrally resolved executable. If cmd contains only PLINK
        arguments, the resolved executable is prepended.
        """

        command = [
            str(value)
            for value in cmd
        ]

        if not command:
            raise ValueError(
                "PLINK command cannot be empty."
            )

        resolved_plink = self.plink_bin(
            explicit_path=plink_bin,
            tools=tools,
        )

        first = os.path.basename(command[0]).lower()

        if first in {
            "plink",
            "plink.exe",
            "plink1",
            "plink1.exe",
        }:
            command[0] = resolved_plink

        elif command[0].startswith("-"):
            command.insert(
                0,
                resolved_plink,
            )

        else:
            supplied_executable = os.path.expanduser(
                command[0]
            )

            try:
                same_executable = (
                    os.path.realpath(supplied_executable)
                    == os.path.realpath(resolved_plink)
                )
            except Exception:
                same_executable = False

            if not same_executable:
                raise RuntimeError(
                    "run_plink received an unexpected executable as the "
                    f"first command element: {command[0]}"
                )

            command[0] = resolved_plink

        log(
            " ".join(command)
        )

        try:
            proc = subprocess.run(
                command,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                env=get_tool_environment(resolved_plink),
                check=False,
                shell=False,
            )

        except OSError as exc:
            raise RuntimeError(
                f"PLINK could not be executed: {exc}"
            ) from exc

        if proc.stdout:
            for line in proc.stdout.strip().splitlines():
                log(line)

        if proc.stderr:
            for line in proc.stderr.strip().splitlines():
                log(line)

        if proc.returncode != 0:
            raise RuntimeError(
                "PLINK failed with exit code "
                f"{proc.returncode}."
            )

        return proc


__all__ = [
    "HELPERS",
]