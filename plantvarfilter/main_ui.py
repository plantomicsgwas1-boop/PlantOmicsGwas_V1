# main_ui.py
from __future__ import annotations

import os
import queue
import subprocess
import threading
import time
import traceback
from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Sequence

import dearpygui.dearpygui as dpg

try:
    from dearpygui_ext import logger  # type: ignore
except Exception:
    logger = None

from .annotation_utils import Annotator
from .batch_gwas import run_batch_gwas_for_all_traits
from .bcftools_utils import BCFtools, BCFtoolsError
from .core.tools import ExternalToolError, get_tool_environment, get_tool_version, require_tool, resolve_tool
from .genomic_prediction_pipeline import GenomicPrediction
from .gwas_pipeline import GWAS
from .helpers import HELPERS
from .pipeline_plots import Plot
from .samtools_utils import Samtools, SamtoolsError
from .vcf_quality import VCFQualityChecker
from .ui.ui_pages import build_pages
from .ui.ui_theme import (
    apply_theme,
    build_component_themes,
    build_dark_theme,
    build_light_theme,
    get_primary_button_theme_tag,
    set_accent_color,
    set_font_scale,
    setup_app_chrome,
)

try:
    from .variant_caller_utils import VariantCaller, VariantCallerError
except Exception:
    VariantCaller = None
    VariantCallerError = None


class GWASApp:
    """DearPyGui controller. Scientific work is delegated to package modules."""

    NAV_ITEMS = [
        ("ref_manager", "Reference Manager"),
        ("pangenome", "Pangenome Builder"),
        ("pangwas", "panGWAS"),
        ("fastq_qc", "FASTQ QC"),
        ("alignment", "Alignment"),
        ("pre_sam", "Preprocess (samtools)"),
        ("vc", "Variant Calling (BAM/VCF)"),
        ("pre_bcf", "Preprocess (bcftools)"),
        ("check_vcf", "Check VCF File"),
        ("plink", "Convert to PLINK"),
        ("ld", "LD Analysis"),
        ("gwas", "GWAS Analysis"),
        ("pca", "PCA / Kinship"),
        ("gp", "Genomic Prediction"),
        ("batch", "Batch GWAS"),
        ("settings", "Settings"),
    ]

    WIDGET_ATTRS = (
        "sam_threads",
        "sam_remove_dups",
        "sam_compute_stats",
        "sam_out_prefix",
        "vc_threads",
        "vc_ploidy",
        "vc_min_bq",
        "vc_min_mq",
        "vc_out_prefix",
        "vc_split_after",
        "bcf_split",
        "bcf_left",
        "bcf_sort",
        "bcf_setid",
        "bcf_compr",
        "bcf_index",
        "bcf_rmflt",
        "bcf_filter_expr",
        "bcf_out_prefix",
        "bcf_filltags",
        "bcf_make_snps",
        "bcf_make_svs",
        "deep_scan",
        "gwas_combo",
        "gwas_gp",
        "nr_jobs",
        "gb_goal",
        "plot_stats",
        "snp_limit",
        "train_size_set",
        "estim_set",
        "max_dep_set",
        "model_nr",
        "aggregation_method",
        "annotate_enable",
        "annotate_window_kb",
        "region_chr",
        "region_start",
        "region_end",
        "ld_window_kb",
        "ld_window_snp",
        "ld_max_kb",
        "ld_min_r2",
        "ld_region",
        "ld_do_decay",
        "ld_do_heatmap",
        "ld_do_div",
        "pca_npcs",
        "pca_kinship",
        "pca_out_prefix",
        "batch_algo",
        "large_enable",
        "large_chunk_lines",
        "large_max_workers",
        "large_merge_strategy",
        "large_resume",
        "large_temp_dir",
    )

    def __init__(self, tools: Optional[Mapping[str, Any]] = None):
        self._tools = tools
        self._workspace_dir = os.getcwd()
        self.default_path = self._compute_default_path()
        self.night_mode = True
        self._wm_alpha = 48
        self._wm_scale = 0.35
        self._gui_ready = False

        self._ui_events = queue.Queue()
        self._active_tasks: Dict[str, threading.Thread] = {}
        self._task_lock = threading.Lock()

        self._inputs = []
        self._primary_buttons = []
        self._secondary_buttons = []
        self._file_dialogs = []

        self._nav_buttons = {}
        self._pages = {}
        self._active_key = None

        self._results_body = None
        self.logz = None
        self._log_fallback_tag = None

        self.gwas = GWAS(tools=tools)
        self.helper = HELPERS(tools=tools)
        self.genomic_predict_class = GenomicPrediction()
        self.plot_class = Plot()
        self.vcf_qc_checker = VCFQualityChecker(
            max_sites_scan=200_000,
            min_sites_required=200,
        )

        # External-tool wrappers are deliberately lazy.
        self._bcft: Optional[BCFtools] = None
        self._sam: Optional[Samtools] = None
        self._vcaller = None

        self.vcf_app_data = None
        self.vcf2_app_data = None
        self.variants_app_data = None
        self.bed_app_data = None
        self.pheno_app_data = None
        self.cov_app_data = None
        self.blacklist_app_data = None
        self.fasta_app_data = None
        self.bam_app_data = None
        self.bam_vc_app_data = None
        self.bamlist_app_data = None
        self.kinship_app_data = None
        self.gtf_app_data = None
        self.results_directory = None

        for attr in self.WIDGET_ATTRS:
            setattr(self, attr, None)

        self._chrom_mapping_last = None
        self.bcf_out_last = None
        self.sam_out_last = None
        self.vc_out_last = None
        self.kinship_path_last = None

        self._pan_last_gfa = None
        self._pan_last_vg = None
        self._pangwas_algo_map = {}

        self._ref_info = {
            "fasta": None,
            "out_dir": None,
            "prefix": None,
            "type": None,
        }

        self._nav_items = list(self.NAV_ITEMS)
        self._rebind_output_paths()

    @property
    def workspace_dir(self) -> str:
        return self._workspace_dir

    # ------------------------------------------------------------------
    # External tools / backend services
    # ------------------------------------------------------------------

    def _required_tool(self, name: str) -> str:
        try:
            return require_tool(name, tools=self._tools)
        except ExternalToolError as exc:
            raise RuntimeError(str(exc)) from exc

    def _optional_tool(self, name: str) -> Optional[str]:
        try:
            return resolve_tool(name, tools=self._tools)
        except ExternalToolError as exc:
            self.add_log(
                f"[{name}] Tool configuration error: {exc}",
                error=True,
            )
            return None

    def _get_bcftools(self) -> BCFtools:
        if self._bcft is None:
            self._bcft = BCFtools(tools=self._tools)
        return self._bcft

    def _get_samtools(self) -> Samtools:
        if self._sam is None:
            self._sam = Samtools(tools=self._tools)
        return self._sam

    def _get_variant_caller(self):
        if VariantCaller is None:
            raise RuntimeError(
                "Variant calling module is unavailable."
            )

        if self._vcaller is None:
            self._vcaller = VariantCaller(tools=self._tools)

        return self._vcaller

    @staticmethod
    def _require_pysnptools():
        try:
            from pysnptools.snpreader import Bed, Pheno  # type: ignore
            import pysnptools.util as pstutil  # type: ignore
        except Exception as exc:
            raise RuntimeError(
                "This feature requires the optional "
                "'pysnptools' dependency."
            ) from exc

        return Bed, Pheno, pstutil

    def _run_cmd(
        self,
        cmd: Sequence[str],
        stdout_path: Optional[str] = None,
    ) -> int:
        command = [str(value) for value in cmd]

        if not command:
            raise RuntimeError(
                "External command cannot be empty."
            )

        if not os.path.isabs(command[0]) and os.sep not in command[0]:
            command[0] = self._required_tool(command[0])

        self.add_log("$ " + " ".join(command))

        kwargs = {
            "text": True,
            "encoding": "utf-8",
            "errors": "replace",
            "env": get_tool_environment(command[0]),
            "check": False,
            "shell": False,
        }

        try:
            if stdout_path:
                Path(stdout_path).parent.mkdir(
                    parents=True,
                    exist_ok=True,
                )

                with open(
                    stdout_path,
                    "w",
                    encoding="utf-8",
                ) as handle:
                    proc = subprocess.run(
                        command,
                        stdout=handle,
                        stderr=subprocess.PIPE,
                        **kwargs,
                    )
            else:
                proc = subprocess.run(
                    command,
                    capture_output=True,
                    **kwargs,
                )

        except OSError as exc:
            raise RuntimeError(
                f"Could not execute {' '.join(command)}: {exc}"
            ) from exc

        if not stdout_path and proc.stdout:
            for line in proc.stdout.splitlines():
                self.add_log(line)

        if proc.stderr:
            for line in proc.stderr.splitlines():
                self.add_log(line, warn=True)

        if proc.returncode != 0:
            raise RuntimeError(
                f"Command failed ({proc.returncode}): "
                f"{' '.join(command)}"
            )

        return proc.returncode

    def use_reference(
        self,
        reference_path: str,
        reference_type: str = "fasta",
    ) -> None:
        path = str(
            Path(reference_path)
            .expanduser()
            .resolve()
        )

        if not os.path.exists(path):
            raise FileNotFoundError(path)

        self._ref_info = {
            "fasta": (
                path
                if reference_type.lower() in {"fasta", "fa", "fna"}
                else None
            ),
            "out_dir": os.path.dirname(path),
            "prefix": path,
            "type": reference_type,
        }

        self.add_log(
            f"[REF] Active reference set: "
            f"{path} ({reference_type})"
        )

    # ------------------------------------------------------------------
    # Workspace / paths / selections
    # ------------------------------------------------------------------

    def _compute_default_path(self) -> str:
        env = os.environ.get("PVF_START_DIR")

        if env and os.path.exists(env):
            return env

        workspace = (
            getattr(self, "_workspace_dir", "")
            or os.getcwd()
        )

        if workspace and os.path.exists(workspace):
            return workspace

        home = os.path.expanduser("~")
        desktop = os.path.join(home, "Desktop")

        return (
            desktop
            if os.path.exists(desktop)
            else home
        )

    def _rebind_output_paths(self):
        def join(name: str) -> str:
            return os.path.join(
                self._workspace_dir,
                name,
            )

        self.gwas_result_name = join(
            "gwas_results.csv"
        )
        self.gwas_result_name_top = join(
            "gwas_results_top10000.csv"
        )
        self.genomic_predict_name = join(
            "genomic_prediction_results.csv"
        )
        self.manhatten_plot_name = join(
            "manhatten_plot.png"
        )
        self.qq_plot_name = join(
            "qq_plot.png"
        )
        self.gp_plot_name = join(
            "Bland_Altman_plot.png"
        )
        self.gp_plot_name_scatter = join(
            "GP_scatter_plot.png"
        )
        self.pheno_stats_name = join(
            "pheno_statistics.pdf"
        )
        self.geno_stats_name = join(
            "geno_statistics.pdf"
        )
        self.gwas_top_snps_name = join(
            "gwas_top_snps.csv"
        )

    def _refresh_dialog_default_paths(self):
        self.default_path = (
            self._compute_default_path()
        )

        for tag in self._file_dialogs:
            if dpg.does_item_exist(tag):
                dpg.configure_item(
                    tag,
                    default_path=self.default_path,
                )

    def _set_workspace_dir(
        self,
        directory: str,
    ):
        try:
            directory = directory or os.getcwd()

            os.makedirs(
                directory,
                exist_ok=True,
            )

            self._workspace_dir = (
                os.path.abspath(directory)
            )

            self._rebind_output_paths()
            self._refresh_dialog_default_paths()

            if self._gui_ready:
                self.add_log(
                    f"[WS] Workspace set to: "
                    f"{self._workspace_dir}"
                )

        except Exception as exc:
            if self._gui_ready:
                self.add_log(
                    f"[WS] Failed to set workspace: "
                    f"{exc}",
                    warn=True,
                )

    @staticmethod
    def get_selection_path(app_data):
        if not app_data:
            return None, None

        current = (
            app_data.get("current_path")
            or ""
        ) + "/"

        selections = (
            app_data.get("selections")
            or {}
        )

        file_path = next(
            iter(selections.values()),
            None,
        )

        return file_path, current

    def _get_appdata_path_safe(
        self,
        app_data,
    ):
        try:
            return self.get_selection_path(
                app_data
            )[0]
        except Exception:
            return None

    @staticmethod
    def _fmt_name(
        path: str,
    ) -> str:
        try:
            return (
                os.path.basename(path)
                or path
            )
        except Exception:
            return str(path)

    def _set_text(
        self,
        tag: str,
        value: str,
    ):
        if dpg.does_item_exist(tag):
            dpg.set_value(tag, value)

    def _set_virtual_selection(
        self,
        attr_name: str,
        file_path: str,
    ):
        setattr(
            self,
            attr_name,
            {
                "current_path": (
                    os.path.dirname(file_path)
                    + "/"
                ),
                "selections": {
                    "file": file_path
                },
            },
        )

    # ------------------------------------------------------------------
    # Logging
    # ------------------------------------------------------------------

    def ensure_log_window(
        self,
        show: bool = True,
    ):
        if not dpg.does_item_exist(
            "LogWindow"
        ):
            with dpg.window(
                label="Log",
                tag="LogWindow",
                width=700,
                height=420,
                pos=(80, 80),
            ):
                if logger:
                    self.logz = logger.mvLogger(
                        parent="LogWindow"
                    )
                else:
                    self._log_fallback_tag = (
                        dpg.add_input_text(
                            multiline=True,
                            readonly=True,
                            width=-1,
                            height=-1,
                            tag="log_fallback_win",
                        )
                    )

        if show:
            dpg.show_item("LogWindow")

    def add_log(
        self,
        message,
        warn=False,
        error=False,
    ):
        try:
            if not dpg.does_item_exist(
                "LogWindow"
            ):
                self.ensure_log_window(
                    show=False
                )
        except Exception:
            print(message)
            return

        if self.logz:
            if error:
                self.logz.log_error(message)
            elif warn:
                self.logz.log_warning(message)
            else:
                self.logz.log_info(message)

            return

        prefix = (
            "[ERROR]"
            if error
            else "[WARN]"
            if warn
            else "[INFO]"
        )

        if (
            self._log_fallback_tag
            and dpg.does_item_exist(
                self._log_fallback_tag
            )
        ):
            old = (
                dpg.get_value(
                    self._log_fallback_tag
                )
                or ""
            )

            dpg.set_value(
                self._log_fallback_tag,
                old
                + f"{prefix} {message}\n",
            )
        else:
            print(prefix, message)

    # ------------------------------------------------------------------
    # Generic result rendering
    # ------------------------------------------------------------------

    def ensure_results_window(
        self,
        show=True,
        title="Results",
    ):
        if not dpg.does_item_exist(
            "ResultsWindow"
        ):
            with dpg.window(
                label=title,
                tag="ResultsWindow",
                width=1100,
                height=700,
                pos=(300, 120),
            ):
                self._results_body = (
                    dpg.add_child_window(
                        tag="results_body",
                        autosize_x=True,
                        autosize_y=True,
                        border=False,
                    )
                )
        else:
            dpg.configure_item(
                "ResultsWindow",
                label=title,
            )
            self._results_body = (
                "results_body"
            )

        if show:
            dpg.show_item(
                "ResultsWindow"
            )

    def results_clear(
        self,
        title="Results",
        show=True,
    ):
        self.ensure_results_window(
            show=show,
            title=title,
        )

        if (
            self._results_body
            and dpg.does_item_exist(
                self._results_body
            )
        ):
            dpg.delete_item(
                self._results_body,
                children_only=True,
            )

    def results_add_text(
        self,
        text: str,
    ):
        if (
            self._results_body
            and dpg.does_item_exist(
                self._results_body
            )
        ):
            dpg.add_text(
                text,
                parent=self._results_body,
            )

    def results_add_export_button(self):
        if (
            self._results_body
            and dpg.does_item_exist(
                self._results_body
            )
        ):
            dpg.add_button(
                label="Export Results",
                parent=self._results_body,
                callback=lambda:
                dpg.show_item(
                    "select_directory"
                ),
            )

    def _render_dataframe(
        self,
        df,
        parent,
        max_rows=500,
        tag=None,
    ):
        kwargs = {
            "parent": parent,
            "row_background": True,
            "borders_innerH": True,
            "borders_outerH": True,
            "borders_innerV": True,
            "borders_outerV": True,
            "resizable": True,
            "sortable": True,
        }

        if tag:
            kwargs["tag"] = tag

        with dpg.table(**kwargs):
            for col in df.columns:
                dpg.add_table_column(
                    label=str(col)
                )

            for _, row in df.head(
                max_rows
            ).iterrows():
                with dpg.table_row():
                    for value in row:
                        if isinstance(
                            value,
                            float,
                        ):
                            dpg.add_text(
                                f"{value:.6g}"
                            )
                        else:
                            dpg.add_text(
                                str(value)
                            )

    def results_add_dataframe_table(
        self,
        df,
        title="",
        max_rows=500,
    ):
        if (
            not self._results_body
            or not dpg.does_item_exist(
                self._results_body
            )
        ):
            self.ensure_results_window(
                True,
                "Results",
            )

        if title:
            dpg.add_text(
                title,
                parent=self._results_body,
            )

        self._render_dataframe(
            df,
            self._results_body,
            max_rows=max_rows,
        )

    def results_add_csv(
        self,
        csv_path: str,
        title="",
        max_rows=500,
    ):
        try:
            import pandas as pd

            df = pd.read_csv(csv_path)

            self.results_add_dataframe_table(
                df,
                title
                or os.path.basename(
                    csv_path
                ),
                max_rows,
            )

            self.results_add_text(
                f"File: {csv_path}"
            )

        except Exception as exc:
            self.add_log(
                f"[RESULTS] Failed to "
                f"render CSV: {exc}",
                warn=True,
            )

    def _safe_load_image(
        self,
        path,
        texture_tag,
    ):
        try:
            if (
                not path
                or not os.path.exists(path)
            ):
                return None

            width, height, _, data = (
                dpg.load_image(path)
            )

            if not dpg.does_item_exist(
                texture_tag
            ):
                with dpg.texture_registry(
                    show=False
                ):
                    dpg.add_static_texture(
                        width=width,
                        height=height,
                        default_value=data,
                        tag=texture_tag,
                    )

            return width, height

        except Exception as exc:
            if self._gui_ready:
                self.add_log(
                    f"[IMG] Failed to load "
                    f"{path}: {exc}",
                    warn=True,
                )

            return None

    def results_add_image(
        self,
        img_path: str,
        label="",
        max_width=1100,
    ):
        tag = f"img_{time.time_ns()}"

        dims = self._safe_load_image(
            img_path,
            tag,
        )

        if not dims:
            return

        width, height = dims

        if label:
            dpg.add_text(
                label,
                parent=self._results_body,
            )

        draw_width = min(
            max_width,
            width,
        )

        dpg.add_image(
            tag,
            parent=self._results_body,
            width=draw_width,
            height=int(
                height
                * draw_width
                / width
            ),
        )

        dpg.add_text(
            f"File: {img_path}",
            parent=self._results_body,
        )

    # ------------------------------------------------------------------
    # UI thread bridge
    # ------------------------------------------------------------------

    def ui_emit(
        self,
        fn,
        *args,
        **kwargs,
    ):
        self._ui_events.put(
            (
                fn,
                args,
                kwargs,
            )
        )

    def _ui_poll(self):
        for _ in range(500):
            try:
                fn, args, kwargs = (
                    self._ui_events
                    .get_nowait()
                )
            except queue.Empty:
                break

            try:
                fn(*args, **kwargs)
            except Exception:
                traceback.print_exc()

    def run_task(
        self,
        key: str,
        target,
        on_done=None,
        on_error=None,
    ):
        with self._task_lock:
            current = (
                self._active_tasks
                .get(key)
            )

            if (
                current
                and current.is_alive()
            ):
                self.ui_emit(
                    self.add_log,
                    f"[TASK:{key}] "
                    f"already running",
                    True,
                    False,
                )
                return

        def runner():
            try:
                result = target()

            except Exception as exc:
                if on_error:
                    self.ui_emit(
                        on_error,
                        exc,
                    )
                else:
                    self.ui_emit(
                        self.add_log,
                        f"[TASK:{key}] {exc}",
                        False,
                        True,
                    )

            else:
                if on_done:
                    self.ui_emit(
                        on_done,
                        result,
                    )

            finally:
                with self._task_lock:
                    self._active_tasks.pop(
                        key,
                        None,
                    )

        thread = threading.Thread(
            target=runner,
            daemon=True,
            name=f"task:{key}",
        )

        with self._task_lock:
            self._active_tasks[key] = thread

        thread.start()

    # ------------------------------------------------------------------
    # GUI shell
    # ------------------------------------------------------------------

    def _build_file_dialogs(self):
        specs = {
            "file_dialog_vcf": [
                ".vcf",
                ".gz",
            ],
            "file_dialog_vcf2": [
                ".vcf",
                ".gz",
            ],
            "file_dialog_variants": [
                ".txt",
                ".csv",
            ],
            "file_dialog_pheno": [
                ".txt",
                ".csv",
            ],
            "file_dialog_cov": [
                ".txt",
                ".csv",
            ],
            "file_dialog_bed": [
                ".bed",
            ],
            "file_dialog_blacklist": [
                ".bed",
            ],
            "file_dialog_fasta": [
                ".fa",
                ".fasta",
                ".gz",
            ],
            "file_dialog_bam": [
                ".sam",
                ".bam",
            ],
            "file_dialog_bam_vc": [
                ".bam",
            ],
            "file_dialog_bamlist": [
                ".list",
                ".txt",
            ],
            "file_dialog_kinship": [
                ".npy",
                ".csv",
                ".tsv",
                ".txt",
                ".mtx",
            ],
            "file_dialog_gtf": [
                ".gtf",
                ".gff",
                ".gff3",
                ".gz",
            ],
        }

        for tag, extensions in specs.items():
            with dpg.file_dialog(
                show=False,
                callback=None,
                file_count=1,
                tag=tag,
                width=980,
                height=600,
                default_path=self.default_path,
                modal=True,
            ):
                for extension in extensions:
                    dpg.add_file_extension(
                        extension
                    )

                dpg.add_file_extension(".*")

            self._file_dialogs.append(tag)

        with dpg.file_dialog(
            directory_selector=True,
            show=False,
            callback=None,
            tag="select_directory",
            width=980,
            height=600,
            default_path=self.default_path,
            modal=True,
        ):
            pass

        self._file_dialogs.append(
            "select_directory"
        )

    def _build_header(
        self,
        parent,
        big=False,
    ):
        with dpg.group(
            parent=parent,
            horizontal=True,
        ):
            dpg.add_text(
                "PlantOmicsGwas"
            )

            if big:
                dpg.add_text(
                    "Variant Filtering Engine"
                )

    def setup_gui(self):
        setup_app_chrome(
            base_size=20
        )

        build_dark_theme()
        build_light_theme()
        build_component_themes()

        apply_theme(dark=True)

        self._build_file_dialogs()

        with dpg.window(
            label="Workspace",
            tag="WorkspaceWindow",
            width=1600,
            height=1000,
            pos=(10, 10),
        ):
            with dpg.group(
                horizontal=True,
                horizontal_spacing=12,
            ):
                with dpg.child_window(
                    tag="Sidebar",
                    width=240,
                    border=True,
                ):
                    self._build_header(
                        "Sidebar"
                    )

                    dpg.add_separator()

                    for (
                        key,
                        label,
                    ) in self._nav_items:
                        button = dpg.add_button(
                            label=label,
                            width=-1,
                            height=36,
                            callback=self._nav_click,
                            user_data=key,
                        )

                        self._nav_buttons[
                            key
                        ] = button

                        dpg.add_spacer(
                            height=4
                        )

                    dpg.add_separator()

                    dpg.add_button(
                        label="Open Log Window",
                        width=-1,
                        callback=lambda:
                        self.ensure_log_window(
                            True
                        ),
                    )

                    dpg.add_button(
                        label="Open Results Window",
                        width=-1,
                        callback=lambda:
                        self.ensure_results_window(
                            True
                        ),
                    )

                with dpg.child_window(
                    tag="content_area",
                    width=-1,
                    border=True,
                ):
                    self._build_header(
                        "content_area",
                        big=True,
                    )

                    dpg.add_separator()

                    pages = build_pages(
                        self,
                        parent="content_area",
                    )

                    if pages:
                        self._pages.update(
                            pages
                        )

        callbacks = {
            "file_dialog_vcf":
                self.callback_vcf,
            "file_dialog_vcf2":
                self.callback_vcf2,
            "file_dialog_variants":
                self.callback_variants,
            "file_dialog_pheno":
                self.callback_pheno,
            "file_dialog_cov":
                self.callback_cov,
            "file_dialog_bed":
                self.callback_bed,
            "file_dialog_blacklist":
                self.callback_blacklist,
            "file_dialog_fasta":
                self.callback_fasta,
            "file_dialog_bam":
                self.callback_bam,
            "file_dialog_bam_vc":
                self.callback_bam_vc,
            "file_dialog_bamlist":
                self.callback_bamlist_vc,
            "file_dialog_kinship":
                self.callback_kinship,
            "file_dialog_gtf":
                self.callback_gtf,
            "select_directory":
                self.callback_save_results,
        }

        for (
            tag,
            callback,
        ) in callbacks.items():
            if dpg.does_item_exist(tag):
                dpg.set_item_callback(
                    tag,
                    callback,
                )

        if dpg.does_item_exist(
            "settings_dark_toggle"
        ):
            dpg.set_item_callback(
                "settings_dark_toggle",
                self.toggle_theme,
            )

        if dpg.does_item_exist(
            "settings_font_scale"
        ):
            dpg.set_item_callback(
                "settings_font_scale",
                self._on_font_scale_change,
            )

        if dpg.does_item_exist(
            "settings_accent_combo"
        ):
            dpg.set_item_callback(
                "settings_accent_combo",
                self._on_accent_change,
            )

        self.ensure_log_window(False)
        self.ensure_results_window(False)

        self.show_page("ref_manager")
        self.apply_component_themes()
        self._check_cli_versions()

        self._gui_ready = True

    def run(self):
        dpg.create_context()

        try:
            self.setup_gui()

            kwargs = {
                "title": "PlantOmicsGWAS",
                "width": 1400,
                "height": 900,
                "resizable": True,
            }

            icon = (
                Path(__file__)
                .resolve()
                .parent
                / "assets"
                / "app_icon.png"
            )

            if icon.exists():
                kwargs.update(
                    small_icon=str(icon),
                    large_icon=str(icon),
                )

            dpg.create_viewport(
                **kwargs
            )

            dpg.setup_dearpygui()
            dpg.show_viewport()

            while (
                dpg.is_dearpygui_running()
            ):
                self._ui_poll()

                dpg.render_dearpygui_frame()

        finally:
            dpg.destroy_context()

    def _nav_click(
        self,
        sender,
        app_data,
        user_data,
    ):
        self.show_page(user_data)

    def show_page(
        self,
        key: str,
    ):
        if key not in self._pages:
            self.add_log(
                f"[NAV] Page not found: {key}",
                error=True,
            )
            return

        for (
            page_key,
            tag,
        ) in self._pages.items():
            if dpg.does_item_exist(tag):
                dpg.configure_item(
                    tag,
                    show=(
                        page_key == key
                    ),
                )

        self._active_key = key
        self.apply_component_themes()

    def _bind_nav_button_theme(
        self,
        btn,
        active,
    ):
        try:
            dpg.bind_item_theme(
                btn,
                (
                    get_primary_button_theme_tag()
                    if active
                    else "theme_button_secondary"
                ),
            )
        except Exception:
            pass

    def apply_component_themes(self):
        apply_theme(
            dark=self.night_mode
        )

        for btn in self._primary_buttons:
            if dpg.does_item_exist(btn):
                dpg.bind_item_theme(
                    btn,
                    get_primary_button_theme_tag(),
                )

        for btn in self._secondary_buttons:
            if dpg.does_item_exist(btn):
                dpg.bind_item_theme(
                    btn,
                    "theme_button_secondary",
                )

        for item in self._inputs:
            if dpg.does_item_exist(item):
                dpg.bind_item_theme(
                    item,
                    "theme_input",
                )

        for (
            key,
            btn,
        ) in self._nav_buttons.items():
            self._bind_nav_button_theme(
                btn,
                key == self._active_key,
            )

    def toggle_theme(
        self,
        sender,
        app_data,
    ):
        self.night_mode = bool(
            app_data
        )

        self.apply_component_themes()

    def _on_font_scale_change(
        self,
        sender,
        value,
    ):
        try:
            set_font_scale(
                float(value)
            )
        except Exception:
            set_font_scale(1.0)

    def _on_accent_change(
        self,
        sender,
        value,
    ):
        presets = {
            "Evergreen (Green)": (
                (46, 125, 50),
                (67, 160, 71),
                (27, 94, 32),
            ),
            "Teal": (
                (0, 121, 107),
                (0, 150, 136),
                (0, 105, 97),
            ),
            "Blue": (
                (33, 105, 170),
                (54, 134, 204),
                (22, 78, 140),
            ),
            "Amber": (
                (221, 140, 20),
                (240, 170, 40),
                (190, 120, 10),
            ),
            "Purple": (
                (121, 82, 179),
                (150, 110, 210),
                (98, 60, 160),
            ),
        }

        set_accent_color(
            *presets.get(
                value,
                presets["Evergreen (Green)"],
            )
        )

        self.apply_component_themes()

    def _check_cli_versions(self):
        for name in (
            "samtools",
            "bcftools",
            "bgzip",
            "tabix",
            "plink",
            "plink2",
        ):
            try:
                path = resolve_tool(
                    name,
                    tools=self._tools,
                )

                if not path:
                    self.add_log(
                        f"{name}: not available",
                        warn=True,
                    )
                    continue

                version = get_tool_version(
                    name,
                    tools={
                        name: path
                    },
                )

                self.add_log(
                    f"{name}: "
                    f"{version or path}"
                )

            except Exception as exc:
                self.add_log(
                    f"{name}: {exc}",
                    warn=True,
                )

    # ------------------------------------------------------------------
    # File-selection callbacks
    # ------------------------------------------------------------------

    def _store_selection(
        self,
        attr,
        app_data,
        labels=(),
        workspace=False,
    ):
        setattr(
            self,
            attr,
            app_data,
        )

        path, _ = (
            self.get_selection_path(
                app_data
            )
        )

        if not path:
            return None

        if workspace:
            self._set_workspace_dir(
                os.path.dirname(path)
            )

        for tag in labels:
            self._set_text(
                tag,
                self._fmt_name(path),
            )

        return path

    def callback_vcf(
        self,
        s,
        app_data,
    ):
        path = self._store_selection(
            "vcf_app_data",
            app_data,
            (
                "qc_vcf_path_lbl",
                "conv_vcf_path_lbl",
                "bcf_vcf_path_lbl",
            ),
            True,
        )

        if path:
            self._set_text(
                "pangwas_vcf_path_lbl",
                path,
            )

    def callback_vcf2(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "vcf2_app_data",
            app_data,
            ("qc_vcf2_path_lbl",),
            True,
        )

    def callback_bed(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "bed_app_data",
            app_data,
            (
                "gwas_bed_path_lbl",
                "gp_bed_path_lbl",
                "ld_bed_path_lbl",
                "pca_bed_path_lbl",
            ),
            True,
        )

    def callback_variants(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "variants_app_data",
            app_data,
            ("ids_path_lbl",),
        )

    def callback_pheno(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "pheno_app_data",
            app_data,
            (
                "gwas_pheno_path_lbl",
                "gp_pheno_path_lbl",
            ),
        )

    def callback_cov(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "cov_app_data",
            app_data,
            ("gwas_cov_path_lbl",),
        )

    def callback_gtf(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "gtf_app_data",
            app_data,
            ("gwas_gtf_path_lbl",),
            True,
        )

    def callback_blacklist(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "blacklist_app_data",
            app_data,
            (
                "qc_bl_path_lbl",
                "bcf_regions_path_lbl",
                "vc_regions_path_lbl",
            ),
        )

    def callback_fasta(
        self,
        s,
        app_data,
    ):
        path = self._store_selection(
            "fasta_app_data",
            app_data,
            (
                "bcf_ref_path_lbl",
                "vc_ref_path_lbl",
            ),
        )

        if (
            path
            and dpg.does_item_exist(
                "ref_fasta_path_inp"
            )
        ):
            dpg.set_value(
                "ref_fasta_path_inp",
                path,
            )

    def callback_bam(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "bam_app_data",
            app_data,
            ("sam_bam_path_lbl",),
            True,
        )

    def callback_bam_vc(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "bam_vc_app_data",
            app_data,
            ("vc_bam_path_lbl",),
            True,
        )

    def callback_bamlist_vc(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "bamlist_app_data",
            app_data,
            ("vc_bamlist_path_lbl",),
            True,
        )

    def callback_kinship(
        self,
        s,
        app_data,
    ):
        self._store_selection(
            "kinship_app_data",
            app_data,
            ("gwas_kinship_path_lbl",),
            True,
        )

    def callback_save_results(
        self,
        s,
        app_data,
    ):
        selected, current = (
            self.get_selection_path(
                app_data
            )
        )

        base = (
            selected
            or current
            or self._workspace_dir
        )

        if not base:
            return

        if not os.path.isdir(base):
            base = os.path.dirname(base)

        saved = self.helper.save_results(
            current_dir=self._workspace_dir,
            save_dir=os.path.abspath(base),
            gwas_result_name=self.gwas_result_name,
            gwas_result_name_top=self.gwas_result_name_top,
            manhatten_plot_name=self.manhatten_plot_name,
            qq_plot_name=self.qq_plot_name,
            algorithm=getattr(
                self,
                "algorithm",
                "Unknown",
            ),
            genomic_predict_name=self.genomic_predict_name,
            gp_plot_name=self.gp_plot_name,
            gp_plot_name_scatter=self.gp_plot_name_scatter,
            add_log=self.add_log,
            settings_lst=getattr(
                self,
                "settings_lst",
                [],
            ),
            pheno_stats_name=self.pheno_stats_name,
            geno_stats_name=self.geno_stats_name,
        )

        self.add_log(
            f"Results saved in: {saved}"
        )

    def cancel_callback_directory(
        self,
        s,
        app_data,
    ):
        self.add_log(
            "Process canceled"
        )

    # ------------------------------------------------------------------
    # Samtools preprocessing
    # ------------------------------------------------------------------

    def run_samtools_preprocess(
        self,
        s=None,
        data=None,
    ):
        source = (
            self._get_appdata_path_safe(
                self.bam_app_data
            )
        )

        if (
            not source
            or not os.path.exists(source)
        ):
            self.add_log(
                "Select a SAM/BAM file first.",
                error=True,
            )
            return

        self._set_workspace_dir(
            os.path.dirname(source)
        )

        temp_bam = None

        try:
            threads = max(
                1,
                int(
                    dpg.get_value(
                        self.sam_threads
                    )
                ),
            )

            remove_dups = bool(
                dpg.get_value(
                    self.sam_remove_dups
                )
            )

            compute_stats = bool(
                dpg.get_value(
                    self.sam_compute_stats
                )
            )

            out_prefix = (
                dpg.get_value(
                    self.sam_out_prefix
                )
                or ""
            ).strip() or None

            input_bam = source

            if source.lower().endswith(
                ".sam"
            ):
                temp_bam = os.path.join(
                    self._workspace_dir,
                    Path(source).stem
                    + ".unsorted.bam",
                )

                self._run_cmd(
                    [
                        "samtools",
                        "view",
                        "-@",
                        str(threads),
                        "-bS",
                        source,
                        "-o",
                        temp_bam,
                    ]
                )

                input_bam = temp_bam

            outputs = (
                self._get_samtools()
                .preprocess(
                    input_bam,
                    out_prefix=out_prefix,
                    threads=threads,
                    remove_dups=remove_dups,
                    compute_stats=compute_stats,
                    log=self.add_log,
                    keep_temps=False,
                )
            )

            self.sam_out_last = (
                outputs.final_bam
            )

            self.add_log(
                "samtools preprocess: "
                f"Done. Final BAM: "
                f"{outputs.final_bam}"
            )

        except Exception as exc:
            self.add_log(
                f"samtools preprocess failed: "
                f"{exc}",
                error=True,
            )

        finally:
            if (
                temp_bam
                and os.path.exists(temp_bam)
            ):
                try:
                    os.remove(temp_bam)
                except OSError:
                    pass

    # ------------------------------------------------------------------
    # Variant calling
    # ------------------------------------------------------------------

    def run_variant_calling(
        self,
        s=None,
        data=None,
    ):
        bamlist = (
            self._get_appdata_path_safe(
                self.bamlist_app_data
            )
        )

        bam = (
            self._get_appdata_path_safe(
                self.bam_vc_app_data
            )
        )

        fasta = (
            self._get_appdata_path_safe(
                self.fasta_app_data
            )
        )

        if (
            not (bamlist or bam)
            or not fasta
        ):
            self.add_log(
                "Select BAM/BAM-list "
                "and FASTA first.",
                error=True,
            )
            return

        if bamlist:
            spec = bamlist
            bams = bamlist
        else:
            spec = bam
            bams = [bam]

        self._set_workspace_dir(
            os.path.dirname(spec)
        )

        try:
            if bam:
                indexes = [
                    bam + ".bai",
                    str(
                        Path(bam)
                        .with_suffix(".bai")
                    ),
                ]

                if not any(
                    os.path.exists(index)
                    for index in indexes
                ):
                    self._run_cmd(
                        [
                            "samtools",
                            "index",
                            bam,
                        ]
                    )

            if not os.path.exists(
                fasta + ".fai"
            ):
                self._run_cmd(
                    [
                        "samtools",
                        "faidx",
                        fasta,
                    ]
                )

            out_prefix = (
                dpg.get_value(
                    self.vc_out_prefix
                )
                or ""
            ).strip()

            if not out_prefix:
                out_prefix = os.path.join(
                    self._workspace_dir,
                    Path(spec).stem
                    + ".raw",
                )

            vcf_gz, index = (
                self._get_variant_caller()
                .call_bcftools(
                    bams=bams,
                    ref_fasta=fasta,
                    out_prefix=out_prefix,
                    regions_bed=(
                        self._get_appdata_path_safe(
                            self.blacklist_app_data
                        )
                    ),
                    threads=max(
                        1,
                        int(
                            dpg.get_value(
                                self.vc_threads
                            )
                        ),
                    ),
                    ploidy=max(
                        1,
                        int(
                            dpg.get_value(
                                self.vc_ploidy
                            )
                        ),
                    ),
                    min_baseq=max(
                        0,
                        int(
                            dpg.get_value(
                                self.vc_min_bq
                            )
                        ),
                    ),
                    min_mapq=max(
                        0,
                        int(
                            dpg.get_value(
                                self.vc_min_mq
                            )
                        ),
                    ),
                    log=self.add_log,
                    split_after_calling=bool(
                        dpg.get_value(
                            self.vc_split_after
                        )
                    ),
                )
            )

            self.vc_out_last = vcf_gz

            self._set_virtual_selection(
                "vcf_app_data",
                vcf_gz,
            )

            self._set_text(
                "bcf_vcf_path_lbl",
                os.path.basename(vcf_gz),
            )

            self._set_text(
                "qc_vcf_path_lbl",
                os.path.basename(vcf_gz),
            )

            self._set_text(
                "conv_vcf_path_lbl",
                os.path.basename(vcf_gz),
            )

            self._set_text(
                "pangwas_vcf_path_lbl",
                vcf_gz,
            )

            self.add_log(
                "Variant calling completed: "
                f"{vcf_gz}"
            )

            if (
                index
                and os.path.exists(index)
            ):
                self.add_log(
                    f"VCF index: {index}"
                )

        except Exception as exc:
            self.add_log(
                f"Variant calling failed: "
                f"{exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # BCFtools preprocessing
    # ------------------------------------------------------------------

    def run_bcftools_preprocess(
        self,
        s=None,
        data=None,
    ):
        vcf = (
            self._get_appdata_path_safe(
                self.vcf_app_data
            )
        )

        if not vcf:
            self.add_log(
                "Select a VCF first.",
                error=True,
            )
            return

        self._set_workspace_dir(
            os.path.dirname(vcf)
        )

        try:
            bcft = self._get_bcftools()

            final_vcf, stats = (
                bcft.preprocess(
                    input_vcf=vcf,
                    out_prefix=(
                        dpg.get_value(
                            self.bcf_out_prefix
                        )
                        or None
                    ),
                    log=self.add_log,
                    ref_fasta=(
                        self._get_appdata_path_safe(
                            self.fasta_app_data
                        )
                    ),
                    regions_bed=(
                        self._get_appdata_path_safe(
                            self.blacklist_app_data
                        )
                    ),
                    split_multiallelic=bool(
                        dpg.get_value(
                            self.bcf_split
                        )
                    ),
                    left_align=bool(
                        dpg.get_value(
                            self.bcf_left
                        )
                    ),
                    do_sort=bool(
                        dpg.get_value(
                            self.bcf_sort
                        )
                    ),
                    set_id_from_fields=bool(
                        dpg.get_value(
                            self.bcf_setid
                        )
                    ),
                    filter_expr=(
                        dpg.get_value(
                            self.bcf_filter_expr
                        )
                        or None
                    ),
                    remove_filtered=bool(
                        dpg.get_value(
                            self.bcf_rmflt
                        )
                    ),
                    compress_output=bool(
                        dpg.get_value(
                            self.bcf_compr
                        )
                    ),
                    index_output=bool(
                        dpg.get_value(
                            self.bcf_index
                        )
                    ),
                    keep_temps=False,
                    fill_tags=bool(
                        dpg.get_value(
                            self.bcf_filltags
                        )
                    ),
                )
            )

            self.bcf_out_last = (
                final_vcf
            )

            self._set_virtual_selection(
                "vcf_app_data",
                final_vcf,
            )

            stem = (
                final_vcf[:-7]
                if final_vcf.endswith(
                    ".vcf.gz"
                )
                else os.path.splitext(
                    final_vcf
                )[0]
            )

            if bool(
                dpg.get_value(
                    self.bcf_make_snps
                )
            ):
                snp_output = (
                    stem
                    + ".snps.vcf.gz"
                )

                self._run_cmd(
                    [
                        "bcftools",
                        "view",
                        "-v",
                        "snps",
                        final_vcf,
                        "-Oz",
                        "-o",
                        snp_output,
                    ]
                )

                self._run_cmd(
                    [
                        "tabix",
                        "-f",
                        "-p",
                        "vcf",
                        snp_output,
                    ]
                )

                self.add_log(
                    f"SNP-only: "
                    f"{snp_output}"
                )

            if bool(
                dpg.get_value(
                    self.bcf_make_svs
                )
            ):
                sv_output = (
                    stem
                    + ".sv.vcf.gz"
                )

                self._run_cmd(
                    [
                        "bcftools",
                        "view",
                        "-V",
                        "snps,indels",
                        final_vcf,
                        "-Oz",
                        "-o",
                        sv_output,
                    ]
                )

                self._run_cmd(
                    [
                        "tabix",
                        "-f",
                        "-p",
                        "vcf",
                        sv_output,
                    ]
                )

                self.add_log(
                    f"SV-only: {sv_output}"
                )

            self.add_log(
                "bcftools preprocess "
                f"completed: {final_vcf}"
            )

            if (
                stats
                and os.path.exists(stats)
            ):
                self.add_log(
                    f"Stats: {stats}"
                )

        except Exception as exc:
            self.add_log(
                f"bcftools preprocess "
                f"failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # VCF QC
    # ------------------------------------------------------------------

    def run_vcf_qc(
        self,
        s=None,
        data=None,
    ):
        vcfs = [
            path
            for path in (
                self._get_appdata_path_safe(
                    self.vcf_app_data
                ),
                self._get_appdata_path_safe(
                    self.vcf2_app_data
                ),
            )
            if path
        ]

        if not vcfs:
            self.add_log(
                "Select at least one VCF.",
                error=True,
            )
            return

        self._set_workspace_dir(
            os.path.dirname(vcfs[0])
        )

        reports = []

        try:
            for vcf in vcfs:
                report = (
                    self.vcf_qc_checker
                    .evaluate(
                        vcf,
                        log_fn=self.add_log,
                    )
                )

                reports.append(
                    (
                        vcf,
                        report,
                    )
                )

            self.results_clear(
                "VCF QC Results",
                True,
            )

            self.results_add_export_button()

            with dpg.tab_bar(
                parent=self._results_body
            ):
                for (
                    vcf,
                    report,
                ) in reports:
                    with dpg.tab(
                        label=os.path.basename(
                            vcf
                        )
                    ) as tab:
                        dpg.add_text(
                            "VCF-QAScore: "
                            f"{report.score:.1f} "
                            "| Verdict: "
                            f"{report.verdict}",
                            parent=tab,
                        )

                        if report.hard_fail_reasons:
                            for reason in (
                                report.hard_fail_reasons
                            ):
                                dpg.add_text(
                                    f"- {reason}",
                                    parent=tab,
                                )

                        import pandas as pd

                        metrics = pd.DataFrame(
                            [
                                {
                                    "Metric": key,
                                    "Value": value,
                                }
                                for (
                                    key,
                                    value,
                                ) in sorted(
                                    report.metrics.items()
                                )
                            ]
                        )

                        self._render_dataframe(
                            metrics,
                            tab,
                            500,
                        )

                        dpg.add_button(
                            label="Save QC report",
                            parent=tab,
                            callback=(
                                lambda
                                sender,
                                app_data,
                                user_data=(
                                    vcf,
                                    report,
                                ):
                                self._save_qc_report(
                                    *user_data
                                )
                            ),
                        )

        except Exception as exc:
            self.add_log(
                f"VCF QC failed: {exc}",
                error=True,
            )

    def _save_qc_report(
        self,
        vcf_path,
        report,
    ):
        try:
            output = (
                os.path.splitext(
                    vcf_path
                )[0]
                + "_qc_report.txt"
            )

            text = (
                self.vcf_qc_checker
                .to_text(
                    report,
                    vcf_path=vcf_path,
                )
            )

            Path(output).write_text(
                text,
                encoding="utf-8",
            )

            self.add_log(
                f"QC report saved: "
                f"{output}"
            )

        except Exception as exc:
            self.add_log(
                "Could not save QC report: "
                f"{exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # VCF -> PLINK
    # ------------------------------------------------------------------

    def convert_vcf(
        self,
        sender=None,
        app_data=None,
        user_data=None,
    ):
        vcf = (
            self._get_appdata_path_safe(
                self.vcf_app_data
            )
        )

        if not vcf:
            self.add_log(
                "[PLINK] Select a VCF first.",
                error=True,
            )
            return

        self._set_workspace_dir(
            os.path.dirname(vcf)
        )

        try:
            maf = float(
                dpg.get_value(
                    "plink_maf_input"
                )
                or 0.05
            )

            geno = float(
                dpg.get_value(
                    "plink_missing_input"
                )
                or 0.10
            )

            if not 0 <= maf <= 1:
                raise ValueError(
                    "MAF must be between 0 and 1."
                )

            if not 0 <= geno <= 1:
                raise ValueError(
                    "Missingness threshold must "
                    "be between 0 and 1."
                )

            if vcf.endswith(".vcf.gz"):
                base = (
                    Path(vcf).name[:-7]
                )
            else:
                base = Path(vcf).stem

            normalized, _ = (
                self._get_bcftools()
                .preprocess(
                    input_vcf=vcf,
                    out_prefix=os.path.join(
                        self._workspace_dir,
                        base + ".split",
                    ),
                    log=self.add_log,
                    split_multiallelic=True,
                    left_align=False,
                    do_sort=True,
                    set_id_from_fields=False,
                    remove_filtered=False,
                    compress_output=True,
                    index_output=True,
                    keep_temps=False,
                    generate_stats=False,
                )
            )

            out_prefix = os.path.join(
                self._workspace_dir,
                base + ".plink",
            )

            self.gwas.vcf_to_bed(
                normalized,
                self._get_appdata_path_safe(
                    self.variants_app_data
                ),
                out_prefix,
                maf,
                geno,
                threads=4,
                fail_on_multiallelic=True,
            )

            bed_output = (
                out_prefix + ".bed"
            )

            self._set_virtual_selection(
                "bed_app_data",
                bed_output,
            )

            self._set_text(
                "gwas_bed_path_lbl",
                os.path.basename(
                    bed_output
                ),
            )

            self._set_text(
                "gp_bed_path_lbl",
                os.path.basename(
                    bed_output
                ),
            )

            self.add_log(
                "[PLINK] Conversion "
                f"completed: {out_prefix}"
            )

        except Exception as exc:
            self.add_log(
                "[PLINK] Conversion "
                f"failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # LD analysis
    # ------------------------------------------------------------------

    def run_ld_analysis(
        self,
        s=None,
        data=None,
    ):
        bed = (
            self._get_appdata_path_safe(
                self.bed_app_data
            )
        )

        vcf = (
            self._get_appdata_path_safe(
                self.vcf_app_data
            )
        )

        if not (bed or vcf):
            self.add_log(
                "Select BED or VCF first.",
                error=True,
            )
            return

        source = bed or vcf

        self._set_workspace_dir(
            os.path.dirname(source)
        )

        try:
            from .ld_utils import LDAnalyzer

            analyzer = LDAnalyzer(
                tools=self._tools
            )

            source_name = Path(
                source
            ).name

            if source_name.endswith(
                ".vcf.gz"
            ):
                source_name = (
                    source_name[:-7]
                )
            else:
                source_name = (
                    Path(source_name).stem
                )

            prefix = os.path.join(
                self._workspace_dir,
                source_name + ".ld",
            )

            bfile = (
                bed[:-4]
                if (
                    bed
                    and bed.endswith(".bed")
                )
                else None
            )

            results = {}

            region = (
                dpg.get_value(
                    self.ld_region
                )
                or ""
            ).strip() or None

            if bool(
                dpg.get_value(
                    self.ld_do_decay
                )
            ):
                results.update(
                    analyzer.ld_decay(
                        out_prefix=(
                            prefix + ".decay"
                        ),
                        bfile_prefix=bfile,
                        vcf_path=vcf,
                        window_kb=int(
                            dpg.get_value(
                                self.ld_window_kb
                            )
                        ),
                        window_snps=int(
                            dpg.get_value(
                                self.ld_window_snp
                            )
                        ),
                        max_dist_kb=int(
                            dpg.get_value(
                                self.ld_max_kb
                            )
                        ),
                        min_r2=float(
                            dpg.get_value(
                                self.ld_min_r2
                            )
                        ),
                        region=region,
                    )
                )

            if bool(
                dpg.get_value(
                    self.ld_do_heatmap
                )
            ):
                results.update(
                    analyzer.ld_heatmap(
                        out_prefix=(
                            prefix + ".heat"
                        ),
                        bfile_prefix=bfile,
                        vcf_path=vcf,
                        region=region,
                        window_snps=min(
                            int(
                                dpg.get_value(
                                    self.ld_window_snp
                                )
                            ),
                            2000,
                        ),
                        min_r2=float(
                            dpg.get_value(
                                self.ld_min_r2
                            )
                        ),
                    )
                )

            if bool(
                dpg.get_value(
                    self.ld_do_div
                )
            ):
                results.update(
                    analyzer.diversity(
                        out_prefix=(
                            prefix + ".div"
                        ),
                        bfile_prefix=bfile,
                        vcf_path=vcf,
                        region=region,
                    )
                )

            self.results_clear(
                "LD Analysis",
                True,
            )

            if results.get(
                "decay_png"
            ):
                self.results_add_image(
                    results["decay_png"],
                    "LD decay",
                )

            if results.get(
                "heat_png"
            ):
                self.results_add_image(
                    results["heat_png"],
                    "LD heatmap",
                )

            if results.get(
                "summary_csv"
            ):
                self.results_add_csv(
                    results["summary_csv"],
                    "Diversity metrics",
                )

            self.add_log(
                "[LD] Analysis completed."
            )

        except Exception as exc:
            self.add_log(
                f"[LD] Analysis failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # Kinship
    # ------------------------------------------------------------------

    def compute_kinship_from_bed(
        self,
        s=None,
        a=None,
    ):
        bed_path = (
            self._get_appdata_path_safe(
                self.bed_app_data
            )
        )

        if not bed_path:
            self.add_log(
                "Select BED first.",
                error=True,
            )
            return

        try:
            import numpy as np
            import pandas as pd

            Bed, _, _ = (
                self._require_pysnptools()
            )

            self._set_workspace_dir(
                os.path.dirname(
                    bed_path
                )
            )

            bim_path = (
                bed_path[:-4]
                + ".bim"
            )

            mapping = (
                self.helper
                .replace_with_integers(
                    bim_path
                )
            )

            bed = Bed(
                bed_path,
                count_A1=False,
                chrom_map=mapping,
            )

            X = (
                bed.read()
                .val
                .astype(float)
            )

            p = (
                np.nanmean(
                    X,
                    axis=0,
                )
                / 2.0
            )

            valid = (
                np.isfinite(p)
                & (p > 0)
                & (p < 1)
            )

            if not valid.any():
                raise RuntimeError(
                    "No informative SNPs "
                    "available for kinship."
                )

            X = X[:, valid]
            p = p[valid]

            missing = (
                ~np.isfinite(X)
            )

            if missing.any():
                X[missing] = np.take(
                    2.0 * p,
                    np.where(
                        missing
                    )[1],
                )

            Z = (
                X - 2.0 * p
            ) / np.sqrt(
                2.0
                * p
                * (1.0 - p)
            )

            G = (
                Z @ Z.T
            ) / float(
                Z.shape[1]
            )

            ids = [
                f"{fid}_{iid}"
                for fid, iid
                in bed.iid.tolist()
            ]

            output = os.path.join(
                self._workspace_dir,
                Path(bed_path).stem
                + "_kinship.csv",
            )

            pd.DataFrame(
                G,
                index=ids,
                columns=ids,
            ).to_csv(output)

            self.kinship_path_last = (
                output
            )

            self._set_virtual_selection(
                "kinship_app_data",
                output,
            )

            self._set_text(
                "gwas_kinship_path_lbl",
                os.path.basename(
                    output
                ),
            )

            self.add_log(
                f"[KIN] Saved: {output}"
            )

        except Exception as exc:
            self.add_log(
                f"[KIN] Failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # PCA
    # ------------------------------------------------------------------

    def run_pca_module(
        self,
        s=None,
        a=None,
    ):
        bed = (
            self._get_appdata_path_safe(
                self.bed_app_data
            )
        )

        if not bed:
            self.add_log(
                "[PCA] Select BED first.",
                error=True,
            )
            return

        self._set_workspace_dir(
            os.path.dirname(bed)
        )

        prefix = (
            bed[:-4]
            if bed.endswith(".bed")
            else os.path.splitext(
                bed
            )[0]
        )

        plink2 = self._optional_tool(
            "plink2"
        )

        plink1 = self._optional_tool(
            "plink"
        )

        executable = (
            plink2
            or plink1
        )

        if not executable:
            self.add_log(
                "[PCA] PLINK is unavailable.",
                error=True,
            )
            return

        try:
            npcs = max(
                1,
                int(
                    dpg.get_value(
                        self.pca_npcs
                    )
                ),
            )

            output = (
                dpg.get_value(
                    self.pca_out_prefix
                )
                or ""
            ).strip()

            if not output:
                output = os.path.join(
                    self._workspace_dir,
                    Path(prefix).name
                    + ".pca",
                )

            cmd = [
                executable,
                "--bfile",
                prefix,
                "--pca",
                str(npcs),
            ]

            if plink2:
                cmd += [
                    "biallelic-var-wts",
                    "approx",
                ]

            cmd += [
                "--out",
                output,
            ]

            self._run_cmd(cmd)

            eigvec = (
                output
                + ".eigenvec"
            )

            eigval = (
                output
                + ".eigenval"
            )

            if not (
                os.path.exists(eigvec)
                and os.path.exists(eigval)
            ):
                raise RuntimeError(
                    "PCA output files were "
                    "not created."
                )

            if bool(
                dpg.get_value(
                    self.pca_kinship
                )
            ):
                self._run_cmd(
                    [
                        executable,
                        "--bfile",
                        prefix,
                        "--make-rel",
                        "square",
                        "--out",
                        output,
                    ]
                )

            self.results_clear(
                "PCA / Kinship Results",
                True,
            )

            self.results_add_text(
                f"Eigenvectors: {eigvec}"
            )

            self.results_add_text(
                f"Eigenvalues: {eigval}"
            )

            self._render_pca_plots(
                eigvec,
                eigval,
            )

            self.add_log(
                "[PCA] Done."
            )

        except Exception as exc:
            self.add_log(
                f"[PCA] Failed: {exc}",
                error=True,
            )

    def _render_pca_plots(
        self,
        eigvec_path,
        eigval_path,
    ):
        try:
            rows = []

            with open(
                eigvec_path,
                "r",
                encoding="utf-8",
            ) as handle:
                for line in handle:
                    parts = (
                        line.strip()
                        .split()
                    )

                    if len(parts) >= 4:
                        rows.append(parts)

            x = [
                float(row[2])
                for row in rows
            ]

            y = [
                float(row[3])
                for row in rows
            ]

            with dpg.plot(
                height=420,
                width=720,
                parent=self._results_body,
            ):
                x_axis = (
                    dpg.add_plot_axis(
                        dpg.mvXAxis,
                        label="PC1",
                    )
                )

                y_axis = (
                    dpg.add_plot_axis(
                        dpg.mvYAxis,
                        label="PC2",
                    )
                )

                dpg.add_scatter_series(
                    x,
                    y,
                    parent=y_axis,
                )

        except Exception as exc:
            self.add_log(
                "[PCA] Plot unavailable: "
                f"{exc}",
                warn=True,
            )

    # ------------------------------------------------------------------
    # GWAS
    # ------------------------------------------------------------------

    def run_gwas(
        self,
        s=None,
        data=None,
        user_data=None,
    ):
        try:
            import numpy as np
            import pandas as pd

            Bed, Pheno, pstutil = (
                self._require_pysnptools()
            )

            bed_path = (
                self._get_appdata_path_safe(
                    self.bed_app_data
                )
            )

            pheno_path = (
                self._get_appdata_path_safe(
                    self.pheno_app_data
                )
            )

            if (
                not bed_path
                or not pheno_path
            ):
                self.add_log(
                    "Select BED and phenotype files.",
                    error=True,
                )
                return

            # Empty cells, NA, nan and -9 become missing for every method.
            from plantvarfilter.gwas_pipeline import clean_phenotype_file
            pheno_path = clean_phenotype_file(pheno_path)

            self._set_workspace_dir(
                os.path.dirname(
                    bed_path
                )
            )

            cov_path = (
                self._get_appdata_path_safe(
                    self.cov_app_data
                )
            )

            kinship_path = (
                self._get_appdata_path_safe(
                    self.kinship_app_data
                )
            )

            valid, message = (
                self.gwas
                .validate_gwas_input_files(
                    bed_path,
                    pheno_path,
                )
            )

            if not valid:
                self.add_log(
                    message,
                    error=True,
                )
                return

            algorithm = (
                dpg.get_value(
                    self.gwas_combo
                )
            )

            self.algorithm = algorithm

            train_size = (
                100.0
                - float(
                    dpg.get_value(
                        self.train_size_set
                    )
                )
            ) / 100.0

            estimators = int(
                dpg.get_value(
                    self.estim_set
                )
            )

            model_nr = int(
                dpg.get_value(
                    self.model_nr
                )
            )

            max_depth = int(
                dpg.get_value(
                    self.max_dep_set
                )
            )

            nr_jobs = int(
                dpg.get_value(
                    self.nr_jobs
                )
            )

            nr_jobs = (
                nr_jobs
                or -1
            )

            gb_goal = int(
                dpg.get_value(
                    self.gb_goal
                )
            )

            aggregation_method = str(
                dpg.get_value(
                    self.aggregation_method
                )
            )

            bim_path = (
                bed_path[:-4]
                + ".bim"
            )

            chrom_mapping = (
                self.helper
                .replace_with_integers(
                    bim_path
                )
            )

            self._chrom_mapping_last = (
                chrom_mapping
            )

            self.settings_lst = [
                algorithm,
                bed_path,
                pheno_path,
                train_size,
                estimators,
                model_nr,
                max_depth,
            ]

            self._gwas_loci_csv = None

            # Genotype PCs against population structure, merged with any
            # user covariates (same as the command line).
            n_pcs = int(
                dpg.get_value("gwas_n_pcs")
                if dpg.does_item_exist("gwas_n_pcs")
                else 0
            )

            if n_pcs > 0:
                from plantvarfilter.cli import (
                    _prepare_pc_covariates,
                )

                cov_path, pca_info = (
                    _prepare_pc_covariates(
                        algorithm,
                        n_pcs,
                        bed_path[:-4],
                        cov_path,
                        os.path.dirname(
                            os.path.abspath(
                                self.gwas_result_name
                            )
                        ),
                        self.add_log,
                    )
                )

                self.add_log(
                    f"[PCA] {pca_info['n_pcs']} PCs added as covariates "
                    f"(variance explained: {pca_info['variance_explained']})"
                )

            bed = Bed(
                bed_path,
                count_A1=False,
                chrom_map=chrom_mapping,
            )

            pheno = Pheno(
                pheno_path
            )

            cov = (
                Pheno(cov_path)
                if cov_path
                else None
            )

            bed, pheno = (
                pstutil.intersect_apply(
                    [
                        bed,
                        pheno,
                    ]
                )
            )

            bed_fixed = (
                self.gwas
                .filter_out_missing(
                    bed
                )
            )

            # Region filter must be built against bed_fixed.sid,
            # not the pre-filtered BED object.
            chromosome = (
                dpg.get_value(
                    self.region_chr
                )
                or ""
            ).strip()

            region_start = int(
                dpg.get_value(
                    self.region_start
                )
            )

            region_end = int(
                dpg.get_value(
                    self.region_end
                )
            )

            if (
                chromosome
                and region_end
                > region_start
                >= 0
            ):
                bim = pd.read_csv(
                    bim_path,
                    sep=r"\s+",
                    header=None,
                )

                bim.columns = [
                    "Chr",
                    "SNP",
                    "CM",
                    "ChrPos",
                    "A1",
                    "A2",
                ]

                chromosome_values = {
                    chromosome,
                    str(
                        chrom_mapping.get(
                            chromosome,
                            chromosome,
                        )
                    ),
                }

                regional_rows = bim[
                    bim["Chr"]
                    .astype(str)
                    .isin(
                        chromosome_values
                    )
                    & bim["ChrPos"]
                    .between(
                        region_start,
                        region_end,
                    )
                ]

                wanted = set(
                    regional_rows[
                        "SNP"
                    ].astype(str)
                )

                marker_mask = np.array(
                    [
                        str(marker_id)
                        in wanted
                        for marker_id
                        in bed_fixed.sid
                    ],
                    dtype=bool,
                )

                if marker_mask.any():
                    before = (
                        bed_fixed.sid_count
                    )

                    bed_fixed = (
                        bed_fixed[
                            :,
                            marker_mask,
                        ]
                    )

                    self.add_log(
                        "[Region] "
                        f"{chromosome}:"
                        f"{region_start}-"
                        f"{region_end} → "
                        f"{bed_fixed.sid_count}/"
                        f"{before} SNPs kept"
                    )

                else:
                    self.add_log(
                        "[Region] No matching SNPs; "
                        "region filter ignored.",
                        warn=True,
                    )

            self.add_log(
                "Dataset after filtering: "
                f"{bed_fixed.sid_count} SNPs, "
                f"{pheno.iid_count} samples"
            )

            if algorithm in (
                "FaST-LMM",
                "Linear regression",
            ):
                result, plot_data = (
                    self.gwas
                    .run_gwas_lmm(
                        bed_fixed,
                        pheno,
                        chrom_mapping,
                        self.add_log,
                        self.gwas_result_name,
                        algorithm,
                        bed_path,
                        cov,
                        gb_goal,
                        kinship_path,
                    )
                )

            elif algorithm == "FarmCPU":
                from plantvarfilter.farmcpu import (
                    run_farmcpu_bed,
                )

                result, plot_data = (
                    run_farmcpu_bed(
                        bed_fixed,
                        pheno,
                        cov_file=cov_path,
                        out_csv=self.gwas_result_name,
                        chrom_mapping=chrom_mapping,
                        log=self.add_log,
                        max_iterations=int(
                            dpg.get_value(
                                "gwas_farmcpu_iter"
                            )
                        ),
                    )
                )

            elif algorithm == (
                "Random Forest (AI)"
            ):
                result, plot_data = (
                    self.gwas
                    .run_gwas_rf(
                        bed_fixed,
                        pheno,
                        bed_path,
                        train_size,
                        estimators,
                        self.gwas_result_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                        nr_jobs,
                        aggregation_method,
                    )
                )

            elif algorithm == (
                "XGBoost (AI)"
            ):
                result, plot_data = (
                    self.gwas
                    .run_gwas_xg(
                        bed_fixed,
                        pheno,
                        bed_path,
                        train_size,
                        estimators,
                        self.gwas_result_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                        max_depth,
                        nr_jobs,
                        aggregation_method,
                    )
                )

            elif algorithm == (
                "Ridge Regression"
            ):
                result, plot_data = (
                    self.gwas
                    .run_gwas_ridge(
                        bed_fixed,
                        pheno,
                        bed_path,
                        train_size,
                        1.0,
                        self.gwas_result_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                        aggregation_method,
                    )
                )

            elif algorithm == (
                "GLM (PLINK2)"
            ):
                result, plot_data = (
                    self.gwas
                    .run_gwas_glm_plink2(
                        bed_file=bed_path,
                        pheno_file=pheno_path,
                        cov_file=cov_path,
                        out_csv=self.gwas_result_name,
                        chrom_mapping=chrom_mapping,
                        add_log=self.add_log,
                    )
                )

            elif algorithm == (
                "SAIGE (mixed model)"
            ):
                # Dense CSV kinship from the GUI is not a SAIGE sparse
                # GRM. Only pass an actual sparse matrix path.
                saige_kinship = (
                    kinship_path
                    if (
                        kinship_path
                        and str(
                            kinship_path
                        ).endswith(".mtx")
                    )
                    else None
                )

                result, plot_data = (
                    self.gwas
                    .run_gwas_saige(
                        bed_file=bed_path,
                        pheno_file=pheno_path,
                        out_csv=self.gwas_result_name,
                        chrom_mapping=chrom_mapping,
                        add_log=self.add_log,
                        cov_file=cov_path,
                        kinship_path=saige_kinship,
                        trait_type="quantitative",
                        threads=max(
                            1,
                            nr_jobs
                            if nr_jobs > 0
                            else 4,
                        ),
                    )
                )

            else:
                raise RuntimeError(
                    "Unsupported GWAS algorithm: "
                    f"{algorithm}"
                )

            if result is None:
                raise RuntimeError(
                    "GWAS returned no results."
                )

            plot_algorithm = {
                "GLM (PLINK2)":
                    "PLINK2 GLM",
                "SAIGE (mixed model)":
                    "SAIGE",
            }.get(
                algorithm,
                algorithm,
            )

            snp_limit_value = (
                dpg.get_value(
                    self.snp_limit
                )
            )

            try:
                snp_limit = int(
                    snp_limit_value
                )

                if snp_limit <= 0:
                    snp_limit = None

            except Exception:
                snp_limit = None

            self.gwas.plot_gwas(
                plot_data,
                snp_limit,
                plot_algorithm,
                self.manhatten_plot_name,
                self.qq_plot_name,
                chrom_mapping,
            )

            if (
                self.plot_stats
                and bool(
                    dpg.get_value(
                        self.plot_stats
                    )
                )
            ):
                self.plot_class.plot_pheno_statistics(
                    pheno_path,
                    self.pheno_stats_name,
                )

                self.plot_class.plot_geno_statistics(
                    bed_fixed,
                    pheno,
                    self.geno_stats_name,
                )

            self._build_top_snps_file()

            if (
                dpg.does_item_exist("gwas_peaks_enable")
                and bool(dpg.get_value("gwas_peaks_enable"))
            ):
                self._find_gwas_loci(
                    result,
                    bed_path,
                )

            annotate = (
                bool(
                    dpg.get_value(
                        self.annotate_enable
                    )
                )
                if self.annotate_enable
                else False
            )

            if annotate:
                gtf_path = (
                    self._get_appdata_path_safe(
                        self.gtf_app_data
                    )
                )

                if gtf_path:
                    annotator = Annotator()

                    annotator.load_gtf_or_gff(
                        gtf_path
                    )

                    annotator.build_index()

                    annotator.annotate_and_save(
                        result,
                        out_csv=self.gwas_result_name,
                        window_kb=int(
                            dpg.get_value(
                                self.annotate_window_kb
                            )
                        ),
                        chr_col="Chr",
                        pos_col="ChrPos",
                    )

            self.show_results_window(
                result,
                plot_algorithm,
                genomic_predict=False,
            )

            self.add_log(
                f"GWAS completed: {algorithm}"
            )

        except Exception as exc:
            self.add_log(
                f"GWAS failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # Genomic prediction
    # ------------------------------------------------------------------

    def run_genomic_prediction(
        self,
        s=None,
        data=None,
        user_data=None,
    ):
        try:
            Bed, Pheno, pstutil = (
                self._require_pysnptools()
            )

            bed_path = (
                self._get_appdata_path_safe(
                    self.bed_app_data
                )
            )

            pheno_path = (
                self._get_appdata_path_safe(
                    self.pheno_app_data
                )
            )

            if (
                not bed_path
                or not pheno_path
            ):
                self.add_log(
                    "Select BED and phenotype files.",
                    error=True,
                )
                return

            # Empty cells, NA, nan and -9 become missing for every method.
            from plantvarfilter.gwas_pipeline import clean_phenotype_file
            pheno_path = clean_phenotype_file(pheno_path)

            self._set_workspace_dir(
                os.path.dirname(
                    bed_path
                )
            )

            valid, message = (
                self.gwas
                .validate_gwas_input_files(
                    bed_path,
                    pheno_path,
                )
            )

            if not valid:
                self.add_log(
                    message,
                    error=True,
                )
                return

            algorithm = (
                dpg.get_value(
                    self.gwas_gp
                )
            )

            self.algorithm = algorithm

            test_size = (
                100.0
                - float(
                    dpg.get_value(
                        self.train_size_set
                    )
                )
            ) / 100.0

            estimators = int(
                dpg.get_value(
                    self.estim_set
                )
            )

            max_depth = int(
                dpg.get_value(
                    self.max_dep_set
                )
            )

            model_nr = int(
                dpg.get_value(
                    self.model_nr
                )
            )

            nr_jobs = int(
                dpg.get_value(
                    self.nr_jobs
                )
            ) or -1

            bim_path = (
                bed_path[:-4]
                + ".bim"
            )

            chrom_mapping = (
                self.helper
                .replace_with_integers(
                    bim_path
                )
            )

            self.settings_lst = [
                algorithm,
                bed_path,
                pheno_path,
                test_size,
                estimators,
                model_nr,
                max_depth,
            ]

            bed = Bed(
                bed_path,
                count_A1=False,
                chrom_map=chrom_mapping,
            )

            pheno = Pheno(
                pheno_path
            )

            bed, pheno = (
                pstutil.intersect_apply(
                    [
                        bed,
                        pheno,
                    ]
                )
            )

            bed_fixed = (
                self.gwas
                .filter_out_missing(
                    bed
                )
            )

            if algorithm == "GBLUP (REML)":
                result = (
                    self.genomic_predict_class
                    .run_gp_gblup(
                        bed_fixed=bed_fixed,
                        pheno=pheno,
                        bed_file=bed_path,
                        test_size=test_size,
                        genomic_predict_name=self.genomic_predict_name,
                        chrom_mapping=chrom_mapping,
                        add_log=self.add_log,
                        model_nr=model_nr,
                    )
                )

            elif algorithm == "GP_LMM":
                result = (
                    self.genomic_predict_class
                    .run_lmm_gp(
                        bed_fixed,
                        pheno,
                        self.genomic_predict_name,
                        model_nr,
                        self.add_log,
                        bed_path,
                        chrom_mapping,
                    )
                )

            elif algorithm == (
                "Random Forest (AI)"
            ):
                result = (
                    self.genomic_predict_class
                    .run_gp_rf(
                        bed_fixed,
                        pheno,
                        bed_path,
                        test_size,
                        estimators,
                        self.genomic_predict_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                        nr_jobs,
                    )
                )

            elif algorithm == (
                "XGBoost (AI)"
            ):
                result = (
                    self.genomic_predict_class
                    .run_gp_xg(
                        bed_fixed,
                        pheno,
                        bed_path,
                        test_size,
                        estimators,
                        self.genomic_predict_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                        max_depth,
                        nr_jobs,
                    )
                )

            elif algorithm == (
                "Ridge Regression"
            ):
                result = (
                    self.genomic_predict_class
                    .run_gp_ridge(
                        bed_fixed,
                        pheno,
                        bed_path,
                        test_size,
                        1.0,
                        self.genomic_predict_name,
                        chrom_mapping,
                        self.add_log,
                        model_nr,
                    )
                )

            else:
                raise RuntimeError(
                    "Unsupported genomic prediction "
                    f"algorithm: {algorithm}"
                )

            if result is None:
                raise RuntimeError(
                    "Genomic prediction "
                    "returned no results."
                )

            self.genomic_predict_class.plot_gp(
                result,
                self.gp_plot_name,
                algorithm,
            )

            self.genomic_predict_class.plot_gp_scatter(
                result,
                self.gp_plot_name_scatter,
                algorithm,
            )

            self.show_results_window(
                result,
                algorithm,
                genomic_predict=True,
            )

            self.add_log(
                "Genomic prediction completed."
            )

        except Exception as exc:
            self.add_log(
                "Genomic prediction failed: "
                f"{exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # Batch GWAS
    # ------------------------------------------------------------------

    def run_batch_gwas_ui(
        self,
        s=None,
        data=None,
    ):
        try:
            bed_path = (
                self._get_appdata_path_safe(
                    self.bed_app_data
                )
            )

            pheno_path = (
                self._get_appdata_path_safe(
                    self.pheno_app_data
                )
            )

            cov_path = (
                self._get_appdata_path_safe(
                    self.cov_app_data
                )
            )

            if (
                not bed_path
                or not pheno_path
            ):
                self.add_log(
                    "Select BED and phenotype files.",
                    error=True,
                )
                return

            # Empty cells, NA, nan and -9 become missing for every method.
            from plantvarfilter.gwas_pipeline import clean_phenotype_file
            pheno_path = clean_phenotype_file(pheno_path)

            self._set_workspace_dir(
                os.path.dirname(
                    bed_path
                )
            )

            result = (
                run_batch_gwas_for_all_traits(
                    gwas=self.gwas,
                    helper=self.helper,
                    bed_path=bed_path,
                    pheno_path=pheno_path,
                    cov_path=cov_path,
                    algorithm=dpg.get_value(
                        self.batch_algo
                    ),
                    out_dir=self._workspace_dir,
                    log_fn=self.add_log,
                    nr_jobs=int(
                        dpg.get_value(
                            self.nr_jobs
                        )
                    ),
                    gb_goal=int(
                        dpg.get_value(
                            self.gb_goal
                        )
                    ),
                    train_size=float(
                        dpg.get_value(
                            self.train_size_set
                        )
                        or 70
                    ) / 100.0,
                    estimators=int(
                        dpg.get_value(
                            self.estim_set
                        )
                        or 200
                    ),
                    model_nr=int(
                        dpg.get_value(
                            self.model_nr
                        )
                        or 1
                    ),
                    max_depth=int(
                        dpg.get_value(
                            self.max_dep_set
                        )
                        or 3
                    ),
                    aggregation_method=(
                        dpg.get_value(
                            self.aggregation_method
                        )
                    ),
                    snp_limit=(
                        int(
                            dpg.get_value(
                                self.snp_limit
                            )
                            or 0
                        )
                        or None
                    ),
                )
            )

            self.results_clear(
                "Batch GWAS – Summary",
                True,
            )

            self.results_add_csv(
                result["summary_csv"],
                "Batch GWAS Summary",
            )

            self.add_log(
                "[Batch-GWAS] Completed."
            )

        except Exception as exc:
            self.add_log(
                f"Batch GWAS failed: {exc}",
                error=True,
            )

    # ------------------------------------------------------------------
    # Result-specific helpers
    # ------------------------------------------------------------------

    def _build_top_snps_file(self):
        try:
            import pandas as pd

            if not os.path.exists(
                self.gwas_result_name
            ):
                return

            df = pd.read_csv(
                self.gwas_result_name
            )

            if "PValue" in df.columns:
                df = (
                    df.dropna(
                        subset=["PValue"]
                    )
                    .sort_values(
                        "PValue"
                    )
                    .head(100)
                )

            elif "SNP effect" in df.columns:
                df = (
                    df.dropna(
                        subset=["SNP effect"]
                    )
                    .sort_values(
                        "SNP effect",
                        ascending=False,
                    )
                    .head(100)
                )

            else:
                df = df.head(100)

            df.to_csv(
                self.gwas_top_snps_name,
                index=False,
            )

        except Exception as exc:
            self.add_log(
                f"Top SNP file failed: {exc}",
                warn=True,
            )

    def _add_top_snps_tab(
        self,
        parent_tabbar_tag,
        top_n=100,
    ):
        if not os.path.exists(
            self.gwas_top_snps_name
        ):
            return

        try:
            import pandas as pd

            df = pd.read_csv(
                self.gwas_top_snps_name
            )

            with dpg.tab(
                label="Top SNPs",
                parent=parent_tabbar_tag,
            ) as tab:
                self._render_dataframe(
                    df,
                    tab,
                    top_n,
                )

        except Exception as exc:
            self.add_log(
                f"Top SNP table failed: {exc}",
                warn=True,
            )

    def _find_gwas_loci(self, result, bed_path):
        """Clump GWAS results into loci and map them to genes."""
        if "PValue" not in result.columns:
            self.add_log(
                "[Loci] Skipped: this method reports marker scores, not p-values.",
                warn=True,
            )
            return

        from plantvarfilter.peaks import find_peaks

        p1_text = str(dpg.get_value("gwas_clump_p1") or "").strip()

        try:
            p1 = float(p1_text) if p1_text else None
        except ValueError:
            self.add_log(
                f"[Loci] Lead p-value '{p1_text}' is not a number; "
                "using the Bonferroni threshold.",
                warn=True,
            )
            p1 = None

        gtf_path = self._get_appdata_path_safe(self.gtf_app_data)

        if not gtf_path:
            self.add_log(
                "[Loci] No GTF/GFF selected: loci are found but not mapped to genes.",
                warn=True,
            )

        info = find_peaks(
            result,
            os.path.join(
                os.path.dirname(os.path.abspath(self.gwas_result_name)),
                "gwas",
            ),
            bed_prefix=bed_path[:-4],
            gtf=gtf_path or None,
            p1=p1,
            p2=float(dpg.get_value("gwas_clump_p2")),
            r2=float(dpg.get_value("gwas_clump_r2")),
            window_kb=float(dpg.get_value("gwas_clump_kb")),
            flank_kb=float(dpg.get_value("gwas_flank_kb")),
            log=self.add_log,
        )

        self._gwas_loci_csv = info["loci_csv"]
        self.add_log(f"[Loci] {info['n_loci']} loci written to {info['loci_csv']}")

    def show_results_window(
        self,
        df,
        algorithm,
        genomic_predict,
    ):
        self.results_clear(
            "Results",
            True,
        )

        self.results_add_export_button()

        if genomic_predict:
            self.results_add_dataframe_table(
                df,
                "Genomic Prediction Results",
                500,
            )

            if os.path.exists(
                self.gp_plot_name_scatter
            ):
                self.results_add_image(
                    self.gp_plot_name_scatter,
                    "Prediction correlation",
                )

            if os.path.exists(
                self.gp_plot_name
            ):
                self.results_add_image(
                    self.gp_plot_name,
                    "Bland-Altman",
                )

            return

        if os.path.exists(
            self.manhatten_plot_name
        ):
            self.results_add_image(
                self.manhatten_plot_name,
                "Manhattan Plot",
            )

        if (
            "PValue" in df.columns
            and os.path.exists(
                self.qq_plot_name
            )
        ):
            self.results_add_image(
                self.qq_plot_name,
                "QQ Plot",
            )

        if "PValue" in df.columns:
            ordered = df.sort_values(
                "PValue"
            )
        elif "SNP effect" in df.columns:
            ordered = df.sort_values(
                "SNP effect",
                ascending=False,
            )
        else:
            ordered = df

        self.results_add_dataframe_table(
            ordered,
            "GWAS Results",
            500,
        )

        if os.path.exists(
            self.gwas_top_snps_name
        ):
            self.results_add_csv(
                self.gwas_top_snps_name,
                "Top SNPs",
                100,
            )

        loci_csv = getattr(self, "_gwas_loci_csv", None)

        if loci_csv and os.path.exists(loci_csv):
            self.results_add_csv(
                loci_csv,
                "Loci and candidate genes",
                200,
            )

    # ------------------------------------------------------------------
    # QTL / region tools
    # ------------------------------------------------------------------

    def _qtl_export_region(
        self,
        s=None,
        a=None,
    ):
        try:
            import pandas as pd

            region = (
                dpg.get_value(
                    "qtl_region_inp"
                )
                or ""
            ).strip()

            if not region:
                self.add_log(
                    "[QTL] Enter a region such as "
                    "1:100000-500000.",
                    warn=True,
                )
                return

            if not os.path.exists(
                self.gwas_result_name
            ):
                self.add_log(
                    "[QTL] GWAS results not found.",
                    error=True,
                )
                return

            output_csv = os.path.join(
                self._workspace_dir,
                "gwas_region_"
                + region.replace(
                    ":",
                    "_",
                )
                .replace(
                    "-",
                    "_",
                )
                .replace(
                    ",",
                    "",
                )
                + ".csv",
            )

            algorithm = {
                "GLM (PLINK2)":
                    "PLINK2 GLM",
                "SAIGE (mixed model)":
                    "SAIGE",
            }.get(
                getattr(
                    self,
                    "algorithm",
                    "FaST-LMM",
                ),
                getattr(
                    self,
                    "algorithm",
                    "FaST-LMM",
                ),
            )

            self.gwas.plot_gwas(
                pd.read_csv(
                    self.gwas_result_name
                ),
                None,
                algorithm,
                self.manhatten_plot_name,
                self.qq_plot_name,
                self._chrom_mapping_last,
                region=region,
                region_only_csv=output_csv,
                title_suffix="Region export",
            )

            self._set_text(
                "qtl_region_csv_lbl",
                "Saved: "
                + os.path.basename(
                    output_csv
                ),
            )

            self.add_log(
                f"[QTL] Region CSV saved: "
                f"{output_csv}"
            )

        except Exception as exc:
            self.add_log(
                f"[QTL] Export failed: {exc}",
                error=True,
            )

    def _qtl_plot_region(
        self,
        s=None,
        a=None,
    ):
        try:
            import pandas as pd

            region = (
                dpg.get_value(
                    "qtl_region_inp"
                )
                or ""
            ).strip()

            if not region:
                self.add_log(
                    "[QTL] Enter a region such as "
                    "1:100000-500000.",
                    warn=True,
                )
                return

            if not os.path.exists(
                self.gwas_result_name
            ):
                self.add_log(
                    "[QTL] GWAS results not found.",
                    error=True,
                )
                return

            output_png = os.path.join(
                self._workspace_dir,
                "manhattan_region.png",
            )

            algorithm = {
                "GLM (PLINK2)":
                    "PLINK2 GLM",
                "SAIGE (mixed model)":
                    "SAIGE",
            }.get(
                getattr(
                    self,
                    "algorithm",
                    "FaST-LMM",
                ),
                getattr(
                    self,
                    "algorithm",
                    "FaST-LMM",
                ),
            )

            self.gwas.plot_gwas(
                pd.read_csv(
                    self.gwas_result_name
                ),
                None,
                algorithm,
                output_png,
                self.qq_plot_name,
                self._chrom_mapping_last,
                region=region,
                region_only_csv=None,
                title_suffix="Region view",
            )

            if dpg.does_item_exist(
                "qtl_region_img_area"
            ):
                dpg.delete_item(
                    "qtl_region_img_area",
                    children_only=True,
                )

                texture = (
                    "manhatten_region_tag"
                )

                dims = (
                    self._safe_load_image(
                        output_png,
                        texture,
                    )
                )

                if dims:
                    width, height = dims
                    draw_width = min(
                        1100,
                        width,
                    )

                    dpg.add_image(
                        texture,
                        parent="qtl_region_img_area",
                        width=draw_width,
                        height=int(
                            height
                            * draw_width
                            / width
                        ),
                    )

            self.add_log(
                "[QTL] Region Manhattan "
                f"saved: {output_png}"
            )

        except Exception as exc:
            self.add_log(
                f"[QTL] Plot failed: {exc}",
                error=True,
            )

    def _show_validation_plot(
        self,
        plot_path,
    ):
        self.results_clear(
            "Validation Plots",
            True,
        )

        self.results_add_image(
            plot_path,
            "Validation Correlation Plots",
        )

    # ------------------------------------------------------------------
    # Cleanup
    # ------------------------------------------------------------------

    def delete_files(self):
        files = (
            self.gwas_result_name,
            self.gwas_result_name_top,
            self.genomic_predict_name,
            self.gp_plot_name,
            self.manhatten_plot_name,
            self.qq_plot_name,
            self.gp_plot_name_scatter,
            self.gwas_top_snps_name,
        )

        for path in files:
            try:
                if os.path.exists(path):
                    os.remove(path)
            except OSError:
                pass


def main() -> None:
    GWASApp().run()


if __name__ == "__main__":
    main()