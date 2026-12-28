# ui/ui_pages.py
from __future__ import annotations
import traceback
from pathlib import Path
import os
import platform as _pf
import subprocess
import dearpygui.dearpygui as dpg
import traceback
import os
import dearpygui.dearpygui as dpg

from ..pangenome_builder import build_pangenome_graph


try:
    from plantvarfilter.preanalysis import (
        ReferenceManager, ReferenceIndexStatus,
        run_fastq_qc, FastqQCReport,
        Aligner, AlignmentResult,
    )
    _HAS_PRE = True
    PLATFORM_DISPLAY = [
        "Illumina (short reads)",
        "Oxford Nanopore (ONT)",
        "PacBio HiFi (CCS)",
        "PacBio CLR",
    ]

    DISPLAY_TO_KEY = {
        "Illumina (short reads)": "illumina",
        "Oxford Nanopore (ONT)": "ont",
        "PacBio HiFi (CCS)": "hifi",
        "PacBio CLR": "pb",
    }

    KEY_TO_MINIMAP2_PRESET = {
        "ont": "map-ont",
        "hifi": "map-hifi",
        "pb": "map-pb",
    }
except Exception:
    _HAS_PRE = False


def _default_start_dir(app=None, prefer_desktop=True) -> str:
    env = os.environ.get("PVF_START_DIR")
    if env and Path(env).exists():
        return env
    if app is not None:
        ws = getattr(app, "workspace_dir", None)
        if ws and Path(ws).exists():
            return str(Path(ws))
    home = Path.home()
    desktop = home / "Desktop"
    if prefer_desktop and desktop.exists():
        return str(desktop)
    return str(home)


def _open_in_os(path: str):
    try:
        if _pf.system() == "Windows":
            os.startfile(path)  # type: ignore
        elif _pf.system() == "Darwin":
            subprocess.Popen(["open", path])
        else:
            subprocess.Popen(["xdg-open", path])
    except Exception:
        pass


def _file_input_row(
    label: str,
    tag_key: str,
    parent,
    file_extensions: tuple[str, ...] = (".*",),
    app=None,
    default_dir: str | None = None,
):
    with dpg.group(parent=parent, horizontal=True, horizontal_spacing=8):
        dpg.add_text(label)
        dpg.add_input_text(tag=f"input_{tag_key}", width=460)
        dpg.add_button(
            label="Browse",
            callback=lambda: dpg.show_item(f"dlg_{tag_key}"),
        )
    base = default_dir or _default_start_dir(app)
    with dpg.file_dialog(
        tag=f"dlg_{tag_key}",
        directory_selector=False,
        show=False,
        default_path=base,
        callback=lambda s, a: dpg.set_value(
            f"input_{tag_key}", a["file_path_name"]
        ),
    ):
        for ext in file_extensions:
            dpg.add_file_extension(ext, color=(150, 150, 150, 255))

def _dir_input_row(
    label: str,
    tag_key: str,
    parent,
    app=None,
    default_dir: str | None = None,
):
    with dpg.group(parent=parent, horizontal=True, horizontal_spacing=8):
        dpg.add_text(label)
        dpg.add_input_text(tag=f"input_{tag_key}", width=460)
        dpg.add_button(
            label="Browse",
            callback=lambda: dpg.show_item(f"dlg_{tag_key}"),
        )
    base = default_dir or _default_start_dir(app)
    with dpg.file_dialog(
        tag=f"dlg_{tag_key}",
        directory_selector=True,
        show=False,
        default_path=base,
        callback=lambda s, a: dpg.set_value(
            f"input_{tag_key}", a["file_path_name"]
        ),
    ):
        pass

def page_reference_manager(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_ref_manager"):
        dpg.add_text("\nReference Manager", indent=10)
        dpg.add_spacer(height=10)

        _file_input_row(
            "Reference FASTA:",
            "ref_fasta",
            parent,
            (".fa", ".fasta", ".fna", ".*"),
            app=app,
        )
        _dir_input_row(
            "Reference out dir (optional):",
            "ref_out_dir",
            parent,
            app=app,
        )

        dpg.add_spacer(height=6)
        with dpg.group(horizontal=True, horizontal_spacing=8):
            btn_build = dpg.add_button(
                tag="btn_ref_build",
                label="Build / Refresh Indexes",
                width=240,
                height=36,
                callback=lambda: _on_build_reference(app),
            )
            with dpg.tooltip(btn_build):
                dpg.add_text(
                    "Build or refresh genome reference indexes (FAI, DICT, minimap2, bowtie2) for the selected FASTA."
                )
            dpg.add_loading_indicator(
                tag="ref_build_spinner",
                radius=6,
                style=2,
                show=False,
            )

    return "page_ref_manager"

def page_pangenome_builder(app, parent):
    import os
    import threading
    import time
    from pathlib import Path
    import dearpygui.dearpygui as dpg

    FASTA_EXTS = (".fa", ".fasta", ".fna")

    def _count_fastas(folder: str) -> int:
        try:
            return sum(
                1 for fn in os.listdir(folder)
                if fn.lower().endswith(FASTA_EXTS) and os.path.isfile(os.path.join(folder, fn))
            )
        except Exception:
            return 0

    def _busy_build(is_busy: bool):
        if dpg.does_item_exist("pan_build_btn"):
            dpg.configure_item("pan_build_btn", enabled=not is_busy)
        if dpg.does_item_exist("pan_build_spinner"):
            dpg.configure_item("pan_build_spinner", show=is_busy)

    def _busy_use(is_busy: bool):
        if dpg.does_item_exist("pan_use_ref_btn"):
            dpg.configure_item("pan_use_ref_btn", enabled=not is_busy)
        if dpg.does_item_exist("pan_use_ref_spinner"):
            dpg.configure_item("pan_use_ref_spinner", show=is_busy)

    def _parse_threads(v) -> int:
        try:
            n = int(str(v).strip())
        except Exception:
            n = 1
        return max(1, n)

    def _get_vals():
        asm_dir = (dpg.get_value("input_pan_assemblies_dir") or "").strip()
        out_dir = (dpg.get_value("input_pan_out_dir") or "").strip()
        mode = dpg.get_value("pan_mode")
        preset = dpg.get_value("pan_minigraph_preset")

        bb_label = dpg.get_value("pan_backbone_strategy")
        if str(bb_label).lower().startswith("largest"):
            backbone_strategy = "largest"
        else:
            backbone_strategy = "first"

        threads_ui = _parse_threads(dpg.get_value("pan_threads_ui"))

        return asm_dir, out_dir, mode, backbone_strategy, preset, threads_ui

    def _validate_inputs(asm_dir: str, out_dir: str) -> bool:
        ok = True
        if not asm_dir:
            app.add_log("[PAN] Assemblies folder is required (must contain >=2 FASTA).", error=True)
            return False

        if not os.path.isdir(asm_dir):
            app.add_log(f"[PAN] Not a valid folder: {asm_dir}", error=True)
            ok = False

        if not out_dir:
            app.add_log("[PAN] Output folder is required.", error=True)
            ok = False

        if ok:
            n = _count_fastas(asm_dir)
            if n < 2:
                app.add_log(f"[PAN] Folder must contain at least 2 FASTA files. Found: {n}", error=True)
                ok = False
            else:
                app.add_log(f"[PAN] FASTA detected in folder: {n}")

        return ok

    class _PanWatchdog:
        def __init__(
            self,
            out_dir: Path,
            ui_log_fn,
            interval_sec: int = 20,
            warn_stall_sec: int = 180,
            hard_stall_sec: int = 600,
        ):
            self.out_dir = out_dir
            self.ui_log_fn = ui_log_fn
            self.interval_sec = interval_sec
            self.warn_stall_sec = warn_stall_sec
            self.hard_stall_sec = hard_stall_sec

            self.stop_event = threading.Event()
            self.thread = None

            self.log_path = self.out_dir / "pangenome_graph.log"
            self.gfa_path = self.out_dir / "pangenome.gfa"
            self.vgz_path = self.out_dir / "pangenome.vg.gz"

            self._last_change_ts = None
            self._last_log_mtime = None
            self._last_gfa_size = None
            self._last_vgz_size = None

        def _get_mtime(self, p: Path):
            try:
                return p.stat().st_mtime
            except Exception:
                return None

        def _get_size(self, p: Path):
            try:
                return p.stat().st_size
            except Exception:
                return None

        def start(self):
            self._last_change_ts = time.time()
            self._last_log_mtime = self._get_mtime(self.log_path)
            self._last_gfa_size = self._get_size(self.gfa_path)
            self._last_vgz_size = self._get_size(self.vgz_path)

            self.thread = threading.Thread(target=self._run, daemon=True)
            self.thread.start()

        def stop(self):
            self.stop_event.set()
            if self.thread and self.thread.is_alive():
                self.thread.join(timeout=1.0)

        def _run(self):
            self.ui_log_fn(
                f"[PAN][HB] Watchdog started. Monitoring:\n"
                f"           log: {self.log_path}\n"
                f"           gfa: {self.gfa_path}\n"
                f"           vg : {self.vgz_path}"
            )

            while not self.stop_event.is_set():
                time.sleep(self.interval_sec)

                now = time.time()
                log_mtime = self._get_mtime(self.log_path)
                gfa_size = self._get_size(self.gfa_path)
                vgz_size = self._get_size(self.vgz_path)

                changed = False

                if log_mtime is not None and (self._last_log_mtime is None or log_mtime > self._last_log_mtime + 1e-6):
                    changed = True
                if gfa_size is not None and (self._last_gfa_size is None or gfa_size > self._last_gfa_size):
                    changed = True
                if vgz_size is not None and (self._last_vgz_size is None or vgz_size > self._last_vgz_size):
                    changed = True

                if changed:
                    self._last_change_ts = now
                    self._last_log_mtime = log_mtime
                    self._last_gfa_size = gfa_size
                    self._last_vgz_size = vgz_size
                    self.ui_log_fn(f"[PAN][HB] Running... log_mtime={log_mtime} gfa={gfa_size} vg.gz={vgz_size}")
                else:
                    idle = now - (self._last_change_ts or now)
                    if idle >= self.hard_stall_sec:
                        self.ui_log_fn(
                            f"[PAN][STALL] No updates for {int(idle)}s. Might be stuck/slow. Check pangenome_graph.log tail.",
                            warn=True
                        )
                    elif idle >= self.warn_stall_sec:
                        self.ui_log_fn(
                            f"[PAN][WARN] No visible updates for {int(idle)}s yet...",
                            warn=True
                        )

    with dpg.group(parent=parent, show=False, tag="page_pangenome"):
        dpg.add_text("\nPangenome Builder (minigraph)", indent=10)
        dpg.add_spacer(height=6)
        dpg.add_text("This step builds a graph pangenome using minigraph and exports GFA + VG.GZ.", indent=10)
        dpg.add_spacer(height=10)

        _dir_input_row("Assemblies Folder (many FASTA):", "pan_assemblies_dir", parent, app=app)
        _dir_input_row("Output Folder:", "pan_out_dir", parent, app=app)

        dpg.add_spacer(height=10)

        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            dpg.add_text("Engine:")
            dpg.add_text("minigraph (GFA) + vg convert (VG) + gzip (VG.GZ)")

            dpg.add_text("Preset:")
            dpg.add_combo(
                items=["ggs"],
                default_value="ggs",
                tag="pan_minigraph_preset",
                width=120,
            )

        dpg.add_spacer(height=8)

        default_threads = str(max(1, int(os.environ.get("PLANTVARFILTER_THREADS", "2"))))
        thread_items = ["1", "2", "4", "8", "16", "24", "32"]
        if default_threads not in thread_items:
            thread_items = [default_threads] + thread_items

        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            dpg.add_text("Mode:")
            dpg.add_combo(
                items=["Fast (subset 25)", "Full (all FASTA in folder)"],
                default_value="Fast (subset 25)",
                tag="pan_mode",
                width=220,
            )

            dpg.add_text("Backbone:")
            dpg.add_combo(
                items=["Largest (recommended)", "First input"],
                default_value="Largest (recommended)",
                tag="pan_backbone_strategy",
                width=180,
            )

            dpg.add_text("Threads:")
            dpg.add_combo(
                items=thread_items,
                default_value=default_threads,
                tag="pan_threads_ui",
                width=90,
            )

        dpg.add_spacer(height=10)

        def on_build_pangenome(sender=None, app_data=None, user_data=None):
            asm_dir, out_dir, mode, backbone_strategy, preset, threads_ui = _get_vals()

            app.ensure_log_window(show=True)
            if not _validate_inputs(asm_dir, out_dir):
                return

            app.add_log("[PAN] ===========================================")
            app.add_log("[PAN] Build requested.")
            app.add_log(f"[PAN] Assemblies folder: {asm_dir}")
            app.add_log(f"[PAN] Output folder:     {out_dir}")
            app.add_log(f"[PAN] Mode:             {mode}")
            app.add_log(f"[PAN] Preset:            {preset}")
            app.add_log(f"[PAN] Backbone:          {backbone_strategy}")
            app.add_log(f"[PAN] Threads (UI):      {threads_ui}")
            app.add_log("[PAN] ===========================================")

            _busy_build(True)
            app.add_log("[PAN] Build started (minigraph).")

            def task():
                def logger(msg, warn=False, error=False):
                    app.ui_emit(app.add_log, msg, warn=warn, error=error)

                out_path = Path(out_dir).expanduser().resolve()
                out_path.mkdir(parents=True, exist_ok=True)

                wd = _PanWatchdog(out_dir=out_path, ui_log_fn=logger)
                wd.start()
                try:
                    res = build_pangenome_graph(
                        assemblies_input=asm_dir,
                        output_dir=str(out_path),
                        mode=str(mode),
                        subset_n=25,
                        threads=threads_ui,
                        minigraph_preset=str(preset or "ggs"),
                        backbone_strategy=backbone_strategy,
                        logger=logger,
                        vg_gzip_only=True,
                    )
                    return res
                finally:
                    wd.stop()

            def on_done(res):
                try:
                    app._pan_last_gfa = res.pangenome_gfa
                    app._pan_last_vg = getattr(res, "pangenome_vg", None)

                    app.add_log("[PAN] Build finished ✔")
                    app.add_log(f"[PAN] Output GFA: {res.pangenome_gfa}")
                    if getattr(res, "pangenome_vg", None):
                        app.add_log(f"[PAN] Output VG.GZ: {res.pangenome_vg}")
                    app.add_log(f"[PAN] Report: {res.report_txt}")
                    app.add_log(f"[PAN] Log:    {res.log_txt}")
                except Exception as e:
                    app.add_log(f"[PAN][UI] on_done failed: {e}", error=True)
                finally:
                    _busy_build(False)

            def on_error(exc):
                app.add_log(f"[PAN] Build failed: {exc}", error=True)
                app.add_log("[PAN] Tip: open pangenome_graph.log tail (OOM / killed-by-signal).", warn=True)
                _busy_build(False)

            app.run_task("pangenome_build", task, on_done=on_done, on_error=on_error)

        def on_use_as_reference(sender=None, app_data=None, user_data=None):
            vg = (getattr(app, "_pan_last_vg", "") or "").strip()
            gfa = (getattr(app, "_pan_last_gfa", "") or "").strip()

            if not vg and not gfa:
                app.ensure_log_window(show=True)
                app.add_log("[PAN] No pangenome output found. Build first.", error=True)
                return

            _busy_use(True)
            try:
                app.ensure_log_window(show=True)
                if hasattr(app, "use_reference") and callable(getattr(app, "use_reference")):
                    if vg:
                        app.use_reference(reference_path=vg, reference_type="vg.gz")
                        app.add_log(f"[PAN] Reference set (VG.GZ): {vg}")
                    else:
                        app.use_reference(reference_path=gfa, reference_type="gfa")
                        app.add_log(f"[PAN] Reference set (GFA): {gfa}")
                else:
                    app.add_log("[PAN] Backend not wired yet: implement GWASApp.use_reference(reference_path, reference_type).", warn=True)
            except Exception as exc:
                app.add_log(f"[PAN] Error: {exc}", error=True)
            finally:
                _busy_use(False)

        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=10):
            dpg.add_button(
                label="Build Pangenome (minigraph)",
                callback=on_build_pangenome,
                width=220,
                tag="pan_build_btn",
            )
            dpg.add_button(
                label="Use as Reference (VG.GZ preferred)",
                callback=on_use_as_reference,
                width=300,
                tag="pan_use_ref_btn",
            )
            dpg.add_loading_indicator(tag="pan_build_spinner", radius=6, style=2, show=False)
            dpg.add_loading_indicator(tag="pan_use_ref_spinner", radius=6, style=2, show=False)


def _render_ref_status(app, st: ReferenceIndexStatus):
    lines = [
        f"FASTA: {st.fasta}",
        f"Directory: {st.reference_dir}",
        f"faidx (.fai): {st.faidx or 'missing'}",
        f"dict (.dict): {st.dict or 'missing'}",
        f"minimap2 index (.mmi): {st.mmi or 'missing'}",
        f"bowtie2 prefix: {st.bt2_prefix or 'missing'}",
        "Tools: "
        + ", ".join(
            f"{k}: {'ok' if (v.get('path')) else 'missing'}"
            for k, v in st.tools.items()
        ),
        f"OK: {st.ok}",
    ]
    for ln in lines:
        app.add_log(f"[REF] {ln}")


def _on_build_reference(app):
    dpg.configure_item("ref_build_spinner", show=True)
    dpg.configure_item("btn_ref_build", enabled=False)

    try:
        if not _HAS_PRE:
            app.add_log(
                "[REF] Preanalysis modules not available in environment.",
                error=True,
            )
            return

        fasta = dpg.get_value("input_ref_fasta")
        out_dir_value = dpg.get_value("input_ref_out_dir") or None

        if not fasta or not Path(fasta).exists():
            app.add_log("[REF] Select a valid FASTA file first.", warn=True)
            return

        fasta_path = Path(fasta)

        if out_dir_value is None:
            out_dir = fasta_path.parent / "reference"
        else:
            out_dir = Path(out_dir_value)

        out_dir.mkdir(parents=True, exist_ok=True)

        app.add_log("[REF] Starting reference indexing...")
        app.add_log(f"[REF] FASTA: {fasta_path}")
        app.add_log(f"[REF] Output directory: {out_dir}")

        rm = ReferenceManager(logger=app.add_log, workspace=app.workspace_dir)
        st = rm.build_indices(str(fasta_path), out_dir=str(out_dir))

        _render_ref_status(app, st)

        if st.ok:
            app.add_log("[REF] Reference indexing completed successfully ✔")
        else:
            app.add_log(
                "[REF] Reference indexing finished, but some indexes are missing.",
                warn=True,
            )

    except Exception as exc:
        app.add_log(f"[REF] Error while building reference: {exc}", error=True)
    finally:
        dpg.configure_item("ref_build_spinner", show=False)
        dpg.configure_item("btn_ref_build", enabled=True)

def _on_pangwas_category_change(sender, app_data):
    mapping = {
        "Baseline tests": [
            "Welch t-test",
            "Wilcoxon rank-sum",
            "Fisher exact test",
        ],
        "Regression models (GLM)": [
            "Linear regression",
            "Logistic regression",
        ],
        "Mixed models (LMM)": [
            "FaST-LMM",
            "GEMMA",
            "EMMAX",
        ],
        "Gene-based / Burden": [
            "Gene burden test",
            "Presence ratio test",
        ],
        "Machine learning (exploratory)": [
            "LASSO",
            "Elastic Net",
            "Random Forest importance",
        ],
    }

    methods = mapping.get(app_data, [])
    dpg.configure_item("pangwas_method", items=methods)
    if methods:
        dpg.set_value("pangwas_method", methods[0])


def page_pangwas(app, parent):
    from plantvarfilter.pangenome_module.pangwas_pipeline import PANGWAS_ALGORITHMS

    algo_labels = []
    algo_map = {}

    for category, methods in PANGWAS_ALGORITHMS.items():
        for method, meta in methods.items():
            label = meta.get("label", f"{category}:{method}")
            algo_labels.append(label)
            algo_map[label] = (category, method)

    app._pangwas_algo_map = algo_map

    with dpg.group(parent=parent, show=False, tag="page_pangwas"):
        dpg.add_text("\npanGWAS (Pangenome-based Association)", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):

            # ================= Inputs =================
            with dpg.group():
                dpg.add_text("Inputs", color=(200, 220, 200))
                dpg.add_spacer(height=6)

                vcf_btn = dpg.add_button(
                    label="Choose merged multi-sample VCF (.vcf/.vcf.gz)",
                    callback=lambda: dpg.show_item("file_dialog_vcf"),
                    width=300,
                    tag="pangwas_btn_vcf",
                )
                app._secondary_buttons.append(vcf_btn)

                dpg.add_text("", tag="pangwas_vcf_path_lbl", wrap=520)
                dpg.add_input_text(tag="pangwas_vcf_path", show=False)

                pheno_btn = dpg.add_button(
                    label="Choose phenotype file",
                    callback=lambda: dpg.show_item("file_dialog_pheno"),
                    width=300,
                    tag="pangwas_btn_pheno",
                )
                app._secondary_buttons.append(pheno_btn)

                dpg.add_text("", tag="pangwas_pheno_path_lbl", wrap=520)
                dpg.add_input_text(tag="pangwas_pheno_path", show=False)

                dpg.add_spacer(height=6)
                dpg.add_text(
                    "Gene presence/absence (optional): OrthoFinder\n"
                    "Orthogroups.GeneCount.tsv or Orthogroups.tsv",
                    color=(170, 170, 170),
                )
                _file_input_row(
                    "Orthogroups:",
                    "pangwas_og",
                    parent,
                    (".tsv", ".txt", ".*"),
                    app=app,
                )

                _dir_input_row(
                    "Output folder (optional):",
                    "pangwas_out_dir",
                    parent,
                    app=app,
                )

            # ================= Options =================
            with dpg.group():
                dpg.add_text("Options", color=(200, 220, 200))
                dpg.add_spacer(height=6)

                dpg.add_combo(
                    algo_labels,
                    default_value=algo_labels[0],
                    label="Algorithm",
                    width=360,
                    tag="pangwas_algo_combo",
                    callback=_on_pangwas_algorithm_changed,
                    user_data={"app": app},
                )

                dpg.add_combo(
                    list(_PANGWAS_ENCODINGS),
                    default_value=next(iter(_PANGWAS_ENCODINGS)),
                    label="Allele coding (VCF)",
                    width=360,
                    tag="pangwas_encoding",
                )

                dpg.add_checkbox(
                    label="Joint test per site (F-test across a site's alleles)",
                    default_value=True,
                    tag="pangwas_site_tests",
                )
                with dpg.tooltip("pangwas_site_tests"):
                    dpg.add_text(
                        "For multi-allelic sites, also test all ALT alleles of the site\n"
                        "together. Mixed-model and linear-model methods only."
                    )

                dpg.add_checkbox(
                    label="Joint model: SNP + indel + SV + gene PAV layers",
                    default_value=False,
                    tag="pangwas_joint",
                )
                with dpg.tooltip("pangwas_joint"):
                    dpg.add_text(
                        "Tests every marker type on the same samples, covariates and\n"
                        "null model (kinship from SNPs for the mixed model), so results\n"
                        "for SNPs, indels, SVs and gene PAV are directly comparable.\n"
                        "Gene PAV is included when an orthogroups file is chosen."
                    )

                dpg.add_input_int(
                    label="Principal components (PCs)",
                    width=220,
                    default_value=0,
                    min_value=0,
                    max_value=20,
                    min_clamped=True,
                    max_clamped=True,
                    tag="pangwas_n_pcs",
                )
                with dpg.tooltip("pangwas_n_pcs"):
                    dpg.add_text(
                        "Genotype PCs added as covariates against population structure.\n"
                        "Set automatically: 3 for linear/logistic models, 0 for the\n"
                        "mixed model (its kinship already accounts for structure).\n"
                        "Baseline tests take no covariates."
                    )

                dpg.add_input_text(
                    label="Trait column name",
                    width=320,
                    default_value="PHENO",
                    tag="pangwas_trait_name",
                )

                dpg.add_input_int(
                    label="Max variants (0 = all)",
                    width=220,
                    default_value=0,
                    min_value=0,
                    min_clamped=True,
                    tag="pangwas_max_variants",
                )

                run_btn = dpg.add_button(
                    label="Run panGWAS",
                    tag="pangwas_run_btn",
                    callback=_on_run_pangwas,
                    user_data={"app": app},
                    width=220,
                    height=38,
                )
                app._primary_buttons.append(run_btn)

                dpg.add_loading_indicator(
                    tag="pangwas_run_spinner",
                    radius=6,
                    show=False,
                )

    return "page_pangwas"


_PANGWAS_ENCODINGS = {
    "Allele (one test per ALT allele)": "allele",
    "Dosage (ALT allele count)": "dosage",
    "Site (any non-reference allele; v1.0.3)": "site",
}


def _on_pangwas_algorithm_changed(sender, app_data, user_data=None):
    app = (user_data or {}).get("app")
    category = None
    if app is not None and app_data in getattr(app, "_pangwas_algo_map", {}):
        category = app._pangwas_algo_map[app_data][0]
    dpg.set_value("pangwas_n_pcs", 3 if category == "glm" else 0)


def _genotype_pcs(matrix, n_pcs):
    """Top principal components of a samples x markers matrix (mean-imputed)."""
    import numpy as np
    import pandas as pd

    X = matrix.apply(pd.to_numeric, errors="coerce")
    X = X.loc[:, X.notna().any()]
    X = X.fillna(X.mean())
    sd = X.std(ddof=0)
    X = X.loc[:, sd > 0]
    if X.shape[1] < 2:
        raise ValueError("Too few variable markers to compute PCs.")
    Z = ((X - X.mean()) / X.std(ddof=0)).to_numpy(dtype=float)
    n_pcs = min(int(n_pcs), Z.shape[0] - 1, Z.shape[1])
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    pcs = U[:, :n_pcs] * S[:n_pcs]
    return pd.DataFrame(pcs, index=matrix.index, columns=[f"PC{i + 1}" for i in range(n_pcs)])


def run_pangwas_job(
    vcf_path,
    orthogroups_path,
    pheno_path,
    trait,
    category,
    method,
    encoding="allele",
    max_variants=0,
    joint=False,
    site_tests=True,
    n_pcs=0,
    out_dir=".",
    log=print,
):
    """The panGWAS run behind the GUI page (no GUI calls; testable)."""
    from pathlib import Path
    from plantvarfilter.pangenome_module.vcf_pav_builder import VariantPAVBuilder
    from plantvarfilter.pangenome_module.pav_matrix_builder import OrthogroupPAVBuilder
    from plantvarfilter.pangenome_module.pangwas_pipeline import (
        load_phenotype,
        pangwas_joint,
        run_pangwas,
        split_variant_layers,
    )

    category = str(category).lower()
    method = str(method).lower()
    y = load_phenotype(pheno_path, trait)

    variant = annotation = gene = None
    if vcf_path:
        log(f"[panGWAS] Building variant matrix ({encoding} coding)...")
        variant, annotation = VariantPAVBuilder(
            vcf_path=vcf_path, max_variants=max_variants, encoding=encoding,
        ).build()
    if orthogroups_path:
        log("[panGWAS] Building gene presence/absence from orthogroups...")
        gene = OrthogroupPAVBuilder(orthogroups_path).build()

    covariates = None
    if n_pcs and category != "baseline":
        source = variant if variant is not None else gene
        covariates = _genotype_pcs(source, n_pcs)
        log(f"[panGWAS] {covariates.shape[1]} PCs added as covariates.")

    site_map = None
    if site_tests and annotation is not None and encoding == "allele" \
            and {"marker", "site"} <= set(annotation.columns):
        site_map = dict(zip(annotation["marker"].astype(str), annotation["site"].astype(str)))

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    written = {}

    if joint:
        if category == "baseline":
            raise ValueError("The joint model needs a mixed-model or linear-model method, not a baseline test.")
        joint_method = "lmm" if category == "lmm" else ("logistic" if method == "logistic" else "ols")
        layers = {}
        if variant is not None:
            layers.update(split_variant_layers(variant, annotation))
        if gene is not None:
            layers["PAV"] = gene
        if not layers:
            raise ValueError("No marker layers to test.")
        log(f"[panGWAS] Joint model ({joint_method}) over layers: {', '.join(layers)}")
        results = pangwas_joint(
            layers, y, covariates=covariates, method=joint_method,
            sites=site_map if joint_method != "logistic" else None, log=log,
        )
        stem = f"pangwas_{trait}_joint_{joint_method}"
        summary = results.attrs.get("joint_summary")
        if summary is not None:
            written["summary_csv"] = str(out / f"{stem}_summary.csv")
            summary.to_csv(written["summary_csv"], index=False)
    else:
        if variant is not None and gene is not None:
            log("[panGWAS] Both inputs given without the joint model: testing the VCF variants.")
        pav = variant if variant is not None else gene
        extra = {"log": log}
        if site_map and category == "lmm":
            extra["sites"] = site_map
        results = run_pangwas(pav, y, category, method, covariates=covariates, extra=extra)
        stem = f"pangwas_{trait}_{category}_{method}"

    sites = results.attrs.get("site_tests")
    if sites is not None and len(sites):
        written["sites_csv"] = str(out / f"{stem}_sites.csv")
        sites.to_csv(written["sites_csv"], index=False)

    written["results_csv"] = str(out / f"{stem}.csv")
    results.to_csv(written["results_csv"], index=False)
    log(f"[panGWAS] Results written: {written['results_csv']}")
    return written


def _on_run_pangwas(sender, app_data, user_data):
    app = user_data.get("app")
    if app is None:
        return

    from pathlib import Path
    import traceback
    import time

    dpg.configure_item("pangwas_run_spinner", show=True)
    dpg.configure_item("pangwas_run_btn", enabled=False)

    try:
        vcf_path = app._get_appdata_path_safe(app.vcf_app_data)
        pheno_path = app._get_appdata_path_safe(app.pheno_app_data)
        orthogroups_path = (dpg.get_value("input_pangwas_og") or "").strip() or None
        trait = (dpg.get_value("pangwas_trait_name") or "").strip()
        max_vars = int(dpg.get_value("pangwas_max_variants") or 0)

        algo_label = dpg.get_value("pangwas_algo_combo")
        if algo_label not in app._pangwas_algo_map:
            raise ValueError(f"Unknown algorithm label: {algo_label}")

        category, method = app._pangwas_algo_map[algo_label]

        out_dir = dpg.get_value("input_pangwas_out_dir") or str(Path(pheno_path).parent)

        options = dict(
            vcf_path=vcf_path if vcf_path and Path(vcf_path).exists() else None,
            orthogroups_path=orthogroups_path,
            pheno_path=pheno_path,
            trait=trait,
            category=category,
            method=method,
            encoding=_PANGWAS_ENCODINGS[dpg.get_value("pangwas_encoding")],
            max_variants=max_vars,
            joint=bool(dpg.get_value("pangwas_joint")),
            site_tests=bool(dpg.get_value("pangwas_site_tests")),
            n_pcs=int(dpg.get_value("pangwas_n_pcs") or 0),
            out_dir=out_dir,
        )

        if not options["vcf_path"] and not orthogroups_path:
            raise FileNotFoundError("Choose a VCF, an orthogroups file, or both.")
        if not pheno_path or not Path(pheno_path).exists():
            raise FileNotFoundError(f"Phenotype not found: {pheno_path}")
        if not trait:
            raise ValueError("Trait column name is required")

        app.ensure_log_window(show=True)
        app.add_log("[panGWAS] Starting analysis")
        for key in ("vcf_path", "orthogroups_path", "pheno_path", "trait", "encoding",
                    "joint", "site_tests", "n_pcs", "max_variants"):
            app.add_log(f"[panGWAS] {key}: {options[key]}")
        app.add_log(f"[panGWAS] Algo: {category}/{method}")

        task_key = f"pangwas_run_{int(time.time())}"

        def task():
            return run_pangwas_job(log=print, **options)["results_csv"]

        def on_done(out_csv):
            def ui():
                try:
                    from plantvarfilter.pangenome_module.pangwas_plots import plot_pangwas_manhattan

                    app.add_log(f"[panGWAS] Done ✔ Results saved: {out_csv}")

                    app.results_clear(title="panGWAS Results", show=True)
                    app.results_add_csv(out_csv, title="panGWAS Results", max_rows=500)

                    plot_png = out_csv.replace(".csv", ".png")
                    plot_pangwas_manhattan(out_csv, plot_png)

                    if Path(plot_png).exists():
                        app.results_add_image(plot_png, label="Manhattan Plot")
                    else:
                        app.add_log(f"[panGWAS] Plot not generated: {plot_png}", warn=True)

                except Exception as e:
                    app.add_log(f"[panGWAS] on_done UI error: {e}", error=True)
                    app.add_log(traceback.format_exc(), error=True)
                finally:
                    dpg.configure_item("pangwas_run_spinner", show=False)
                    dpg.configure_item("pangwas_run_btn", enabled=True)

            app.ui_emit(ui)

        def on_error(e):
            def ui():
                try:
                    app.add_log("[panGWAS] Failed", error=True)
                    app.add_log(str(e), error=True)
                    app.add_log(traceback.format_exc(), error=True)
                finally:
                    dpg.configure_item("pangwas_run_spinner", show=False)
                    dpg.configure_item("pangwas_run_btn", enabled=True)

            app.ui_emit(ui)

        app.run_task(task_key, task, on_done, on_error)

    except Exception as e:
        app.add_log(str(e), error=True)
        app.add_log(traceback.format_exc(), error=True)
        dpg.configure_item("pangwas_run_spinner", show=False)
        dpg.configure_item("pangwas_run_btn", enabled=True)




# ---------------------------------------------------------------------------
# Reads of one sample or of many (folder paired by name, or a samples table)
# ---------------------------------------------------------------------------

_READS_MODES = ["One sample", "Folder of samples", "Samples table"]


def _reads_source_block(app, parent, key: str):
    """Input-mode radio, folder and samples-table rows, and a sample check."""
    dpg.add_radio_button(
        items=_READS_MODES,
        default_value=_READS_MODES[0],
        horizontal=True,
        tag=f"{key}_mode",
        parent=parent,
    )
    with dpg.tooltip(f"{key}_mode"):
        dpg.add_text(
            "One sample: choose R1 (and R2) below.\n"
            "Folder of samples: every FASTQ in the folder, paired by name\n"
            "(S01_R1 / S01_R2, S01_1 / S01_2, Illumina _001).\n"
            "Samples table: TSV/CSV with columns sample, reads1, reads2."
        )
    _dir_input_row("FASTQ folder:", f"{key}_dir", parent, app=app)
    _file_input_row(
        "Samples table:",
        f"{key}_sheet",
        parent,
        (".tsv", ".csv", ".txt", ".*"),
        app=app,
    )
    with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
        dpg.add_button(
            label="Check samples",
            callback=lambda: _show_detected_samples(app, key),
        )
        dpg.add_text("", tag=f"{key}_samples_status", wrap=700)


def _gui_samples(key: str, platform: str):
    """Samples for a many-sample run, or None in one-sample mode."""
    from plantvarfilter.core.samples import discover_fastq_samples, read_samples_file

    mode = dpg.get_value(f"{key}_mode")
    long_reads = (platform or "").lower() in {"ont", "hifi", "pb"}

    if mode == "Folder of samples":
        folder = (dpg.get_value(f"input_{key}_dir") or "").strip()
        if not folder:
            raise ValueError("Choose the FASTQ folder.")
        return discover_fastq_samples(folder, long_reads=long_reads)

    if mode == "Samples table":
        sheet = (dpg.get_value(f"input_{key}_sheet") or "").strip()
        if not sheet:
            raise ValueError("Choose the samples table.")
        return read_samples_file(sheet)

    return None


def _show_detected_samples(app, key: str):
    platform = dpg.get_value(f"{key}_platform") if dpg.does_item_exist(f"{key}_platform") else "illumina"
    try:
        samples = _gui_samples(key, platform)
    except Exception as exc:
        dpg.set_value(f"{key}_samples_status", f"Problem: {exc}")
        return
    if samples is None:
        dpg.set_value(f"{key}_samples_status", "One-sample mode: choose R1/R2 below.")
        return
    paired = sum(1 for s in samples if s.reads2)
    names = ", ".join(s.name for s in samples[:8]) + (" ..." if len(samples) > 8 else "")
    text = f"Detected {len(samples)} samples ({paired} paired): {names}"
    dpg.set_value(f"{key}_samples_status", text)
    app.add_log(f"[Samples] {text}")


def page_fastq_qc(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_fastq_qc"):
        dpg.add_text("\nFASTQ Quality Control", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            dpg.add_text("Platform:")
            dpg.add_combo(
                items=["illumina", "ont", "hifi", "pb"],
                default_value="illumina",
                width=180,
                tag="fq_platform",
            )

        _reads_source_block(app, parent, "fq")

        _file_input_row(
            "Reads #1 (R1 or single):",
            "fq_r1",
            parent,
            (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".*"),
            app=app,
        )
        _file_input_row(
            "Reads #2 (R2, optional):",
            "fq_r2",
            parent,
            (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".*"),
            app=app,
        )
        _dir_input_row("Output dir (optional):", "fq_out", parent, app=app)

        dpg.add_spacer(height=6)
        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            btn_qc = dpg.add_button(
                tag="btn_fq_qc",
                label="Run QC",
                width=200,
                height=36,
                callback=lambda: _on_run_fastq_qc(app),
            )
            with dpg.tooltip(btn_qc):
                dpg.add_text(
                    "Run basic QC on FASTQ reads.\n"
                    "If successful, a summary and paths to QC reports\n"
                    "will be written to the Log window."
                )

            dpg.add_checkbox(
                label="Use FastQC if available",
                default_value=True,
                tag="fq_use_fastqc",
            )
            dpg.add_loading_indicator(
                tag="fq_qc_spinner",
                radius=6,
                style=2,
                show=False,
            )

    return "page_fastq_qc"


def _render_qc(app, rep: FastqQCReport):
    fields = [
        ("Platform", rep.platform),
        ("Reads (sampled)", rep.n_reads),
        ("Mean length", f"{rep.mean_length:.2f}"),
        ("Median length", f"{rep.median_length:.2f}"),
        ("GC%", f"{rep.gc_percent:.2f}"),
        ("N%", f"{rep.n_percent:.3f}"),
        ("Mean PHRED", "NA" if rep.mean_phred is None else f"{rep.mean_phred:.2f}"),
        ("Verdict", rep.verdict),
        ("Report TXT", rep.report_txt),
    ]

    app.add_log("[FQ-QC] QC summary:")
    for k, v in fields:
        app.add_log(f"[FQ-QC] {k}: {v}")

    if rep.length_hist_png:
        app.add_log(f"[FQ-QC] Length histogram: {rep.length_hist_png}")
    if rep.gc_hist_png:
        app.add_log(f"[FQ-QC] GC% histogram: {rep.gc_hist_png}")
    if rep.per_cycle_q_mean_png:
        app.add_log(
            f"[FQ-QC] Per-cycle mean PHRED plot: {rep.per_cycle_q_mean_png}"
        )

    out_dir = str(Path(rep.report_txt).parent)
    app.add_log(f"[FQ-QC] QC output folder: {out_dir}")


def _on_run_fastq_qc(app):
    if not _HAS_PRE:
        app.add_log(
            "[FQ-QC] Preanalysis modules not available in environment.",
            error=True,
        )
        return

    dpg.configure_item("fq_qc_spinner", show=True)
    dpg.configure_item("btn_fq_qc", enabled=False)

    try:
        platform = (dpg.get_value("fq_platform") or "illumina").lower()
        samples = _gui_samples("fq", platform)
        if samples is not None:
            _run_fastq_qc_samples(app, samples, platform)
            return

        r1 = dpg.get_value("input_fq_r1")
        r2 = dpg.get_value("input_fq_r2") or None
        if not r1 or not Path(r1).exists():
            app.add_log("[FQ-QC] Select valid FASTQ file(s).", warn=True)
            return

        out_dir = dpg.get_value("input_fq_out") or None
        platform = (dpg.get_value("fq_platform") or "illumina").lower()
        use_fastqc = bool(dpg.get_value("fq_use_fastqc"))

        app.add_log(
            f"[FQ-QC] Running QC on platform='{platform}' | "
            f"R1='{r1}' | R2='{r2}' | out_dir='{out_dir or 'auto'}'"
        )

        rep = run_fastq_qc(
            r1,
            r2,
            platform=platform,
            out_dir=out_dir,
            use_fastqc_if_available=use_fastqc,
            logger=app.add_log,
        )

        _render_qc(app, rep)
        app.add_log("[FQ-QC] QC run completed successfully.")

    except Exception as exc:
        app.add_log(f"[FQ-QC] Error while running QC: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("fq_qc_spinner", show=False)
        dpg.configure_item("btn_fq_qc", enabled=True)


def _run_fastq_qc_samples(app, samples, platform):
    """QC every sample into <out>/fastq_qc/<sample>/ and write a summary table."""
    base = dpg.get_value("input_fq_out") or str(Path(samples[0].reads1).parent.parent)
    out_root = Path(base).expanduser().resolve() / "fastq_qc"
    out_root.mkdir(parents=True, exist_ok=True)
    use_fastqc = bool(dpg.get_value("fq_use_fastqc"))

    rows = []
    for i, sample in enumerate(samples, start=1):
        app.add_log(f"[FQ-QC] Sample {i}/{len(samples)}: {sample.name}")
        rep = run_fastq_qc(
            sample.reads1,
            sample.reads2,
            platform=platform,
            out_dir=str(out_root / sample.name),
            use_fastqc_if_available=use_fastqc,
            logger=app.add_log,
        )
        rows.append((sample.name, rep.verdict, rep.n_reads, rep.report_txt))

    summary = out_root / "fastq_qc_summary.tsv"
    with open(summary, "w") as handle:
        handle.write("sample\tverdict\tn_reads\treport_txt\n")
        for row in rows:
            handle.write("\t".join(str(v) for v in row) + "\n")

    flagged = [name for name, verdict, _, _ in rows if str(verdict).upper() not in {"PASS", "OK", "GOOD"}]
    app.add_log(f"[FQ-QC] {len(rows)} samples done; summary: {summary}")
    if flagged:
        app.add_log(f"[FQ-QC] Not marked Pass: {', '.join(flagged)}", warn=True)
    app._fq_qc_summary = str(summary)


def page_alignment(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_alignment"):
        dpg.add_text("\nAlignment", indent=10)
        dpg.add_spacer(height=10)

        # Platform selector
        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            dpg.add_text("Platform:")
            dpg.add_combo(
                items=["illumina", "ont", "hifi", "pb"],
                default_value="illumina",
                width=180,
                tag="aln_platform",
            )

        # Reference section
        with dpg.collapsing_header(label="Reference", parent=parent, default_open=True):
            dpg.add_text(
                "For ONT/PB: select FASTA or .mmi\n"
                "For Illumina: select bowtie2 prefix base path (no suffix)."
            )
            _file_input_row(
                "Reference (.fa/.mmi or bt2 prefix)",
                "aln_reference",
                parent,
                (".fa", ".fasta", ".fna", ".mmi", ".*"),
                app=app,
            )

        # Reads section
        with dpg.collapsing_header(label="Reads", parent=parent, default_open=True) as reads_header:
            _reads_source_block(app, reads_header, "aln")
            _file_input_row(
                "Reads #1 (R1 or single):",
                "aln_r1",
                reads_header,
                (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".*"),
                app=app,
            )
            _file_input_row(
                "Reads #2 (R2, optional):",
                "aln_r2",
                reads_header,
                (".fastq", ".fq", ".fastq.gz", ".fq.gz", ".*"),
                app=app,
            )

        # Output dir
        _dir_input_row("Output dir (optional):", "aln_out", parent, app=app)

        dpg.add_spacer(height=6)

        # Threads + options
        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            dpg.add_text("Threads")

            aln_threads = dpg.add_input_int(
                tag="aln_threads",
                default_value=4,          # safer default
                min_value=1,
                max_value=64,
                min_clamped=True,
                max_clamped=True,
                width=100,
            )
            with dpg.tooltip(aln_threads):
                dpg.add_text(
                    "Number of CPU threads used by the aligner.\n"
                    "- Higher = faster but uses more CPU/RAM.\n"
                    "- For ONT on laptops: 2–4 is usually safer.\n"
                    "- For strong servers: 8–16 is often fine."
                )

            save_sam = dpg.add_checkbox(label="Save SAM", tag="aln_save_sam")
            with dpg.tooltip(save_sam):
                dpg.add_text(
                    "If enabled, also write a SAM file in addition to BAM.\n"
                    "This is mainly useful for debugging and will use extra disk."
                )

            dpg.add_text(
                "Duplicates are marked in 'Preprocess (samtools)'.",
                color=(150, 150, 150),
            )

        # Read Group
        with dpg.collapsing_header(label="Read Group (optional)", parent=parent, default_open=False):
            for k in ("ID", "SM", "LB", "PL", "PU"):
                with dpg.group(horizontal=True, horizontal_spacing=8):
                    dpg.add_text(k)
                    dpg.add_input_text(tag=f"aln_rg_{k}", width=240)

        dpg.add_spacer(height=8)

        # Run button + spinner
        with dpg.group(parent=parent, horizontal=True, horizontal_spacing=12):
            btn_aln = dpg.add_button(
                tag="btn_aln_run",
                label="Run Alignment",
                width=200,
                height=36,
                callback=lambda: _on_run_alignment(app),
            )
            with dpg.tooltip(btn_aln):
                dpg.add_text(
                    "Align reads to the selected reference.\n"
                    "If successful, BAM/BAI and basic stats\n"
                    "will be written to the output folder and Log."
                )

            dpg.add_loading_indicator(
                tag="aln_spinner",
                radius=6,
                style=2,
                show=False,
            )

    return "page_alignment"

def _bt2_prefix_exists(prefix: str) -> bool:
    p = Path(prefix)
    suff = [".1.bt2", ".2.bt2", ".3.bt2", ".4.bt2", ".rev.1.bt2", ".rev.2.bt2"]
    return all((p.parent / (p.name + s)).exists() for s in suff)

def _resolve_reference_for_alignment(ref: str, platform: str):
    if not ref:
        return None
    p = Path(ref)
    plat = (platform or "illumina").lower()

    if plat in {"ont", "hifi", "pb"}:
        if p.suffix.lower() in {".fa", ".fasta", ".fna", ".mmi"} and p.exists():
            return str(p)
        return None

    if _bt2_prefix_exists(ref):
        return ref

    if p.suffix.lower() in {".fa", ".fasta", ".fna"} and p.exists():
        cand = [
            str(p.with_suffix("")),
            str((p.parent / (p.stem + "_bt2")).resolve()),
        ]
        for c in cand:
            if _bt2_prefix_exists(c):
                return c
        return None

    return None


def _on_run_alignment(app):
    import traceback
    try:
        if not _HAS_PRE:
            app.add_log(
                "[ALN] Preanalysis modules not available in environment.",
                error=True,
            )
            return

        dpg.configure_item("aln_spinner", show=True)
        dpg.configure_item("btn_aln_run", enabled=False)

        ref_in = dpg.get_value("input_aln_reference")
        r1 = dpg.get_value("input_aln_r1")
        r2 = dpg.get_value("input_aln_r2") or None
        platform = (dpg.get_value("aln_platform") or "illumina").lower()
        threads = dpg.get_value("aln_threads") or 8
        save_sam = bool(dpg.get_value("aln_save_sam"))
        # The aligner writes sorted BAMs only; duplicate marking is a
        # separate step (Preprocess (samtools) page).
        markdup = False

        out_dir_ui = dpg.get_value("input_aln_out") or ""
        if out_dir_ui and not Path(out_dir_ui).exists():
            try:
                Path(out_dir_ui).mkdir(parents=True, exist_ok=True)
            except Exception as e:
                app.add_log(
                    f"[ALN] Could not create output dir '{out_dir_ui}': {e}",
                    warn=True,
                )
                out_dir_ui = ""

        if r1 and Path(r1).exists():
            default_out = str(Path(r1).parent)
        else:
            default_out = app.workspace_dir
        out_dir = out_dir_ui or default_out

        app.add_log(
            f"[ALN] START | ref='{ref_in}' | r1='{r1}' | r2='{r2}' | "
            f"platform={platform} | threads={threads} | out='{out_dir}'"
        )

        ref_resolved = _resolve_reference_for_alignment(ref_in, platform)
        if not ref_resolved:
            app.add_log(
                "[ALN] Select a valid reference (.fa/.mmi or bowtie2 prefix).",
                warn=True,
            )
            return

        samples = _gui_samples("aln", platform)
        if samples is not None:
            sample_out = out_dir_ui or str(Path(samples[0].reads1).parent.parent / "alignment")
            _run_alignment_samples(
                app, samples, ref_resolved, platform, threads,
                save_sam, markdup, sample_out,
            )
            return

        r1_ok = bool(r1) and Path(r1).is_file()
        r2_ok = bool(r2) and Path(r2).is_file()
        app.add_log(
            f"[ALN] DEBUG reads: R1 exists={r1_ok} | R2 exists={r2_ok}"
        )

        if not r1_ok:
            app.add_log(
                "[ALN] Select valid FASTQ reads (R1).",
                warn=True,
            )
            return
        if r2 and not r2_ok:
            app.add_log(
                "[ALN] R2 not found or unreadable; continuing as single-end.",
                warn=True,
            )
            r2 = None

        def _sample_prefix_from_r1(p: str) -> str:
            name = Path(p).name
            if name.endswith(".gz"):
                name = name[:-3]
            for ext in (".fastq", ".fq"):
                if name.endswith(ext):
                    name = name[: -len(ext)]
            for tag in ("_R1", ".R1"):
                if name.endswith(tag):
                    name = name[: -len(tag)]
            return name

        base_prefix = _sample_prefix_from_r1(r1)
        out_prefix = (
            f"{base_prefix}.minimap2"
            if platform in {"ont", "hifi", "pb"}
            else f"{base_prefix}.bowtie2"
        )

        rg = {}
        for k in ("ID", "SM", "LB", "PL", "PU"):
            v = dpg.get_value(f"aln_rg_{k}")
            if v:
                rg[k] = v

        aln = Aligner(logger=app.add_log, workspace=app.workspace_dir)

        if platform in {"ont", "hifi", "pb"}:
            preset = (
                "map-ont"
                if platform == "ont"
                else ("map-hifi" if platform == "hifi" else "map-pb")
            )
            reads = [r1] if not r2 else [r1, r2]
            res = aln.minimap2(
                ref_resolved,
                reads,
                preset=preset,
                threads=threads,
                read_group=rg or None,
                save_sam=save_sam,
                mark_duplicates=markdup,
                out_dir=out_dir,
                out_prefix=out_prefix,
            )
        else:
            res = aln.bowtie2(
                ref_resolved,
                r1,
                r2,
                threads=threads,
                read_group=rg or None,
                save_sam=save_sam,
                mark_duplicates=markdup,
                out_dir=out_dir,
                out_prefix=out_prefix,
            )

        # Log summary instead of using a Result window
        app.add_log(f"[ALN] Tool: {res.tool}")
        if res.sam:
            app.add_log(f"[ALN] SAM: {res.sam}")
        app.add_log(f"[ALN] BAM: {res.bam}")
        app.add_log(f"[ALN] BAI: {res.bai}")
        app.add_log(f"[ALN] flagstat: {res.flagstat}")
        app.add_log(f"[ALN] Elapsed: {res.elapsed_sec:.1f} sec")
        app.add_log(
            f"[ALN] Output folder: {Path(res.bam).parent}"
        )
        app.add_log("[ALN] Alignment finished.")

    except Exception as e:
        app.add_log(f"[ALN] ERROR: {e}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("aln_spinner", show=False)
        dpg.configure_item("btn_aln_run", enabled=True)


def _run_alignment_samples(app, samples, reference, platform, threads,
                           save_sam, markdup, out_dir):
    """Align every sample; each BAM gets a read group named after its sample."""
    Path(out_dir).mkdir(parents=True, exist_ok=True)
    aln = Aligner(logger=app.add_log, workspace=app.workspace_dir)
    long_reads = platform in {"ont", "hifi", "pb"}
    rg_platform = "ONT" if platform == "ont" else ("PACBIO" if long_reads else "ILLUMINA")
    bams = []

    for i, sample in enumerate(samples, start=1):
        app.add_log(f"[ALN] Sample {i}/{len(samples)}: {sample.name}")
        read_group = {"ID": sample.name, "SM": sample.name, "PL": rg_platform}
        if long_reads:
            preset = "map-ont" if platform == "ont" else ("map-hifi" if platform == "hifi" else "map-pb")
            reads = [sample.reads1] + ([sample.reads2] if sample.reads2 else [])
            res = aln.minimap2(
                reference, reads, preset=preset, threads=threads,
                read_group=read_group, save_sam=save_sam,
                mark_duplicates=markdup, out_dir=out_dir,
                out_prefix=f"{sample.name}.minimap2",
            )
        else:
            res = aln.bowtie2(
                reference, sample.reads1, sample.reads2, threads=threads,
                read_group=read_group, save_sam=save_sam,
                mark_duplicates=markdup, out_dir=out_dir,
                out_prefix=f"{sample.name}.bowtie2",
            )
        bams.append(res.bam)

    bam_list = Path(out_dir) / "bams.list"
    bam_list.write_text("".join(f"{bam}\n" for bam in bams))
    app._aln_bam_list = str(bam_list)
    app.add_log(f"[ALN] {len(bams)} samples aligned into {out_dir}")
    app.add_log(f"[ALN] BAM list for variant calling: {bam_list}")


def page_preprocess_samtools(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_pre_sam"):
        dpg.add_text(
            "\nClean BAM from SAM/BAM: sort / fixmate / markdup / index + QC reports",
            indent=10,
        )
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                bam_btn = dpg.add_button(
                    label="Choose SAM/BAM",
                    callback=lambda: dpg.show_item("file_dialog_bam"),
                    width=220,
                    tag="tooltip_bam_sam",
                )
                app._secondary_buttons.append(bam_btn)
                dpg.add_text("No file", tag="sam_bam_path_lbl", wrap=500)

            with dpg.group():
                app.sam_threads = dpg.add_input_int(
                    label="Threads",
                    width=220,
                    default_value=4,
                    min_value=1,
                    min_clamped=True,
                )
                app._inputs.append(app.sam_threads)

                app.sam_remove_dups = dpg.add_checkbox(
                    label="Remove duplicates (instead of marking)",
                    default_value=False,
                )
                app._inputs.append(app.sam_remove_dups)

                app.sam_compute_stats = dpg.add_checkbox(
                    label="Compute QC reports (flagstat/stats/idxstats/depth)",
                    default_value=True,
                )
                app._inputs.append(app.sam_compute_stats)

                dpg.add_spacer(height=6)
                app.sam_out_prefix = dpg.add_input_text(
                    label="Output prefix (optional)",
                    hint="Leave empty to auto-generate next to the input file",
                    width=320,
                )
                app._inputs.append(app.sam_out_prefix)

                dpg.add_spacer(height=12)
                run_sam = dpg.add_button(
                    tag="btn_sam_preprocess",
                    label="Run samtools preprocess",
                    callback=lambda: _on_run_sam_preprocess(app),
                    width=240,
                    height=38,
                )
                app._primary_buttons.append(run_sam)

                with dpg.tooltip(run_sam):
                    dpg.add_text(
                        "Run samtools pipeline to clean the BAM: sort, fixmate, "
                        "mark or remove duplicates, index and generate QC reports."
                    )

                dpg.add_loading_indicator(
                    tag="sam_pre_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_pre_sam"


def _on_run_sam_preprocess(app):
    dpg.configure_item("sam_pre_spinner", show=True)
    dpg.configure_item("btn_sam_preprocess", enabled=False)

    try:
        app.run_samtools_preprocess()
    except Exception as exc:
        app.add_log(f"[SAMTOOLS] Error during preprocess: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("sam_pre_spinner", show=False)
        dpg.configure_item("btn_sam_preprocess", enabled=True)


def page_variant_calling(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_vc"):
        dpg.add_text("\nCall variants with bcftools mpileup + call", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                b1 = dpg.add_button(
                    label="Choose BAM (single)",
                    callback=lambda: dpg.show_item("file_dialog_bam_vc"),
                    width=220,
                    tag="tooltip_bam_vc",
                )
                app._secondary_buttons.append(b1)
                dpg.add_text("", tag="vc_bam_path_lbl", wrap=500)

                dpg.add_spacer(height=6)
                b2 = dpg.add_button(
                    label="Choose BAM-list (.list)",
                    callback=lambda: dpg.show_item("file_dialog_bamlist"),
                    width=220,
                    tag="tooltip_bamlist_vc",
                )
                app._secondary_buttons.append(b2)
                dpg.add_text("", tag="vc_bamlist_path_lbl", wrap=500)

                dpg.add_spacer(height=6)
                fa_btn = dpg.add_button(
                    label="Choose reference FASTA",
                    callback=lambda: dpg.show_item("file_dialog_fasta"),
                    width=220,
                    tag="tooltip_fa_vc",
                )
                app._secondary_buttons.append(fa_btn)
                dpg.add_text("", tag="vc_ref_path_lbl", wrap=500)

                dpg.add_spacer(height=6)
                reg_btn2 = dpg.add_button(
                    label="Choose regions BED (optional)",
                    callback=lambda: dpg.show_item("file_dialog_blacklist"),
                    width=220,
                    tag="tooltip_reg_vc",
                )
                app._secondary_buttons.append(reg_btn2)
                dpg.add_text("", tag="vc_regions_path_lbl", wrap=500)

            with dpg.group():
                app.vc_threads = dpg.add_input_int(
                    label="Threads",
                    width=220,
                    default_value=4,
                    min_value=1,
                    min_clamped=True,
                )
                app._inputs.append(app.vc_threads)

                app.vc_ploidy = dpg.add_input_int(
                    label="Ploidy",
                    width=220,
                    default_value=2,
                    min_value=1,
                    min_clamped=True,
                    tag="tooltip_ploidy",
                )
                app._inputs.append(app.vc_ploidy)

                app.vc_min_bq = dpg.add_input_int(
                    label="Min BaseQ",
                    width=220,
                    default_value=20,
                    min_value=0,
                    min_clamped=True,
                    tag="tooltip_bq",
                )
                app._inputs.append(app.vc_min_bq)

                app.vc_min_mq = dpg.add_input_int(
                    label="Min MapQ",
                    width=220,
                    default_value=20,
                    min_value=0,
                    min_clamped=True,
                    tag="tooltip_mq",
                )
                app._inputs.append(app.vc_min_mq)

                dpg.add_spacer(height=6)
                app.vc_out_prefix = dpg.add_input_text(
                    label="Output prefix (optional)",
                    hint="Leave empty to auto-generate next to the BAM",
                    width=320,
                )
                app._inputs.append(app.vc_out_prefix)

                dpg.add_spacer(height=6)
                app.vc_split_after = dpg.add_checkbox(
                    label="Split VCF by variant type (SNPs / INDELs)",
                    default_value=False,
                    tag="vc_split_after_calling",
                )
                app._inputs.append(app.vc_split_after)

                dpg.add_spacer(height=12)
                run_vc = dpg.add_button(
                    tag="btn_vc_call",
                    label="Call variants (bcftools)",
                    callback=lambda: _on_run_variant_calling(app),
                    width=240,
                    height=38,
                )
                app._primary_buttons.append(run_vc)

                with dpg.tooltip(run_vc):
                    dpg.add_text(
                        "Run bcftools mpileup + call on the selected BAM/BAM-list "
                        "to generate a VCF file (optionally split into SNPs / INDELs)."
                    )

                dpg.add_loading_indicator(
                    tag="vc_call_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_vc"


def _on_run_variant_calling(app):
    dpg.configure_item("vc_call_spinner", show=True)
    dpg.configure_item("btn_vc_call", enabled=False)

    try:
        app.run_variant_calling()
    except Exception as exc:
        app.add_log(f"[VC] Error during variant calling: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("vc_call_spinner", show=False)
        dpg.configure_item("btn_vc_call", enabled=True)


def page_preprocess_bcftools(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_pre_bcf"):
        dpg.add_text("\nNormalize / split multiallelic / sort / filter / set IDs (bcftools)", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                vcf_btn_bcf = dpg.add_button(
                    label="Choose a VCF file",
                    callback=lambda: dpg.show_item("file_dialog_vcf"),
                    width=220,
                    tag="tooltip_vcf_bcf",
                )
                app._secondary_buttons.append(vcf_btn_bcf)
                dpg.add_text("", tag="bcf_vcf_path_lbl", wrap=500)

                dpg.add_spacer(height=6)
                fasta_btn = dpg.add_button(
                    label="Choose reference FASTA (for left-align)",
                    callback=lambda: dpg.show_item("file_dialog_fasta"),
                    width=220,
                    tag="tooltip_fa_bcf",
                )
                app._secondary_buttons.append(fasta_btn)
                dpg.add_text("", tag="bcf_ref_path_lbl", wrap=500)

                dpg.add_spacer(height=6)
                reg_btn = dpg.add_button(
                    label="Choose regions BED (optional)",
                    callback=lambda: dpg.show_item("file_dialog_blacklist"),
                    width=220,
                    tag="tooltip_reg_bcf",
                )
                app._secondary_buttons.append(reg_btn)
                dpg.add_text("", tag="bcf_regions_path_lbl", wrap=500)

            with dpg.group():
                app.bcf_split = dpg.add_checkbox(label="Split multiallelic", default_value=True)
                app._inputs.append(app.bcf_split)

                app.bcf_left = dpg.add_checkbox(label="Left-align indels (needs FASTA)", default_value=True)
                app._inputs.append(app.bcf_left)

                app.bcf_sort = dpg.add_checkbox(label="Sort", default_value=True)
                app._inputs.append(app.bcf_sort)

                app.bcf_setid = dpg.add_checkbox(label="Set ID to CHR:POS:REF:ALT", default_value=True)
                app._inputs.append(app.bcf_setid)

                app.bcf_compr = dpg.add_checkbox(label="Compress output (.vcf.gz)", default_value=True)
                app._inputs.append(app.bcf_compr)

                app.bcf_index = dpg.add_checkbox(label="Index output (tabix)", default_value=True)
                app._inputs.append(app.bcf_index)

                app.bcf_rmflt = dpg.add_checkbox(label="Keep only PASS (remove filtered)", default_value=False)
                app._inputs.append(app.bcf_rmflt)

                app.bcf_filltags = dpg.add_checkbox(
                    label="Fill tags (AC, AN, AF, MAF, HWE) before filtering",
                    default_value=True,
                )
                app._inputs.append(app.bcf_filltags)

                dpg.add_spacer(height=6)
                app.bcf_filter_expr = dpg.add_input_text(
                    label="bcftools filter expression (optional)",
                    hint="Example: QUAL>=30 && INFO/DP>=10",
                    width=320,
                )
                app._inputs.append(app.bcf_filter_expr)

                dpg.add_spacer(height=6)
                app.bcf_out_prefix = dpg.add_input_text(
                    label="Output prefix (optional)",
                    hint="Leave empty to auto-generate next to the input file",
                    width=320,
                )
                app._inputs.append(app.bcf_out_prefix)

                dpg.add_spacer(height=6)
                app.bcf_make_snps = dpg.add_checkbox(label="Produce SNP-only VCF", default_value=False)
                app._inputs.append(app.bcf_make_snps)

                app.bcf_make_svs = dpg.add_checkbox(label="Produce SV-only VCF", default_value=False)
                app._inputs.append(app.bcf_make_svs)

                dpg.add_spacer(height=12)
                run_bcf = dpg.add_button(
                    tag="btn_bcf_pre",
                    label="Run bcftools preprocess",
                    callback=lambda: _on_run_bcftools_preprocess(app),
                    width=240,
                    height=38,
                )
                app._primary_buttons.append(run_bcf)

                with dpg.tooltip(run_bcf):
                    dpg.add_text(
                        "Normalize and clean the selected VCF using bcftools "
                        "(split multiallelic, left-align, sort, filter, compress, index)."
                    )

                dpg.add_loading_indicator(
                    tag="bcf_pre_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_pre_bcf"


def _on_run_bcftools_preprocess(app):
    dpg.configure_item("bcf_pre_spinner", show=True)
    dpg.configure_item("btn_bcf_pre", enabled=False)

    try:
        app.run_bcftools_preprocess()
    except Exception as exc:
        app.add_log(f"[BCF] Error during bcftools preprocess: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("bcf_pre_spinner", show=False)
        dpg.configure_item("btn_bcf_pre", enabled=True)


def page_check_vcf(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_check_vcf"):
        dpg.add_text("\nCheck VCF quality before conversion/analysis", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            # -------- LEFT: file selectors --------
            with dpg.group():
                vcf_btn_qc = dpg.add_button(
                    label="Choose a VCF file",
                    callback=lambda: dpg.show_item("file_dialog_vcf"),
                    width=220,
                    tag="btn_qc_vcf",
                )
                app._secondary_buttons.append(vcf_btn_qc)
                dpg.add_text("", tag="qc_vcf_path_lbl", wrap=500)

                with dpg.tooltip(vcf_btn_qc):
                    dpg.add_text("Main VCF file to be checked for basic quality issues.")

                dpg.add_spacer(height=6)
                vcf_btn_qc2 = dpg.add_button(
                    label="Choose another VCF (optional)",
                    callback=lambda: dpg.show_item("file_dialog_vcf2"),
                    width=220,
                    tag="btn_qc_vcf2",
                )
                app._secondary_buttons.append(vcf_btn_qc2)
                dpg.add_text("", tag="qc_vcf2_path_lbl", wrap=500)

                with dpg.tooltip(vcf_btn_qc2):
                    dpg.add_text("Optional second VCF to compare against the first one.")

                dpg.add_spacer(height=6)
                bl_btn = dpg.add_button(
                    label="Choose blacklist BED (optional)",
                    callback=lambda: dpg.show_item("file_dialog_blacklist"),
                    width=220,
                    tag="btn_qc_bl",
                )
                app._secondary_buttons.append(bl_btn)
                dpg.add_text("", tag="qc_bl_path_lbl", wrap=500)

                with dpg.tooltip(bl_btn):
                    dpg.add_text("Optional BED file with regions to be treated as blacklist.")

            # -------- RIGHT: options + run --------
            with dpg.group():
                app.deep_scan = dpg.add_checkbox(
                    label="Deep scan",
                    default_value=False,
                    tag="qc_deep_scan",
                )
                app._inputs.append(app.deep_scan)

                with dpg.tooltip(app.deep_scan):
                    dpg.add_text(
                        "If enabled, performs more detailed checks (slower but more thorough)."
                    )

                dpg.add_spacer(height=12)

                run_qc_btn = dpg.add_button(
                    label="Run Quality Check",
                    tag="btn_run_vcf_qc",
                    callback=lambda: _on_run_vcf_qc(app),
                    width=200,
                    height=36,
                )
                app._primary_buttons.append(run_qc_btn)

                with dpg.tooltip(run_qc_btn):
                    dpg.add_text(
                        "Run bcftools-based quality checks on the selected VCF file(s)."
                    )

                dpg.add_loading_indicator(
                    tag="vcf_qc_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_check_vcf"


def _on_run_vcf_qc(app):
    """Wrapper to show loader while VCF QC is running."""
    dpg.configure_item("vcf_qc_spinner", show=True)
    dpg.configure_item("btn_run_vcf_qc", enabled=False)

    try:
        app.run_vcf_qc()
    except Exception as exc:
        app.add_log(f"[VCF-QC] Error during quality check: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("vcf_qc_spinner", show=False)
        dpg.configure_item("btn_run_vcf_qc", enabled=True)


def page_convert_plink(app, parent):
    if app is None:
        raise ValueError("app must not be None in page_convert_plink")

    with dpg.group(parent=parent, show=False, tag="page_plink"):
        dpg.add_text(
            "\nConvert a VCF file into PLINK BED and apply MAF/missing genotype filters.",
            indent=10,
        )
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                dpg.add_text("Select files:", indent=0)

                vcf = dpg.add_button(
                    label="Choose a VCF file",
                    callback=lambda: dpg.show_item("file_dialog_vcf"),
                    width=220,
                    tag="btn_plink_vcf",
                )
                app._secondary_buttons.append(vcf)
                dpg.add_text("", tag="conv_vcf_path_lbl", wrap=500)

                with dpg.tooltip(vcf):
                    dpg.add_text("Main VCF file that will be converted to PLINK BED.")

                dpg.add_spacer(height=6)
                variant_ids = dpg.add_button(
                    label="Choose IDs file (optional)",
                    callback=lambda: dpg.show_item("file_dialog_variants"),
                    width=220,
                    tag="btn_plink_ids",
                )
                app._secondary_buttons.append(variant_ids)
                dpg.add_text("", tag="ids_path_lbl", wrap=500)

                with dpg.tooltip(variant_ids):
                    dpg.add_text(
                        "Optional list of variant IDs to keep during conversion."
                    )

            with dpg.group():
                dpg.add_text("Apply filters:", indent=0)

                maf_input = dpg.add_input_float(
                    label="Minor allele frequency (MAF)",
                    width=220,
                    default_value=0.05,
                    step=0.005,
                    tag="plink_maf_input",
                )
                app._inputs.append(maf_input)

                with dpg.tooltip(maf_input):
                    dpg.add_text(
                        "Variants with MAF below this threshold will be removed."
                    )

                dpg.add_spacer(height=6)
                geno_input = dpg.add_input_float(
                    label="Missing genotype rate",
                    width=220,
                    default_value=0.10,
                    step=0.005,
                    tag="plink_missing_input",
                )
                app._inputs.append(geno_input)

                with dpg.tooltip(geno_input):
                    dpg.add_text(
                        "Variants with missing genotype rate above this value are filtered out."
                    )

                dpg.add_spacer(height=14)
                convert_btn = dpg.add_button(
                    tag="convert_vcf_btn",
                    label="Convert VCF",
                    callback=app.convert_vcf,
                    width=160,
                    height=36,
                    enabled=True,
                )

                app._primary_buttons.append(convert_btn)

                with dpg.tooltip(convert_btn):
                    dpg.add_text(
                        "Convert the selected VCF to PLINK BED applying the filters above."
                    )

                dpg.add_loading_indicator(
                    tag="plink_convert_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_plink"


def _on_convert_vcf(app, sender, app_data, user_data):
    """Wrapper to run app.convert_vcf with UI feedback (spinner + button disable)."""
    try:
        dpg.configure_item("plink_convert_spinner", show=True)
        dpg.configure_item("convert_vcf_btn", enabled=False)
    except Exception:
        pass

    try:
        if app is None:
            raise RuntimeError("app is None in _on_convert_vcf")

        if not hasattr(app, "convert_vcf"):
            raise AttributeError("App object has no method 'convert_vcf'")

        app.convert_vcf(sender, app_data, user_data)

    except Exception as exc:
        msg = f"[PLINK] Error while converting VCF: {exc}"

        if app is not None and hasattr(app, "add_log"):
            try:
                app.add_log(msg, error=True)
                app.add_log(traceback.format_exc(), error=True)
            except Exception:
                print(msg)
                print(traceback.format_exc())
        else:
            print(msg)
            print(traceback.format_exc())

    finally:
        try:
            dpg.configure_item("plink_convert_spinner", show=False)
            dpg.configure_item("convert_vcf_btn", enabled=True)
        except Exception:
            pass

def page_ld_analysis(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_ld"):
        dpg.add_text("\nLD analysis: LD decay, LD heatmap, and diversity metrics", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            # LEFT: input files
            with dpg.group():
                dpg.add_text("Input files", color=(200, 220, 200))
                dpg.add_spacer(height=6)

                btn_bed = dpg.add_button(
                    label="Choose PLINK BED",
                    callback=lambda: dpg.show_item("file_dialog_bed"),
                    width=220,
                    tag="ld_btn_bed",
                )
                app._secondary_buttons.append(btn_bed)
                dpg.add_text("", tag="ld_bed_path_lbl", wrap=520)

                with dpg.tooltip(btn_bed):
                    dpg.add_text("PLINK BED/BIM/FAM set that will be used for LD analysis.")

                dpg.add_spacer(height=6)
                btn_vcf = dpg.add_button(
                    label="Choose VCF (optional)",
                    callback=lambda: dpg.show_item("file_dialog_vcf"),
                    width=220,
                    tag="ld_btn_vcf",
                )
                app._secondary_buttons.append(btn_vcf)
                dpg.add_text("", tag="ld_vcf_path_lbl", wrap=520)

                with dpg.tooltip(btn_vcf):
                    dpg.add_text("Optional VCF file; used only for some plots if provided.")

                dpg.add_spacer(height=6)
                app.ld_region = dpg.add_input_text(
                    label="Region (optional)",
                    hint="chr:start-end (e.g., 1:1000000-2000000)",
                    width=320,
                    tag="ld_region_input",
                )
                app._inputs.append(app.ld_region)

                with dpg.tooltip(app.ld_region):
                    dpg.add_text("Restrict LD analysis to this genomic interval if desired.")

            # RIGHT: options
            with dpg.group():
                dpg.add_text("Options", color=(200, 220, 200))
                dpg.add_spacer(height=6)

                app.ld_window_kb = dpg.add_input_int(
                    label="LD window (kb)",
                    default_value=500,
                    min_value=1,
                    min_clamped=True,
                    width=220,
                    tag="ld_window_kb_input",
                )
                app._inputs.append(app.ld_window_kb)

                with dpg.tooltip(app.ld_window_kb):
                    dpg.add_text("Physical window (in kb) around each SNP for LD calculation.")

                app.ld_window_snp = dpg.add_input_int(
                    label="LD window size (SNPs)",
                    default_value=5000,
                    min_value=10,
                    min_clamped=True,
                    width=220,
                    tag="ld_window_snp_input",
                )
                app._inputs.append(app.ld_window_snp)

                with dpg.tooltip(app.ld_window_snp):
                    dpg.add_text("Maximum number of SNPs considered in the LD window.")

                app.ld_max_kb = dpg.add_input_int(
                    label="Max distance (kb)",
                    default_value=1000,
                    min_value=1,
                    min_clamped=True,
                    width=220,
                    tag="ld_max_kb_input",
                )
                app._inputs.append(app.ld_max_kb)

                with dpg.tooltip(app.ld_max_kb):
                    dpg.add_text("Pairs of SNPs farther than this distance are ignored.")

                app.ld_min_r2 = dpg.add_input_float(
                    label="Min r²",
                    default_value=0.1,
                    min_value=0.0,
                    max_value=1.0,
                    min_clamped=True,
                    max_clamped=True,
                    step=0.05,
                    width=220,
                    tag="ld_min_r2_input",
                )
                app._inputs.append(app.ld_min_r2)

                with dpg.tooltip(app.ld_min_r2):
                    dpg.add_text("Only SNP pairs with r² at or above this threshold are kept.")

                dpg.add_spacer(height=6)
                app.ld_do_decay = dpg.add_checkbox(
                    label="Compute LD decay",
                    default_value=True,
                    tag="ld_decay_checkbox",
                )
                app._inputs.append(app.ld_do_decay)

                with dpg.tooltip(app.ld_do_decay):
                    dpg.add_text("Generate LD decay curves across distance.")

                app.ld_do_heatmap = dpg.add_checkbox(
                    label="LD heatmap",
                    default_value=True,
                    tag="ld_heatmap_checkbox",
                )
                app._inputs.append(app.ld_do_heatmap)

                with dpg.tooltip(app.ld_do_heatmap):
                    dpg.add_text("Produce LD heatmap figures for the selected region.")

                app.ld_do_div = dpg.add_checkbox(
                    label="Diversity metrics",
                    default_value=True,
                    tag="ld_div_checkbox",
                )
                app._inputs.append(app.ld_do_div)

                with dpg.tooltip(app.ld_do_div):
                    dpg.add_text("Compute nucleotide diversity and related metrics.")

                dpg.add_spacer(height=12)
                run_btn = dpg.add_button(
                    label="Run LD analysis",
                    tag="ld_run_btn",
                    callback=_on_run_ld_analysis,
                    user_data={"app": app},
                    width=240,
                    height=38,
                )

                app._primary_buttons.append(run_btn)

                with dpg.tooltip(run_btn):
                    dpg.add_text(
                        "Start LD analysis. If everything is OK, summary files and plots "
                        "will appear in the chosen output directory."
                    )

                dpg.add_loading_indicator(
                    tag="ld_run_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

    return "page_ld"


def _on_run_ld_analysis(sender, app_data, user_data):
    """
    Callback for 'Run LD analysis' button.
    user_data: {"app": app}
    """
    app = None
    if isinstance(user_data, dict):
        app = user_data.get("app")

    if app is None:
        print("[LD] ERROR: app is None in _on_run_ld_analysis")
        return

    try:
        dpg.configure_item("ld_run_spinner", show=True)
        dpg.configure_item("ld_run_btn", enabled=False)
    except Exception:
        pass

    try:
        app.run_ld_analysis(sender, app_data)
    except Exception as exc:
        try:
            app.add_log(f"[LD] Error while running LD analysis: {exc}", error=True)
            app.add_log(traceback.format_exc(), error=True)
        except Exception:
            print(f"[LD] Error while running LD analysis: {exc}")
            print(traceback.format_exc())
    finally:
        try:
            dpg.configure_item("ld_run_spinner", show=False)
            dpg.configure_item("ld_run_btn", enabled=True)
        except Exception:
            pass


def page_gwas(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_gwas"):
        dpg.add_text("\nStart GWAS Analysis", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            # LEFT: file inputs
            with dpg.group():
                geno = dpg.add_button(
                    label="Choose a BED file",
                    callback=lambda: dpg.show_item("file_dialog_bed"),
                    width=220,
                    tag="gwas_btn_bed",
                )
                app._secondary_buttons.append(geno)
                dpg.add_text("", tag="gwas_bed_path_lbl", wrap=500)

                with dpg.tooltip(geno):
                    dpg.add_text("Genotype PLINK files (BED/BIM/FAM) used as GWAS input.")

                dpg.add_spacer(height=6)
                pheno = dpg.add_button(
                    label="Choose a phenotype file",
                    callback=lambda: dpg.show_item("file_dialog_pheno"),
                    width=220,
                    tag="gwas_btn_pheno",
                )
                app._secondary_buttons.append(pheno)
                dpg.add_text("", tag="gwas_pheno_path_lbl", wrap=500)

                with dpg.tooltip(pheno):
                    dpg.add_text("Phenotype file (one or more traits) for the samples.")

                dpg.add_spacer(height=6)
                cov_file = dpg.add_button(
                    label="Choose covariate file (optional)",
                    callback=lambda: dpg.show_item("file_dialog_cov"),
                    width=220,
                    tag="gwas_btn_cov",
                )
                app._secondary_buttons.append(cov_file)
                dpg.add_text("", tag="gwas_cov_path_lbl", wrap=500)

                with dpg.tooltip(cov_file):
                    dpg.add_text("Optional covariates (e.g. PCs, batch, environment).")

                dpg.add_spacer(height=6)
                kin_file = dpg.add_button(
                    label="Choose kinship file (optional)",
                    callback=lambda: dpg.show_item("file_dialog_kinship"),
                    width=220,
                    tag="gwas_btn_kin",
                )
                app._secondary_buttons.append(kin_file)
                dpg.add_text("", tag="gwas_kinship_path_lbl", wrap=500)

                with dpg.tooltip(kin_file):
                    dpg.add_text("Pre-computed kinship/GRM matrix for mixed models.")

                dpg.add_spacer(height=6)
                kin_compute = dpg.add_button(
                    label="Compute kinship from BED",
                    callback=lambda: app.compute_kinship_from_bed(),
                    width=220,
                    tag="gwas_btn_compute_kin",
                )
                app._secondary_buttons.append(kin_compute)

                with dpg.tooltip(kin_compute):
                    dpg.add_text("Estimate kinship matrix directly from the selected BED.")

                dpg.add_spacer(height=8)
                anno_btn = dpg.add_button(
                    label="Choose GTF/GFF annotation",
                    callback=lambda: dpg.show_item("file_dialog_gtf"),
                    width=220,
                    tag="gwas_btn_gtf",
                )
                app._secondary_buttons.append(anno_btn)
                dpg.add_text("", tag="gwas_gtf_path_lbl", wrap=500)

                with dpg.tooltip(anno_btn):
                    dpg.add_text("Genome annotation file for mapping SNPs to genes.")

            # RIGHT: options and run
            with dpg.group():
                app.gwas_combo = dpg.add_combo(
                    label="Analysis Algorithms",
                    items=[
                        "FaST-LMM",
                        "FarmCPU",
                        "Linear regression",
                        "Ridge Regression",
                        "Random Forest (AI)",
                        "XGBoost (AI)",
                        "GLM (PLINK2)",
                        "SAIGE (mixed model)",
                    ],
                    width=260,
                    default_value="FaST-LMM",
                    tag="gwas_algorithm_combo",
                    callback=_on_gwas_algorithm_changed,
                )
                app._inputs.append(app.gwas_combo)

                with dpg.tooltip(app.gwas_combo):
                    dpg.add_text("Choose the GWAS method to run on the selected data.")

                dpg.add_spacer(height=6)
                app.gwas_n_pcs = dpg.add_input_int(
                    label="Principal components (PCs)",
                    width=260,
                    min_value=0,
                    max_value=20,
                    min_clamped=True,
                    max_clamped=True,
                    default_value=0,
                    tag="gwas_n_pcs",
                )
                app._inputs.append(app.gwas_n_pcs)

                with dpg.tooltip(app.gwas_n_pcs):
                    dpg.add_text(
                        "LD-pruned genotype PCs added as covariates against population structure.\n"
                        "Set automatically when the algorithm changes: 3 for FarmCPU, linear\n"
                        "regression, GLM and SAIGE; 0 for FaST-LMM, whose kinship term already\n"
                        "accounts for structure."
                    )

                app.gwas_farmcpu_iter = dpg.add_input_int(
                    label="FarmCPU max iterations",
                    width=260,
                    min_value=1,
                    max_value=50,
                    min_clamped=True,
                    max_clamped=True,
                    default_value=10,
                    tag="gwas_farmcpu_iter",
                    show=False,
                )
                app._inputs.append(app.gwas_farmcpu_iter)

                dpg.add_spacer(height=8)
                app.snp_limit = dpg.add_input_int(
                    label="Limit SNPs in plots (optional)",
                    width=260,
                    min_value=0,
                    step=1000,
                    default_value=0,
                    tag="gwas_snp_limit",
                )
                app._inputs.append(app.snp_limit)

                with dpg.tooltip(app.snp_limit):
                    dpg.add_text("Optional cap on number of SNPs shown in plots (0 = no limit).")

                dpg.add_spacer(height=6)
                app.plot_stats = dpg.add_checkbox(
                    label="Produce pheno/geno statistics (PDF)",
                    default_value=False,
                    tag="gwas_plot_stats",
                )

                with dpg.tooltip(app.plot_stats):
                    dpg.add_text("Generate summary statistics for phenotypes and genotypes.")

                dpg.add_spacer(height=6)
                app.annotate_enable = dpg.add_checkbox(
                    label="Annotate GWAS with GTF/GFF",
                    default_value=False,
                    tag="gwas_annotate_checkbox",
                )

                with dpg.tooltip(app.annotate_enable):
                    dpg.add_text("If enabled, top hits will be annotated with nearby genes.")

                app.annotate_window_kb = dpg.add_input_int(
                    label="Window around TSS (kb)",
                    width=260,
                    min_value=0,
                    step=10,
                    default_value=50,
                    tag="gwas_annot_window",
                )

                with dpg.tooltip(app.annotate_window_kb):
                    dpg.add_text("Distance around gene TSS used when assigning SNPs to genes.")

                dpg.add_spacer(height=10)
                dpg.add_text("Optional Region Filter", color=(150, 150, 255))

                app.region_chr = dpg.add_input_text(
                    label="Chromosome",
                    width=260,
                    default_value="",
                    tag="gwas_region_chr",
                )
                with dpg.tooltip(app.region_chr):
                    dpg.add_text("Restrict analysis to a single chromosome (optional).")

                app.region_start = dpg.add_input_int(
                    label="Start position",
                    width=260,
                    min_value=0,
                    step=1000,
                    default_value=0,
                    tag="gwas_region_start",
                )
                with dpg.tooltip(app.region_start):
                    dpg.add_text("Start genomic coordinate for region-based GWAS (optional).")

                app.region_end = dpg.add_input_int(
                    label="End position",
                    width=260,
                    min_value=0,
                    step=1000,
                    default_value=0,
                    tag="gwas_region_end",
                )
                with dpg.tooltip(app.region_end):
                    dpg.add_text("End genomic coordinate for region-based GWAS (optional).")

                dpg.add_spacer(height=10)
                dpg.add_text("Loci and candidate genes", color=(150, 150, 255))

                app.gwas_peaks_enable = dpg.add_checkbox(
                    label="Find loci and candidate genes after the scan",
                    default_value=True,
                    tag="gwas_peaks_enable",
                )
                with dpg.tooltip(app.gwas_peaks_enable):
                    dpg.add_text(
                        "PLINK-style LD clumping of the results into loci. With a GTF/GFF\n"
                        "selected, each locus is mapped to the genes it overlaps."
                    )

                app.gwas_clump_p1 = dpg.add_input_text(
                    label="Lead p-value (p1; empty = Bonferroni)",
                    width=260,
                    default_value="",
                    tag="gwas_clump_p1",
                )
                app.gwas_clump_p2 = dpg.add_input_float(
                    label="Secondary p-value (p2)",
                    width=260,
                    default_value=0.01,
                    format="%.4g",
                    step=0,
                    tag="gwas_clump_p2",
                )
                app.gwas_clump_r2 = dpg.add_input_float(
                    label="LD r2",
                    width=260,
                    default_value=0.2,
                    min_value=0.0,
                    max_value=1.0,
                    min_clamped=True,
                    max_clamped=True,
                    step=0.05,
                    format="%.2f",
                    tag="gwas_clump_r2",
                )
                app.gwas_clump_kb = dpg.add_input_int(
                    label="Clump window (kb)",
                    width=260,
                    min_value=1,
                    min_clamped=True,
                    step=50,
                    default_value=250,
                    tag="gwas_clump_kb",
                )
                app.gwas_flank_kb = dpg.add_input_int(
                    label="Gene flank (kb)",
                    width=260,
                    min_value=0,
                    min_clamped=True,
                    step=5,
                    default_value=10,
                    tag="gwas_flank_kb",
                )
                for item in (
                    app.gwas_peaks_enable,
                    app.gwas_clump_p1,
                    app.gwas_clump_p2,
                    app.gwas_clump_r2,
                    app.gwas_clump_kb,
                    app.gwas_flank_kb,
                ):
                    app._inputs.append(item)

                dpg.add_spacer(height=14)
                gwas_btn = dpg.add_button(
                    label="Run GWAS",
                    callback=_on_run_gwas,
                    user_data={"app": app, "controls": [geno, pheno]},
                    width=200,
                    height=36,
                    tag="gwas_run_btn",
                )

                app._primary_buttons.append(gwas_btn)

                with dpg.tooltip(gwas_btn):
                    dpg.add_text(
                        "Start the GWAS pipeline. If everything is configured correctly, "
                        "results and plots will be written to the output directory."
                    )

                dpg.add_loading_indicator(
                    tag="gwas_run_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

        dpg.add_spacer(height=12)
        dpg.add_separator()
        dpg.add_spacer(height=8)
        dpg.add_text(
            "Results will appear in the Results window (tables, Manhattan/QQ plots).",
            wrap=900,
        )

    return "page_gwas"


# Algorithms without a kinship term get 3 PCs by default (as on the command line).
_GWAS_PC_DEFAULT_ALGORITHMS = {
    "FarmCPU",
    "Linear regression",
    "GLM (PLINK2)",
    "SAIGE (mixed model)",
}


def _on_gwas_algorithm_changed(sender, app_data, user_data=None):
    algorithm = str(app_data or "")
    dpg.set_value(
        "gwas_n_pcs",
        3 if algorithm in _GWAS_PC_DEFAULT_ALGORITHMS else 0,
    )
    dpg.configure_item(
        "gwas_farmcpu_iter",
        show=(algorithm == "FarmCPU"),
    )


def _on_run_gwas(sender, app_data, user_data):
    app = None
    controls = None

    if isinstance(user_data, dict):
        app = user_data.get("app")
        controls = user_data.get("controls")

    if app is None:
        print("[GWAS] ERROR: app is None inside _on_run_gwas. Check button user_data wiring.")
        return

    dpg.configure_item("gwas_run_spinner", show=True)
    dpg.configure_item("gwas_run_btn", enabled=False)

    try:
        app.run_gwas(sender, app_data, controls)
    except Exception as exc:
        app.add_log(f"[GWAS] Error while running GWAS: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("gwas_run_spinner", show=False)
        dpg.configure_item("gwas_run_btn", enabled=True)


def page_pca(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_pca"):
        dpg.add_text("Population Structure (PCA) & Kinship", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            # Left side: inputs
            with dpg.group():
                btn_bed = dpg.add_button(
                    label="Choose PLINK BED",
                    callback=lambda: dpg.show_item("file_dialog_bed"),
                    width=220,
                    tag="pca_btn_bed",
                )
                app._secondary_buttons.append(btn_bed)
                dpg.add_text("", tag="pca_bed_path_lbl", wrap=500)

                with dpg.tooltip(btn_bed):
                    dpg.add_text("Select the PLINK BED/BIM/FAM set used for PCA/kinship.")

                dpg.add_spacer(height=8)
                app.pca_out_prefix = dpg.add_input_text(
                    label="Output prefix (optional)",
                    hint="Default: next to BED prefix",
                    width=320,
                    tag="pca_out_prefix",
                )
                app._inputs.append(app.pca_out_prefix)

                with dpg.tooltip(app.pca_out_prefix):
                    dpg.add_text("Optional prefix for PCA and kinship output files.")

            # Right side: options + run
            with dpg.group():
                app.pca_npcs = dpg.add_input_int(
                    label="Number of PCs",
                    default_value=10,
                    min_value=2,
                    max_value=50,
                    width=160,
                    tag="pca_npcs",
                )
                app._inputs.append(app.pca_npcs)

                with dpg.tooltip(app.pca_npcs):
                    dpg.add_text("How many principal components to compute (2–50).")

                app.pca_kinship = dpg.add_checkbox(
                    label="Compute kinship matrix",
                    default_value=True,
                    tag="pca_kinship",
                )
                app._inputs.append(app.pca_kinship)

                with dpg.tooltip(app.pca_kinship):
                    dpg.add_text("If enabled, a kinship/GRM matrix will also be generated.")

                dpg.add_spacer(height=12)
                run_btn = dpg.add_button(
                    label="Run PCA",
                    tag="pca_run_btn",
                    callback=_on_run_pca,
                    user_data={"app": app},
                    width=200,
                    height=36,
                )

                app._primary_buttons.append(run_btn)

                with dpg.tooltip(run_btn):
                    dpg.add_text(
                        "Start PCA on the selected BED file. Results will be saved and "
                        "previewed in the Results window."
                    )

                dpg.add_loading_indicator(
                    tag="pca_run_spinner",
                    radius=6,
                    style=2,
                    show=False,
                )

        dpg.add_spacer(height=12)
        dpg.add_separator()
        dpg.add_spacer(height=6)
        # dpg.add_text(
        #     "Results preview will appear in the Results window (PC1 vs PC2 plot, files list)."
        # )

    return "page_pca"


def _on_run_pca(sender, app_data, user_data):
    app = user_data.get("app")
    if app is None:
        print("[PCA] app is None in _on_run_pca")
        return

    dpg.configure_item("pca_run_spinner", show=True)
    dpg.configure_item("pca_run_btn", enabled=False)
    try:
        app.run_pca_module(sender, app_data)
    except Exception as exc:
        app.add_log(f"[PCA] Error while running PCA: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("pca_run_spinner", show=False)
        dpg.configure_item("pca_run_btn", enabled=True)


def page_genomic_prediction(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_gp"):
        dpg.add_text("\nStart Genomic Prediction", indent=10)
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                geno = dpg.add_button(
                    label="Choose a BED file",
                    callback=lambda: dpg.show_item("file_dialog_bed"),
                    width=220,
                    tag="gp_bed_btn",
                )
                app._secondary_buttons.append(geno)
                dpg.add_text("", tag="gp_bed_path_lbl", wrap=500)

                with dpg.tooltip(geno):
                    dpg.add_text("Select the PLINK BED/BIM/FAM set for genomic prediction.")

                dpg.add_spacer(height=6)
                pheno = dpg.add_button(
                    label="Choose a phenotype file",
                    callback=lambda: dpg.show_item("file_dialog_pheno"),
                    width=220,
                    tag="gp_pheno_btn",
                )
                app._secondary_buttons.append(pheno)
                dpg.add_text("", tag="gp_pheno_path_lbl", wrap=500)

                with dpg.tooltip(pheno):
                    dpg.add_text("Select the phenotype file matching the individuals in the BED set.")

            with dpg.group():
                app.gwas_gp = dpg.add_combo(
                    label="Analysis Algorithms",
                    items=[
                        "GBLUP (REML)",
                        "Ridge Regression",
                        "GP_LMM",
                        "Random Forest (AI)",
                        "XGBoost (AI)",
                    ],
                    width=240,
                    default_value="GBLUP (REML)",
                    tag="gp_algorithm_combo",
                )
                app._inputs.append(app.gwas_gp)

                with dpg.tooltip(app.gwas_gp):
                    dpg.add_text(
                        "Choose the model used to predict phenotypes from genotypes.\n"
                        "GBLUP (REML) is the standard genomic prediction model: the\n"
                        "ridge penalty is estimated from the data by REML."
                    )

                dpg.add_spacer(height=14)
                gp_btn = dpg.add_button(
                    label="Run Genomic Prediction",
                    tag="gp_run_btn",
                    callback=_on_run_genomic_prediction,
                    user_data={"app": app, "deps": [geno, pheno]},
                    width=200,
                    height=36,
                )

                app._primary_buttons.append(gp_btn)

                with dpg.tooltip(gp_btn):
                    dpg.add_text("Train and evaluate the selected prediction model on the provided data.")

                dpg.add_loading_indicator(
                    tag="gp_run_spinner",
                    radius=6,
                    style=2,
                    thickness=2,
                    show=False,
                )

    return "page_gp"


def _on_run_genomic_prediction(sender, app_data, user_data):
    """
    DearPyGui callback for the 'Run Genomic Prediction' button.
    user_data should be a dict containing:
        - "app":  main application instance
        - "deps": optional dependencies (e.g. [geno_button, pheno_button])
    """
    app = None
    deps = None

    if isinstance(user_data, dict):
        app = user_data.get("app")
        deps = user_data.get("deps")

    if app is None:
        print("[GenomicPrediction] ERROR: app is None in _on_run_genomic_prediction")
        return

    # show spinner / disable button if tags exist
    try:
        dpg.configure_item("gp_run_spinner", show=True)
        dpg.configure_item("gp_run_btn", enabled=False)
    except Exception:
        pass

    try:
        # call the real implementation
        app.run_genomic_prediction(sender, app_data, deps)
    except Exception as exc:
        try:
            app.add_log(f"[GenomicPrediction] Error: {exc}", error=True)
            app.add_log(traceback.format_exc(), error=True)
        except Exception:
            print(f"[GenomicPrediction] Error: {exc}")
            print(traceback.format_exc())
    finally:
        try:
            dpg.configure_item("gp_run_spinner", show=False)
            dpg.configure_item("gp_run_btn", enabled=True)
        except Exception:
            pass


def page_batch_gwas(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_batch"):
        dpg.add_text(
            "\nBatch GWAS for all traits in a phenotype file (FID IID + multiple traits).",
            indent=10,
        )
        dpg.add_spacer(height=10)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                geno_btn = dpg.add_button(
                    label="Choose a BED file (SNP or SV)",
                    callback=lambda: dpg.show_item("file_dialog_bed"),
                    width=240,
                    tag="batch_bed_btn",
                )
                app._secondary_buttons.append(geno_btn)
                dpg.add_text("", tag="batch_bed_path_lbl", wrap=520)

                with dpg.tooltip(geno_btn):
                    dpg.add_text("Select the PLINK BED/BIM/FAM set for batch GWAS.")

                dpg.add_spacer(height=6)
                pheno_btn = dpg.add_button(
                    label="Choose a multi-trait phenotype file",
                    callback=lambda: dpg.show_item("file_dialog_pheno"),
                    width=240,
                    tag="batch_pheno_btn",
                )
                app._secondary_buttons.append(pheno_btn)
                dpg.add_text("", tag="batch_pheno_path_lbl", wrap=520)

                with dpg.tooltip(pheno_btn):
                    dpg.add_text("Phenotype file with FID/IID and multiple trait columns.")

                dpg.add_spacer(height=6)
                cov_btn = dpg.add_button(
                    label="Choose covariates (optional)",
                    callback=lambda: dpg.show_item("file_dialog_cov"),
                    width=240,
                    tag="batch_cov_btn",
                )
                app._secondary_buttons.append(cov_btn)
                dpg.add_text("", tag="batch_cov_path_lbl", wrap=520)

                with dpg.tooltip(cov_btn):
                    dpg.add_text("Optional covariates to include in all batch GWAS runs.")

            with dpg.group():
                app.batch_algo = dpg.add_combo(
                    label="Algorithm",
                    items=[
                        "FaST-LMM",
                        "FarmCPU",
                        "Linear regression",
                        "Ridge Regression",
                        "Random Forest (AI)",
                        "XGBoost (AI)",
                    ],
                    width=260,
                    default_value="FaST-LMM",
                    tag="batch_algo_combo",
                )
                app._inputs.append(app.batch_algo)

                with dpg.tooltip(app.batch_algo):
                    dpg.add_text("Choose the GWAS method used for each trait in the batch.")

                dpg.add_spacer(height=8)
                dpg.add_text(
                    "Uses settings from 'Settings' page (trees, depth, train %, jobs ...)."
                )

                dpg.add_spacer(height=12)
                run_btn = dpg.add_button(
                    label="Run Batch GWAS",
                    callback=lambda s, a, _app=app: _on_run_batch_gwas(_app, s, a),
                    width=220,
                    height=38,
                    tag="batch_run_btn",
                )
                app._primary_buttons.append(run_btn)

                with dpg.tooltip(run_btn):
                    dpg.add_text("Launch GWAS for all traits in the phenotype file.")

                dpg.add_loading_indicator(
                    tag="batch_run_spinner",
                    radius=6,
                    style=2,
                    thickness=2,
                    show=False,
                )

    return "page_batch"


def _on_run_batch_gwas(app, sender, app_data):
    dpg.configure_item("batch_run_spinner", show=True)
    dpg.configure_item("batch_run_btn", enabled=False)
    try:
        app.run_batch_gwas_ui(sender, app_data)
    except Exception as exc:
        app.add_log(f"[BatchGWAS] Error: {exc}", error=True)
        app.add_log(traceback.format_exc(), error=True)
    finally:
        dpg.configure_item("batch_run_spinner", show=False)
        dpg.configure_item("batch_run_btn", enabled=True)


def page_settings(app, parent):
    with dpg.group(parent=parent, show=False, tag="page_settings"):
        dpg.add_spacer(height=10)

        with dpg.table(
            header_row=False,
            borders_innerH=False,
            borders_outerH=False,
            borders_innerV=False,
            borders_outerV=False,
            resizable=False,
        ):
            dpg.add_table_column()
            dpg.add_table_column()

            with dpg.table_row():
                # General settings
                with dpg.group():
                    dpg.add_text("General Settings", color=(200, 180, 90))
                    dpg.add_spacer(height=8)

                    dark_toggle = dpg.add_checkbox(
                        label="Night Mode (Dark)",
                        default_value=True,
                        tag="settings_dark_toggle",
                    )
                    with dpg.tooltip(dark_toggle):
                        dpg.add_text(
                            "Switch between dark/light UI themes.\n"
                            "No impact on performance, only on appearance and eye comfort."
                        )

                    dpg.add_spacer(height=6)
                    app.nr_jobs = dpg.add_input_int(
                        label="Number of jobs to run",
                        width=220,
                        default_value=-1,
                        step=1,
                        min_value=-1,
                        max_value=50,
                        min_clamped=True,
                        max_clamped=True,
                        tag="tooltip_nr_jobs",
                    )
                    app._inputs.append(app.nr_jobs)
                    with dpg.tooltip(app.nr_jobs):
                        dpg.add_text(
                            "Maximum number of analysis jobs to run in parallel.\n"
                            "-1 = auto (uses available CPU cores).\n"
                            "Higher values can speed up workflows but increase CPU usage."
                        )

                    app.gb_goal = dpg.add_input_int(
                        label="Gigabytes of memory per run",
                        width=220,
                        default_value=0,
                        step=4,
                        min_value=0,
                        max_value=512,
                        min_clamped=True,
                        max_clamped=True,
                        tag="tooltip_gb_goal",
                    )
                    app._inputs.append(app.gb_goal)
                    with dpg.tooltip(app.gb_goal):
                        dpg.add_text(
                            "Approximate RAM budget per run in GB.\n"
                            "Use this to avoid overloading machines with limited memory.\n"
                            "0 = no explicit limit (fastest but less safe on small systems)."
                        )

                    app.plot_stats = dpg.add_checkbox(
                        label="Advanced Plotting",
                        default_value=False,
                        tag="tooltip_stats",
                    )
                    app._inputs.append(app.plot_stats)
                    with dpg.tooltip(app.plot_stats):
                        dpg.add_text(
                            "Enable richer plots and extra summary statistics.\n"
                            "This may increase runtime and memory for very large datasets."
                        )

                    app.snp_limit = dpg.add_input_text(
                        label="SNP limit",
                        width=220,
                        default_value="",
                        tag="tooltip_limit",
                    )
                    app._inputs.append(app.snp_limit)
                    with dpg.tooltip(app.snp_limit):
                        dpg.add_text(
                            "Optional hard cap on the number of SNPs used in plots/AI.\n"
                            "Leave empty for all SNPs.\n"
                            "Lower values reduce runtime and memory for extremely dense data."
                        )

                # ML settings
                with dpg.group():
                    dpg.add_text("Machine Learning Settings", color=(200, 180, 90))
                    dpg.add_spacer(height=8)

                    app.train_size_set = dpg.add_input_int(
                        label="Training size %",
                        width=220,
                        default_value=70,
                        step=10,
                        min_value=0,
                        max_value=100,
                        min_clamped=True,
                        max_clamped=True,
                        tag="tooltip_training",
                    )
                    app._inputs.append(app.train_size_set)
                    with dpg.tooltip(app.train_size_set):
                        dpg.add_text(
                            "Percentage of samples used for training models.\n"
                            "Higher training % can improve accuracy but leaves fewer samples for testing."
                        )

                    app.estim_set = dpg.add_input_int(
                        label="Number of trees",
                        width=220,
                        default_value=200,
                        step=10,
                        min_value=1,
                        min_clamped=True,
                        tag="tooltip_trees",
                    )
                    app._inputs.append(app.estim_set)
                    with dpg.tooltip(app.estim_set):
                        dpg.add_text(
                            "Number of trees/estimators for tree-based models (RF/XGBoost).\n"
                            "More trees usually improve stability and accuracy but increase runtime and memory."
                        )

                    app.max_dep_set = dpg.add_input_int(
                        label="Max depth",
                        width=220,
                        default_value=3,
                        step=10,
                        min_value=0,
                        max_value=100,
                        min_clamped=True,
                        max_clamped=True,
                        tag="tooltip_depth",
                    )
                    app._inputs.append(app.max_dep_set)
                    with dpg.tooltip(app.max_dep_set):
                        dpg.add_text(
                            "Maximum depth of each tree.\n"
                            "Shallow trees are faster and less prone to overfitting.\n"
                            "Very deep trees capture complex patterns but are slower and heavier."
                        )

                    app.model_nr = dpg.add_input_int(
                        label="Nr. of models",
                        width=220,
                        default_value=1,
                        step=1,
                        min_value=1,
                        max_value=50,
                        min_clamped=True,
                        tag="tooltip_model",
                    )
                    app._inputs.append(app.model_nr)
                    with dpg.tooltip(app.model_nr):
                        dpg.add_text(
                            "Number of independent models to train and ensemble.\n"
                            "Higher values smooth results but multiply runtime."
                        )

                    app.aggregation_method = dpg.add_combo(
                        ("sum", "median", "mean"),
                        label="Aggregation Method",
                        width=220,
                        default_value="sum",
                        tag="tooltip_aggr",
                    )
                    app._inputs.append(app.aggregation_method)
                    with dpg.tooltip(app.aggregation_method):
                        dpg.add_text(
                            "How predictions from multiple models are combined.\n"
                            "Median/mean can make ensembles more robust to outliers."
                        )

        dpg.add_spacer(height=18)
        dpg.add_text("Large-file handling", color=(200, 180, 90))
        dpg.add_spacer(height=8)

        with dpg.group(horizontal=True, horizontal_spacing=60):
            with dpg.group():
                app.large_enable = dpg.add_checkbox(
                    label="Enable Large-file mode",
                    default_value=True,
                    tag="large_enable",
                )
                app._inputs.append(app.large_enable)
                with dpg.tooltip(app.large_enable):
                    dpg.add_text(
                        "Use chunked processing for very large VCF/BCF files.\n"
                        "Reduces peak memory usage at the cost of extra I/O and slightly longer runtimes."
                    )

                dpg.add_spacer(height=6)
                app.large_chunk_lines = dpg.add_input_int(
                    label="Chunk size (VCF lines per part)",
                    width=260,
                    default_value=500_000,
                    step=50_000,
                    min_value=10_000,
                    min_clamped=True,
                    tag="large_chunk_lines",
                )
                app._inputs.append(app.large_chunk_lines)
                with dpg.tooltip(app.large_chunk_lines):
                    dpg.add_text(
                        "Number of variant lines per chunk when splitting large VCFs.\n"
                        "Smaller chunks lower memory usage but create more temporary files and overhead."
                    )

                dpg.add_spacer(height=6)
                app.large_max_workers = dpg.add_input_int(
                    label="Max workers",
                    width=260,
                    default_value=2,
                    min_value=1,
                    max_value=64,
                    min_clamped=True,
                    max_clamped=True,
                    tag="large_max_workers",
                )
                app._inputs.append(app.large_max_workers)
                with dpg.tooltip(app.large_max_workers):
                    dpg.add_text(
                        "Maximum number of worker processes used for chunked jobs.\n"
                        "Higher values speed up processing but increase CPU and disk contention."
                    )

            with dpg.group():
                app.large_merge_strategy = dpg.add_combo(
                    items=["bcftools", "cat"],
                    label="Merge strategy",
                    width=260,
                    default_value="bcftools",
                    tag="large_merge_strategy",
                )
                app._inputs.append(app.large_merge_strategy)
                with dpg.tooltip(app.large_merge_strategy):
                    dpg.add_text(
                        "Tool/strategy for merging processed chunks.\n"
                        "bcftools is safer and feature-rich; cat is simpler and faster but less flexible."
                    )

                dpg.add_spacer(height=6)
                app.large_resume = dpg.add_checkbox(
                    label="Resume interrupted runs",
                    default_value=True,
                    tag="large_resume",
                )
                app._inputs.append(app.large_resume)
                with dpg.tooltip(app.large_resume):
                    dpg.add_text(
                        "Reuse existing intermediate results when rerunning a job.\n"
                        "Saves time after crashes or manual interruption."
                    )

                dpg.add_spacer(height=6)
                app.large_temp_dir = dpg.add_input_text(
                    label="Temp folder (optional)",
                    width=260,
                    default_value="",
                    tag="large_temp_dir",
                )
                app._inputs.append(app.large_temp_dir)
                with dpg.tooltip(app.large_temp_dir):
                    dpg.add_text(
                        "Custom directory for temporary files.\n"
                        "Use a fast local disk/SSD if possible. Leave empty for system default."
                    )

        dpg.add_spacer(height=18)
        dpg.add_text("Appearance", color=(200, 180, 90))
        dpg.add_spacer(height=8)

        font_scale = dpg.add_slider_float(
            label="Font scale",
            min_value=0.85,
            max_value=1.35,
            default_value=1.10,
            width=520,
            tag="settings_font_scale",
        )
        with dpg.tooltip(font_scale):
            dpg.add_text(
                "Global font scaling factor.\n"
                "Larger values improve readability on high-resolution screens."
            )

        dpg.add_spacer(height=8)

        accent_combo = dpg.add_combo(
            items=[
                "Evergreen (Green)",
                "Teal",
                "Blue",
                "Amber",
                "Purple",
            ],
            default_value="Evergreen (Green)",
            width=260,
            label="Accent color",
            tag="settings_accent_combo",
        )
        with dpg.tooltip(accent_combo):
            dpg.add_text(
                "Accent color used for buttons, highlights and progress indicators.\n"
                "No impact on performance."
            )

    return "page_settings"


def build_pages(app, parent):
    pages = {}

    def _mount(key, builder_fn):
        container = f"view_{key}"
        if dpg.does_item_exist(container):
            dpg.delete_item(container)
        with dpg.child_window(tag=container, parent=parent, show=False, border=False):
            inner = builder_fn(app, container)
            if isinstance(inner, str) and dpg.does_item_exist(inner):
                dpg.configure_item(inner, show=True)
        pages[key] = container

    _mount("ref_manager", page_reference_manager)
    _mount("pangenome", page_pangenome_builder)
    _mount("pangwas", page_pangwas)
    _mount("fastq_qc", page_fastq_qc)
    _mount("alignment", page_alignment)
    _mount("pre_sam", page_preprocess_samtools)
    _mount("vc", page_variant_calling)
    _mount("pre_bcf", page_preprocess_bcftools)
    _mount("check_vcf", page_check_vcf)
    _mount("plink", page_convert_plink)
    _mount("ld", page_ld_analysis)
    _mount("gwas", page_gwas)
    _mount("pca", page_pca)
    _mount("gp", page_genomic_prediction)
    _mount("batch", page_batch_gwas)
    _mount("settings", page_settings)

    return pages