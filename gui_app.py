#!/usr/bin/env python3
"""Minimal lab GUI for the COLOC pipeline (packaged app front end).

A thin wrapper over `run.py`: it never computes anything itself. It writes a
session config (bundled config.yaml with the user's absolute DATA/results
paths), launches `run.py --config <session config>` as a subprocess through
the app's own dispatcher (see app_entry.py), and drives a progress bar by
parsing the pipeline's existing stdout markers ("[run]", "[skip]",
"progress: N/M images", "Run folder:"). Cancelling kills the whole process
tree; results/viewer buttons open what the finished run itself reported.
"""

from __future__ import annotations

import json
import os
import queue
import re
import signal
import subprocess
import sys
import threading
import tkinter as tk
import webbrowser
from pathlib import Path
from tkinter import filedialog, messagebox, scrolledtext, ttk

import yaml

from app_entry import resource_root

APP_NAME = "COLOC Pipeline"
_LOG_MAX_LINES = 5000

# Relative cost of each step for an honest progress bar; randomization
# dominates real runs (~10x the other steps), measured from run_log timings.
_STEP_WEIGHTS = {
    "step1_extract_nuclei.py": 2.0,
    "step2_ingest_foci.py": 1.0,
    "step3_colocalization.py": 1.0,
    "step3_randomization.py": 12.0,
    "step4_aggregate.py": 1.0,
    "build_representative_panels.py": 2.0,
    "render_combined.py": 2.0,
}

_RE_STEP = re.compile(r"\[(run|skip)\]\s+(\S+\.py)")
_RE_PROGRESS = re.compile(r"progress:\s+(\d+)/(\d+)\s+images")
_RE_RUN_FOLDER = re.compile(r"^Run folder:\s+(.+)$")
_RE_VIEWER = re.compile(r"^Combined viewer:\s+(.+)$")


def _settings_dir() -> Path:
    if sys.platform == "win32":
        base = Path(os.environ.get("APPDATA", Path.home() / "AppData" / "Roaming"))
    elif sys.platform == "darwin":
        base = Path.home() / "Library" / "Application Support"
    else:
        base = Path.home() / ".config"
    d = base / "COLOCPipeline"
    d.mkdir(parents=True, exist_ok=True)
    return d


def _load_settings() -> dict:
    try:
        return json.loads((_settings_dir() / "settings.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _save_settings(settings: dict) -> None:
    try:
        (_settings_dir() / "settings.json").write_text(
            json.dumps(settings, indent=2), encoding="utf-8"
        )
    except OSError:
        pass  # settings are a convenience, never worth failing a run over


def _write_session_config(data_root: Path, results_root: Path) -> Path:
    """Bundled config.yaml with absolute user paths; consumed via --config."""
    root = resource_root()
    with open(root / "config.yaml", "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)
    config["paths"]["data_root"] = str(data_root)
    config["paths"]["results_root"] = str(results_root)
    # foci_params ships inside the app bundle and is read-only at run time.
    config["paths"]["foci_params"] = str(root / "foci_params.yaml")
    out = _settings_dir() / "session_config.yaml"
    with open(out, "w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=False)
    return out


def _open_path(path: Path) -> None:
    if sys.platform == "win32":
        os.startfile(str(path))  # noqa: S606
    elif sys.platform == "darwin":
        subprocess.run(["open", str(path)], check=False)
    else:
        subprocess.run(["xdg-open", str(path)], check=False)


class PipelineRunner:
    """Owns the run.py subprocess: launch, stream stdout lines, cancel."""

    def __init__(self, out_queue: queue.Queue):
        self._queue = out_queue
        self._proc: subprocess.Popen | None = None

    @property
    def running(self) -> bool:
        return self._proc is not None and self._proc.poll() is None

    def start(self, config_path: Path, assay: str | None, run_full: bool) -> None:
        cmd = [sys.executable, str(resource_root() / "run.py"), "--config", str(config_path)]
        if assay:
            cmd += ["--assay", assay]
        if run_full:
            cmd += ["--runFull"]
        kwargs: dict = {}
        if sys.platform == "win32":
            kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
        else:
            kwargs["start_new_session"] = True  # enables killpg on cancel
        self._proc = subprocess.Popen(
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
            bufsize=1,
            **kwargs,
        )
        threading.Thread(target=self._pump, daemon=True).start()

    def _pump(self) -> None:
        proc = self._proc
        assert proc is not None and proc.stdout is not None
        for line in proc.stdout:
            self._queue.put(("line", line.rstrip("\n")))
        self._queue.put(("exit", proc.wait()))

    def cancel(self) -> None:
        proc = self._proc
        if proc is None or proc.poll() is not None:
            return
        if sys.platform == "win32":
            # /T kills the whole tree: run.py plus its step and worker children.
            subprocess.run(
                ["taskkill", "/F", "/T", "/PID", str(proc.pid)],
                check=False,
                creationflags=subprocess.CREATE_NO_WINDOW,
            )
        else:
            try:
                os.killpg(os.getpgid(proc.pid), signal.SIGTERM)
            except (OSError, ProcessLookupError):
                proc.terminate()


class App:
    def __init__(self, root: tk.Tk):
        self.root = root
        self.settings = _load_settings()
        self.queue: queue.Queue = queue.Queue()
        self.runner = PipelineRunner(self.queue)
        self.assays: list[str] = []
        self.run_folder: Path | None = None
        self.viewer_path: Path | None = None
        self._progress_total = 0.0
        self._progress_done = 0.0
        self._current_step: str | None = None
        self._log_lines = 0

        root.title(APP_NAME)
        root.geometry("860x680")
        root.minsize(720, 560)
        root.protocol("WM_DELETE_WINDOW", self._on_close)
        self._build_widgets()
        self._poll_queue()

        data_dir = self.settings.get("data_root")
        if data_dir and Path(data_dir).is_dir():
            self.data_var.set(data_dir)
            self._discover_assays()

    # ── layout ──────────────────────────────────────────────────────────

    def _build_widgets(self) -> None:
        pad = {"padx": 8, "pady": 4}
        frame = ttk.Frame(self.root, padding=10)
        frame.pack(fill="both", expand=True)
        frame.columnconfigure(1, weight=1)

        ttk.Label(frame, text="DATA folder:").grid(row=0, column=0, sticky="w", **pad)
        self.data_var = tk.StringVar()
        ttk.Entry(frame, textvariable=self.data_var, state="readonly").grid(
            row=0, column=1, sticky="ew", **pad
        )
        ttk.Button(frame, text="Browse…", command=self._pick_data).grid(row=0, column=2, **pad)

        ttk.Label(frame, text="Results folder:").grid(row=1, column=0, sticky="w", **pad)
        default_results = self.settings.get(
            "results_root", str(Path.home() / "Documents" / "COLOC Results")
        )
        self.results_var = tk.StringVar(value=default_results)
        ttk.Entry(frame, textvariable=self.results_var, state="readonly").grid(
            row=1, column=1, sticky="ew", **pad
        )
        ttk.Button(frame, text="Browse…", command=self._pick_results).grid(row=1, column=2, **pad)

        ttk.Label(frame, text="Assay:").grid(row=2, column=0, sticky="nw", **pad)
        self.assay_frame = ttk.Frame(frame)
        self.assay_frame.grid(row=2, column=1, columnspan=2, sticky="w", **pad)
        self.assay_var = tk.StringVar(value="__all__")
        self.assay_status = ttk.Label(self.assay_frame, text="Select a DATA folder first.")
        self.assay_status.pack(anchor="w")

        ttk.Label(frame, text="Analysis:").grid(row=3, column=0, sticky="w", **pad)
        mode_frame = ttk.Frame(frame)
        mode_frame.grid(row=3, column=1, columnspan=2, sticky="w", **pad)
        self.full_var = tk.BooleanVar(value=bool(self.settings.get("run_full", False)))
        ttk.Radiobutton(
            mode_frame, text="MOC only (default, faster)", variable=self.full_var, value=False
        ).pack(side="left")
        ttk.Radiobutton(
            mode_frame,
            text="Full analysis + viewer (all metrics, panels, HTML viewer)",
            variable=self.full_var,
            value=True,
        ).pack(side="left", padx=12)

        button_frame = ttk.Frame(frame)
        button_frame.grid(row=4, column=0, columnspan=3, sticky="w", **pad)
        self.run_button = ttk.Button(
            button_frame, text="Run analysis", command=self._start_run, state="disabled"
        )
        self.run_button.pack(side="left")
        self.cancel_button = ttk.Button(
            button_frame, text="Cancel", command=self._cancel_run, state="disabled"
        )
        self.cancel_button.pack(side="left", padx=8)

        self.progress = ttk.Progressbar(frame, maximum=1000.0)
        self.progress.grid(row=5, column=0, columnspan=3, sticky="ew", **pad)
        self.status_var = tk.StringVar(value="Ready.")
        ttk.Label(frame, textvariable=self.status_var, wraplength=800).grid(
            row=6, column=0, columnspan=3, sticky="w", **pad
        )

        self.log = scrolledtext.ScrolledText(frame, height=18, state="disabled", wrap="none")
        self.log.grid(row=7, column=0, columnspan=3, sticky="nsew", **pad)
        frame.rowconfigure(7, weight=1)

        open_frame = ttk.Frame(frame)
        open_frame.grid(row=8, column=0, columnspan=3, sticky="w", **pad)
        self.open_results_button = ttk.Button(
            open_frame, text="Open results folder", command=self._open_results, state="disabled"
        )
        self.open_results_button.pack(side="left")
        self.open_viewer_button = ttk.Button(
            open_frame, text="Open viewer", command=self._open_viewer, state="disabled"
        )
        self.open_viewer_button.pack(side="left", padx=8)

    # ── folder pickers + assay discovery ────────────────────────────────

    def _pick_data(self) -> None:
        chosen = filedialog.askdirectory(title="Select the DATA folder", mustexist=True)
        if chosen:
            self.data_var.set(chosen)
            self._discover_assays()

    def _pick_results(self) -> None:
        chosen = filedialog.askdirectory(title="Select the results folder")
        if chosen:
            self.results_var.set(chosen)

    def _discover_assays(self) -> None:
        data_root = Path(self.data_var.get())
        self.run_button.configure(state="disabled")
        self.assay_status.configure(text="Scanning DATA folder…")
        threading.Thread(target=self._discover_worker, args=(data_root,), daemon=True).start()

    def _discover_worker(self, data_root: Path) -> None:
        # Heavy imports (pandas et al.) stay off the UI thread; discovery uses
        # the pipeline's own populated_assays so the GUI can never disagree
        # with what run.py would actually find.
        try:
            sys.path.insert(0, str(resource_root()))
            import run as run_mod

            config_path = _write_session_config(data_root, Path(self.results_var.get()))
            from pipeline import config as config_mod

            config = config_mod.load_config(config_path)
            assays = run_mod.populated_assays(config)
            self.queue.put(("assays", assays))
        except Exception as exc:  # noqa: BLE001 — surfaced to the user, not raised
            self.queue.put(("assays_error", str(exc)))

    def _show_assays(self, assays: list[str]) -> None:
        self.assays = assays
        for child in self.assay_frame.winfo_children():
            child.destroy()
        if not assays:
            self.assay_status = ttk.Label(
                self.assay_frame,
                text="No populated assay found in this DATA folder — check its layout.",
            )
            self.assay_status.pack(anchor="w")
            return
        self.assay_var.set("__all__")
        ttk.Radiobutton(
            self.assay_frame,
            text=f"All populated assays ({', '.join(assays)})",
            variable=self.assay_var,
            value="__all__",
        ).pack(anchor="w")
        for assay in assays:
            ttk.Radiobutton(
                self.assay_frame, text=assay, variable=self.assay_var, value=assay
            ).pack(anchor="w")
        self.run_button.configure(state="normal")

    # ── run control ─────────────────────────────────────────────────────

    def _start_run(self) -> None:
        data_root = Path(self.data_var.get())
        results_root = Path(self.results_var.get())
        if not data_root.is_dir():
            messagebox.showerror(APP_NAME, "Select a valid DATA folder first.")
            return
        try:
            results_root.mkdir(parents=True, exist_ok=True)
        except OSError as exc:
            messagebox.showerror(APP_NAME, f"Cannot create the results folder:\n{exc}")
            return

        run_full = bool(self.full_var.get())
        assay = None if self.assay_var.get() == "__all__" else self.assay_var.get()
        n_assays = 1 if assay else len(self.assays)
        per_assay = ["step1_extract_nuclei.py", "step2_ingest_foci.py",
                     "step3_colocalization.py", "step3_randomization.py",
                     "step4_aggregate.py"]
        if run_full:
            per_assay.append("build_representative_panels.py")
        self._progress_total = n_assays * sum(_STEP_WEIGHTS[s] for s in per_assay)
        if run_full:
            self._progress_total += _STEP_WEIGHTS["render_combined.py"]
        self._progress_done = 0.0
        self._current_step = None
        self.run_folder = None
        self.viewer_path = None

        _save_settings({
            "data_root": str(data_root),
            "results_root": str(results_root),
            "run_full": run_full,
        })
        config_path = _write_session_config(data_root, results_root)

        self._clear_log()
        self.progress.configure(value=0.0)
        self.status_var.set("Starting…")
        self.run_button.configure(state="disabled")
        self.cancel_button.configure(state="normal")
        self.open_results_button.configure(state="disabled")
        self.open_viewer_button.configure(state="disabled")
        self.runner.start(config_path, assay, run_full)

    def _cancel_run(self) -> None:
        if not self.runner.running:
            return
        if messagebox.askyesno(
            APP_NAME,
            "Stop the analysis?\n\nThe partial run folder stays on disk and a new run "
            "will start fresh in its own folder.",
        ):
            self.runner.cancel()
            self.status_var.set("Cancelling…")

    def _on_close(self) -> None:
        if self.runner.running:
            if not messagebox.askyesno(APP_NAME, "An analysis is running. Stop it and quit?"):
                return
            self.runner.cancel()
        self.root.destroy()

    # ── subprocess output handling ──────────────────────────────────────

    def _poll_queue(self) -> None:
        try:
            while True:
                kind, payload = self.queue.get_nowait()
                if kind == "line":
                    self._handle_line(payload)
                elif kind == "exit":
                    self._handle_exit(int(payload))
                elif kind == "assays":
                    self._show_assays(payload)
                elif kind == "assays_error":
                    self.assay_status.configure(text=f"DATA folder scan failed: {payload}")
        except queue.Empty:
            pass
        self.root.after(100, self._poll_queue)

    def _handle_line(self, line: str) -> None:
        self._append_log(line)

        step_match = _RE_STEP.search(line)
        if step_match:
            action, script = step_match.groups()
            if self._current_step:
                # Close out the previous step's slice before starting the next.
                self._progress_done += _STEP_WEIGHTS.get(self._current_step, 1.0)
            if action == "run":
                self._current_step = script
                self.status_var.set(f"Running {script} …")
            else:
                self._progress_done += _STEP_WEIGHTS.get(script, 1.0)
                self._current_step = None
                self.status_var.set(f"Skipped {script} (already complete)")
            self._update_bar(0.0)
            return

        progress_match = _RE_PROGRESS.search(line)
        if progress_match and self._current_step:
            done, total = map(int, progress_match.groups())
            self._update_bar(done / max(total, 1))
            self.status_var.set(line.split("] ", 2)[-1])
            return

        folder_match = _RE_RUN_FOLDER.match(line)
        if folder_match:
            self.run_folder = Path(folder_match.group(1).strip())
            return

        viewer_match = _RE_VIEWER.match(line)
        if viewer_match:
            value = viewer_match.group(1).strip()
            if not value.startswith("none"):
                self.viewer_path = Path(value)

    def _update_bar(self, current_step_fraction: float) -> None:
        done = self._progress_done
        if self._current_step:
            done += _STEP_WEIGHTS.get(self._current_step, 1.0) * current_step_fraction
        fraction = done / self._progress_total if self._progress_total else 0.0
        self.progress.configure(value=min(fraction, 1.0) * 1000.0)

    def _handle_exit(self, code: int) -> None:
        self.run_button.configure(state="normal")
        self.cancel_button.configure(state="disabled")
        if code == 0:
            self.progress.configure(value=1000.0)
            self.status_var.set("Analysis complete.")
            if self.run_folder is not None:
                self.open_results_button.configure(state="normal")
            if self.viewer_path is not None:
                self.open_viewer_button.configure(state="normal")
            messagebox.showinfo(APP_NAME, "Analysis complete.")
        else:
            self.status_var.set(
                f"Analysis stopped (exit code {code}) — see the log above; the run folder's "
                "run_log.txt has the full detail."
            )
            messagebox.showerror(
                APP_NAME,
                f"The analysis stopped with exit code {code}.\n\n"
                "The log window shows what happened; the run folder's run_log.txt "
                "has the complete record.",
            )

    # ── log + open helpers ──────────────────────────────────────────────

    def _append_log(self, line: str) -> None:
        self.log.configure(state="normal")
        self.log.insert("end", line + "\n")
        self._log_lines += 1
        if self._log_lines > _LOG_MAX_LINES:
            self.log.delete("1.0", "2.0")
            self._log_lines -= 1
        self.log.see("end")
        self.log.configure(state="disabled")

    def _clear_log(self) -> None:
        self.log.configure(state="normal")
        self.log.delete("1.0", "end")
        self.log.configure(state="disabled")
        self._log_lines = 0

    def _open_results(self) -> None:
        target = self.run_folder / "00_RESULTS" if self.run_folder else None
        if target and target.is_dir():
            _open_path(target)
        elif self.run_folder and self.run_folder.is_dir():
            _open_path(self.run_folder)

    def _open_viewer(self) -> None:
        if self.viewer_path and self.viewer_path.is_file():
            webbrowser.open(self.viewer_path.as_uri())


def run_gui() -> None:
    root = tk.Tk()
    App(root)
    root.mainloop()


if __name__ == "__main__":
    run_gui()
