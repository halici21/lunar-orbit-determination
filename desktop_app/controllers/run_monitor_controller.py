"""Run page controller — monitors the job started from Senaryo (or the tutorial).

The page launches nothing on its own: a job arrives through ``preset_script``
with its persisted job file, and the page shows its status, log and result.
A scenario job reports its stages and finished arcs as ``LUNAR_OD_STAGE``
lines (``services.run_stages``); the stage strip and the arc chart follow
those events only (desktop design brief §9.2).
"""
from __future__ import annotations
import sys
import json
import logging
from collections import deque
from pathlib import Path

from PyQt5.QtWidgets import QWidget
from PyQt5.QtCore import Qt
from PyQt5 import uic

from services.project_paths import DESKTOP_APP_DIR, PYTHON_PORT, display_path
from workers.process_worker import ProcessWorker
from widgets.log_console import LogConsole
from widgets.run_stages import ArcChart, StageProgress
from widgets.states import ErrorPanel, ErrorReport
from services.run_stages import STAGE_LABELS, ArcEvent, StageTracker, parse_stage_line, partial_results
from styles.theme import C
from styles.tokens import Status
from styles.motion import start_pulse, stop_pulse
from styles.artifact_workspace import ARTIFACT_STYLE

_LOG = logging.getLogger(__name__)
#: stderr lines kept for the technical details of a failure.
_STDERR_TAIL_LINES = 40
#: Start of the line with which a finished job names its result files.
_RESULT_PREFIX = "LUNAR_OD_RESULT "

UI_PATH = DESKTOP_APP_DIR / "ui" / "pages" / "run_monitor_page.ui"


class RunMonitorController(QWidget):
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        uic.loadUi(str(UI_PATH), self)
        self._worker = ProcessWorker(self)
        self._last_exit_code: int | None = None
        self._command: tuple[Path, list[str]] | None = None
        self._job_context = None
        self._result_path = None
        self._pending_result = None
        self._cancelled = False
        self._tracker = StageTracker()
        self._stages_valid = True
        self._stderr_tail: deque[str] = deque(maxlen=_STDERR_TAIL_LINES)
        self._outcome = None
        self._setup()
        self.setObjectName("artifactWorkspace")
        self.setAttribute(Qt.WA_StyledBackground, True)
        self.setStyleSheet(ARTIFACT_STYLE)
        self._set_status("Hazır", C.TEXT_MUTED)

    def _setup(self) -> None:
        self._log = LogConsole(self)
        self._log.setPlaceholderText("Henüz çalışan bir koşu yok. Senaryo sayfasından başlatın.")
        placeholder = self.consolePlaceholder
        parent_layout = placeholder.parent().layout()
        parent_layout.insertWidget(parent_layout.indexOf(placeholder), self._log, stretch=1)
        placeholder.hide()
        job_layout = self.jobGroup.layout()
        at = job_layout.indexOf(self.progressBar) + 1
        self.stages = StageProgress(self)
        self.arc_chart = ArcChart(self)
        self.arc_chart.setFixedHeight(220)
        job_layout.insertWidget(at, self.stages)
        job_layout.insertWidget(at + 1, self.arc_chart)
        job_layout.addStretch(1)
        self.stages.setVisible(False)
        self.arc_chart.setVisible(False)
        self.commandPreviewLabel.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.commandPreviewLabel.setProperty("role", "caption")
        self.elapsedLabel.setProperty("role", "caption")

        self.cancelBtn.clicked.connect(self._cancel)
        self.clearLogBtn.clicked.connect(self._log.clear_log)
        self.openOutputBtn.clicked.connect(self._open_output)
        self.openConsoleBtn.setProperty("primary", True)
        self.openConsoleBtn.clicked.connect(self._open_console)

        self._worker.output_line.connect(self._on_stdout)
        self._worker.error_line.connect(self._log.append_stderr)
        self._worker.error_line.connect(self._stderr_tail.append)
        self._worker.started.connect(self._on_started)
        self._worker.finished.connect(self._on_finished)
        self._worker.elapsed_tick.connect(self._on_tick)

    def on_shown(self) -> None:
        pass  # nothing to refresh on show

    # ------------------------------------------------------------------
    def _update_command_preview(self) -> None:
        if self._command is None:
            self.commandPreviewLabel.clear()
            return
        script, extra_args = self._command
        short = [script.name, *(display_path(arg) if Path(arg).is_absolute() else arg for arg in extra_args)]
        self.commandPreviewLabel.setText(" ".join(["python", *map(_quote_arg, short)]))
        self.commandPreviewLabel.setToolTip(" ".join(map(_quote_arg, [sys.executable, str(script), *extra_args])))

    def _start(self) -> None:
        if self._worker.is_running or self._command is None:
            return
        self._log.clear_log()
        self._result_path = None
        self._pending_result = None
        self._cancelled = False
        self.openConsoleBtn.setEnabled(False)
        self._reset_progress()
        script, extra_args = self._command
        args = [str(script), *extra_args]
        self._log.append_info(f"Başlatılıyor: {self.commandPreviewLabel.text()}")
        self._worker.run(sys.executable, ["-u", *args], working_dir=str(PYTHON_PORT if self._job_context else PYTHON_PORT.parent),
                         env={"PYTHONIOENCODING": "utf-8", "PYTHONUNBUFFERED": "1"})

    def _cancel(self) -> None:
        if not self._worker.is_running:
            return
        self._cancelled = True
        self._log.append_warning("Koşu iptal ediliyor; kısmi dosyalar tamamlanmış sonuç olarak açılmayacak.")
        self._worker.cancel()

    def _on_started(self) -> None:
        self.cancelBtn.setEnabled(True)
        self.openOutputBtn.setEnabled(False)
        self.progressBar.setVisible(True)
        self._set_status("Çalışıyor…", C.YELLOW)
        start_pulse(self.statusDot)

    def _on_finished(self, exit_code: int) -> None:
        self._last_exit_code = exit_code
        self.cancelBtn.setEnabled(False)
        self.openOutputBtn.setEnabled(True)
        self.progressBar.setVisible(False)
        if self._cancelled:
            self._set_status("İptal edildi — kısmi dosyalar korunuyor", C.YELLOW)
            self._show_stopped("cancelled", exit_code)
        elif exit_code == 0:
            self._log.append_success("İşlem başarıyla bitti (çıkış kodu 0)")
            self._set_status("Tamamlandı · çözüm durumu Çözüm sayfasında" if self._job_context
                             else "Tamamlandı (çıkış kodu 0)", C.GREEN)
            if self._pending_result is not None:
                self._result_path = self._pending_result
                self.openConsoleBtn.setEnabled(True)
                if self._job_context and self._stages_valid and self._tracker.stage == "report":
                    self.stages.finish("done", self._tracker)
                if self.autoConsoleCheck.isChecked():
                    self._open_console()
            elif self._job_context:
                self._set_status("İşlem bitti, tamamlanmış sonuç paketi alınamadı", C.YELLOW)
        else:
            self._log.append_stderr(f"İşlem çıkış kodu {exit_code} ile bitti")
            self._set_status(f"Hata (çıkış kodu {exit_code})", C.RED)
            self._show_stopped("failed", exit_code)

    def _on_tick(self, elapsed: float) -> None:
        mins, secs = divmod(int(elapsed), 60)
        self.elapsedLabel.setText(f"Geçen süre: {mins:02d}:{secs:02d}")

    def _set_status(self, text: str, color: str) -> None:
        stop_pulse(self.statusDot)
        self.statusLabel.setText(text)
        self.statusLabel.setStyleSheet(f"QLabel {{ color: {color}; }}")
        self.statusDot.setStyleSheet(f"QLabel {{ color: {color}; font-size: 16px; }}")

    def _open_output(self) -> None:
        try:
            import subprocess as sp
            from services.project_paths import RESULTS_DIR
            folder = self._job_context["folder"] if self._job_context else RESULTS_DIR
            sp.Popen(["explorer", str(folder)])
        except Exception:
            _LOG.exception("Output folder could not be opened.")

    # ------------------------------------------------------------------
    def preset_script(
        self,
        script_path: str,
        extra_args: list[str] | None = None,
        auto_start: bool = False,
        job_context: dict | None = None,
    ) -> None:
        """Load the job to monitor: its script, arguments and run identity."""
        if self._worker.is_running:
            self._log.append_warning("Çalışan koşu tamamlanmadan yeni koşu yüklenemez.")
            return
        self._job_context = job_context
        self._result_path = None
        self._pending_result = None
        self.openConsoleBtn.setEnabled(False)
        target = Path(script_path)
        if not target.is_absolute():
            target = PYTHON_PORT / target
        self._command = (target, list(extra_args or []))
        if job_context:
            folder = job_context.get("folder", "")
            self.jobLabel.setText(f"Koşu {str(job_context.get('run_id', ''))[:12]} · {display_path(folder) if folder else ''}")
            self.jobLabel.setToolTip(str(folder))
        else:
            self.jobLabel.setText(f"Betik · {target.name}")
            self.jobLabel.setToolTip(str(target))
        self._update_command_preview()
        if auto_start:
            self._start()

    # ------------------------------------------------------------------
    def _reset_progress(self) -> None:
        self._tracker = StageTracker()
        self._stages_valid = True
        self._stderr_tail.clear()
        if self._outcome is not None:
            self._outcome.deleteLater()
            self._outcome = None
        # The strip appears with the first stage event and the chart with the solve stage:
        # jobs that report no stages (tutorial, test tiers) keep the plain log view.
        self.stages.reset()
        self.arc_chart.reset()
        self.stages.setVisible(False)
        self.arc_chart.setVisible(False)

    def _on_stdout(self, line: str) -> None:
        try:
            event = parse_stage_line(line) if self._job_context else None
        except ValueError as exc:
            self._reject_stages(str(exc))
            return
        if event is None:
            if self._job_context and line.startswith(_RESULT_PREFIX):
                self._capture_result(line)
            else:
                self._log.append_stdout(line)
            return
        if not self._stages_valid:
            return
        try:
            self._tracker.apply(event)
        except ValueError as exc:
            self._reject_stages(str(exc))
            return
        self.stages.setVisible(True)
        self.stages.show_tracker(self._tracker)
        self.arc_chart.setVisible(self._tracker.arc_count is not None)
        # Once arcs are counted the arc bar shows progress; the busy bar would only repeat it.
        self.progressBar.setVisible(self._tracker.arc_count is None and self._worker.is_running)
        if isinstance(event, ArcEvent):
            self.arc_chart.set_arcs(self._tracker.arcs)
            value = "değer yok" if event.value is None else f"{event.value:.6g}"
            self._log.append_info(f"Yay {event.index + 1}/{event.count} bitti · {value} · "
                                  f"{event.iterations} yineleme · {event.stop_reason}")
        else:
            self._log.append_info(f"Aşama: {STAGE_LABELS[event.stage]}")

    def _reject_stages(self, message: str) -> None:
        self._stages_valid = False
        self.stages.invalidate(message)
        self._log.append_warning(f"Aşama bildirimi geçersiz: {message}")

    def _show_stopped(self, outcome: str, exit_code: int) -> None:
        """Failure and cancel states: the stopped stage and the files the job left."""
        if not self._job_context:
            return
        if self._stages_valid and self.stages.isVisibleTo(self):
            self.stages.finish(outcome, self._tracker)
        where = f" {STAGE_LABELS[self._tracker.stage].lower()} aşamasında" if self._tracker.stage else ""
        files = partial_results(Path(self._job_context["folder"]))
        if outcome == "cancelled":
            report = ErrorReport(f"Koşu{where} iptal edildi.",
                                 "İptal düğmesiyle süreç durduruldu.",
                                 "Ayarları Senaryo sayfasında gözden geçirip koşuyu yeniden başlatın. "
                                 "Kısmi dosyalar tamamlanmış sonuç olarak açılmaz.", files)
        else:
            last = next((text for text in reversed(self._stderr_tail) if text.strip()), "")
            report = ErrorReport(f"Koşu{where} durdu (çıkış kodu {exit_code}).",
                                 last or "Süreç hata iletisi bırakmadı.",
                                 "Günlükteki hatayı giderin ve koşuyu Senaryo sayfasından yeniden başlatın.",
                                 files, "\n".join(self._stderr_tail))
        self._outcome = ErrorPanel(report, self)
        if outcome == "cancelled":
            self._outcome.pill.set_status(Status.WARN, "İptal")
        job_layout = self.jobGroup.layout()
        # Above the chart: what stopped and what is left matters more than the arc values.
        job_layout.insertWidget(job_layout.indexOf(self.stages) + 1, self._outcome)

    def _capture_result(self, line):
        """Take the result that the job reports; the log gets a readable line, not the JSON."""
        try:
            info = json.loads(line.removeprefix(_RESULT_PREFIX))
            if not isinstance(info, dict):
                raise ValueError("Sonuç bildirimi nesne olmalı.")
            path = Path(info["result_path"]).resolve()
            folder = Path(self._job_context["folder"]).resolve()
            completion = json.loads((folder / "completed.json").read_text(encoding="utf-8"))
            if (info.get("schema") != "lunar-od-completed-job-v1" or info.get("run_id") != self._job_context["run_id"]
                    or path.parent != folder or not path.name.endswith(("_arc_solutions.csv", "_ukf_updates.csv"))
                    or not path.is_file() or completion != info):
                raise ValueError("Koşu kimliği veya tamamlanma kaydı uyuşmuyor.")
            self._pending_result = path
            self._log.append_info(f"Sonuç: {display_path(path)}")
        except (ValueError, TypeError, KeyError, OSError) as exc:
            self._log.append_warning(f"Sonuç bildirimi geçersiz: {exc}")

    def _open_console(self):
        if self._result_path is not None and hasattr(self.window(), "open_in_result_console"):
            self.window().open_in_result_console(self._result_path)

    def shutdown(self):
        if self._worker.is_running:
            self._cancelled = True
            self._worker.cancel()
            self._worker._proc.waitForFinished(2000)


def _quote_arg(arg: str) -> str:
    text = str(arg)
    if not text or any(ch.isspace() for ch in text):
        return f'"{text}"'
    return text
