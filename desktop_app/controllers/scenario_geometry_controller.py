"""Run the Senaryo geometry preview in its own process (desktop work package D5b).

``ScenarioGeometryController`` writes the current form to a temporary file, starts
``desktop_app/geometry_probe.py`` with ``workers.process_worker.ProcessWorker`` (the UI
thread never loads SPICE) and gives the checked ``LUNAR_OD_GEOMETRY`` document to the
``widgets.scenario_geometry_panel.ScenarioGeometryPanel``. It remembers the submission
text of the computed form, so the panel can say when the form changed afterwards.
"""
from __future__ import annotations

import json
import os
import sys
import tempfile
from collections.abc import Callable
from dataclasses import asdict
from pathlib import Path

from PyQt5.QtCore import QObject, QTimer

from models.scenario_model import ScenarioModel
from services.project_paths import DESKTOP_APP_DIR, PYTHON_PORT
from services.scenario_execution import submission_text
from services.scenario_geometry import geometry_from_json
from widgets.scenario_geometry_panel import ScenarioGeometryPanel
from workers.process_worker import ProcessWorker

__all__ = ["GEOMETRY_TIMEOUT_MS", "ScenarioGeometryController"]

_PREFIX = "LUNAR_OD_GEOMETRY "
#: A long two-way range scenario stays well inside this; a stuck process is stopped.
GEOMETRY_TIMEOUT_MS = 600_000


class ScenarioGeometryController(QObject):
    """Own the geometry process of one Senaryo page."""

    def __init__(self, panel: ScenarioGeometryPanel, model: Callable[[], ScenarioModel],
                 parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.panel = panel
        self._model = model
        self._form_path: Path | None = None
        self._pending: dict | None = None
        self._pending_submission = ""
        self._computed_submission: str | None = None
        self._error = ""
        self._stderr: list[str] = []
        self.worker = ProcessWorker(self)
        self.worker.output_line.connect(self._on_line)
        self.worker.error_line.connect(self._stderr.append)
        self.worker.finished.connect(self._on_finished)
        self._deadline = QTimer(self)
        self._deadline.setSingleShot(True)
        self._deadline.timeout.connect(self._timeout)
        panel.compute_button.clicked.connect(self.start)
        panel.cancel_button.clicked.connect(self.cancel)

    def start(self) -> bool:
        """Compute the geometry of the current form; ``False`` when it is invalid or a run is active."""
        if self.worker.is_running:
            return False
        model = self._model()
        try:
            self._pending_submission = submission_text(model)
        except ValueError as exc:
            self.panel.show_error(str(exc))
            return False
        handle, name = tempfile.mkstemp(prefix="lunar_od_geometry_form_", suffix=".json")
        with os.fdopen(handle, "w", encoding="utf-8") as stream:
            json.dump(asdict(model), stream, ensure_ascii=False)
        self._form_path = Path(name)
        self._pending, self._error, self._stderr[:] = None, "", []
        self.panel.set_running(True)
        self.worker.run(sys.executable, ["-u", str(DESKTOP_APP_DIR / "geometry_probe.py"), name],
                        working_dir=str(PYTHON_PORT), env={"PYTHONIOENCODING": "utf-8", "PYTHONUNBUFFERED": "1"})
        self._deadline.start(GEOMETRY_TIMEOUT_MS)
        return True

    def form_changed(self, submission: str | None) -> None:
        """Tell the panel whether ``submission`` (the form's current text) is the computed one."""
        self.panel.mark_stale(submission != self._computed_submission)

    def cancel(self) -> None:
        if self.worker.is_running:
            self._error = "Durduruldu."
            self.worker.cancel()

    def shutdown(self) -> None:
        self._deadline.stop()
        if self.worker.is_running:
            self.worker.cancel()
            self.worker._proc.waitForFinished(2000)
        self._remove_form()

    def _on_line(self, line: str) -> None:
        if line.startswith(_PREFIX):
            try:
                self._pending = geometry_from_json(json.loads(line.removeprefix(_PREFIX)))
            except ValueError as exc:
                self._error = str(exc)

    def _on_finished(self, code: int) -> None:
        self._deadline.stop()
        self._remove_form()
        if code == 0 and self._pending is not None and not self._error:
            self._computed_submission = self._pending_submission
            self.panel.show_geometry(self._pending)
            self.form_changed(submission_text(self._model()) if self._form_valid() else None)
        else:
            detail = self._error or "\n".join(self._stderr[-6:]) or f"süreç {code} koduyla bitti."
            self.panel.show_error(detail)

    def _form_valid(self) -> bool:
        try:
            submission_text(self._model())
        except ValueError:
            return False
        return True

    def _timeout(self) -> None:
        self._error = f"{GEOMETRY_TIMEOUT_MS // 1000} saniyede tamamlanamadı."
        self.worker.cancel()

    def _remove_form(self) -> None:
        if self._form_path is not None:
            self._form_path.unlink(missing_ok=True)
            self._form_path = None
