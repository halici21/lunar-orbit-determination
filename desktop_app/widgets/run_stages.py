"""Koşu page progress (desktop design brief §9.2): the stage strip and the per-arc chart.

Both widgets show only what the job reported through its stage events
(``services.run_stages``); nothing here advances on a timer.
"""
from __future__ import annotations

from collections.abc import Sequence

import pyqtgraph as pg
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QHBoxLayout, QLabel, QProgressBar, QStackedWidget, QVBoxLayout, QWidget

from services.run_stages import QUANTITY_LABELS, STAGE_LABELS, STAGES, ArcEvent, StageTracker
from styles.motion import start_pulse, stop_pulse
from styles.theme import C
from styles.tokens import Status
from styles.workspace_light import set_role
from widgets.states import EmptyState

__all__ = ["StageProgress", "ArcChart", "STEP_STATES"]

#: Up to this many arcs every arc number gets its own tick; more arcs use automatic ticks.
_LABELLED_ARCS_MAX = 20

#: Step state → (glyph, status colour of the ``statusPill`` role). Glyph and word carry
#: the state; colour only repeats it (brief §4.5).
STEP_STATES: dict[str, tuple[str, Status]] = {
    "pending": ("○", Status.UNKNOWN),
    "active": ("●", Status.RUNNING),
    "done": ("✓", Status.PASS),
    "failed": ("✕", Status.FAIL),
    "cancelled": ("■", Status.WARN),
}


class StageProgress(QWidget):
    """Four steps (kernel yükleme → ölçüm üretimi → yay i/N → rapor) and the arc bar."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        row = QHBoxLayout()
        self.steps: dict[str, QLabel] = {}
        for index, stage in enumerate(STAGES):
            if index:
                arrow = QLabel("→")
                set_role(arrow, "caption")
                row.addWidget(arrow)
            label = QLabel()
            label.setTextFormat(Qt.PlainText)
            set_role(label, "statusPill")
            self.steps[stage] = label
            row.addWidget(label)
        row.addStretch()
        layout.addLayout(row)
        self.arc_bar = QProgressBar()
        # The solve step already reads "Yay çözümü i/N"; the bar repeats it without text.
        self.arc_bar.setTextVisible(False)
        self.arc_bar.setMaximumHeight(6)
        layout.addWidget(self.arc_bar)
        self.note = QLabel()
        self.note.setWordWrap(True)
        set_role(self.note, "caption")
        layout.addWidget(self.note)
        self.reset()

    def reset(self) -> None:
        for stage in STAGES:
            self._set_step(stage, "pending")
        self.arc_bar.setVisible(False)
        self.note.setText("Aşamalar koşu süreci bildirdikçe ilerler.")

    def step_state(self, stage: str) -> str:
        return str(self.steps[stage].property("stepState"))

    def show_tracker(self, tracker: StageTracker) -> None:
        reached = -1 if tracker.stage is None else STAGES.index(tracker.stage)
        for index, stage in enumerate(STAGES):
            self._set_step(stage, "done" if index < reached else "active" if index == reached else "pending")
        if tracker.arc_count is not None:
            self.arc_bar.setRange(0, tracker.arc_count)
            self.arc_bar.setValue(tracker.arcs_done)
            self.arc_bar.setVisible(True)
            self._set_step("solve", self.step_state("solve"), f"{tracker.arcs_done}/{tracker.arc_count}")

    def finish(self, outcome: str, tracker: StageTracker) -> None:
        """Mark the end: ``done`` closes every step; ``failed``/``cancelled`` mark the active one."""
        if outcome == "done":
            for stage in STAGES:
                self._set_step(stage, "done")
            self.note.setText("Bütün aşamalar bitti.")
            return
        stage = tracker.stage or STAGES[0]
        self._set_step(stage, outcome)
        word = "durdu" if outcome == "failed" else "iptal edildi"
        self.note.setText(f"Koşu {STAGE_LABELS[stage].lower()} aşamasında {word}.")

    def invalidate(self, message: str) -> None:
        self.note.setText(f"Aşama bildirimi geçersiz; aşamalar artık izlenmiyor: {message}")

    def _set_step(self, stage: str, state: str, detail: str = "") -> None:
        glyph, status = STEP_STATES[state]
        label = self.steps[stage]
        text = f"{glyph} {STAGE_LABELS[stage]}" + (f" {detail}" if detail else "")
        label.setText(text)
        label.setAccessibleName(text)
        label.setProperty("stepState", state)
        label.setProperty("status", status.value)
        label.style().unpolish(label)
        label.style().polish(label)
        (start_pulse if state == "active" else stop_pulse)(label)


class ArcChart(QStackedWidget):
    """One point per finished arc: the quantity the estimator reports for it."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.empty = EmptyState("Henüz biten yay yok", "Her yay bittiğinde çözücünün bildirdiği değer burada "
                                "bir nokta olarak görünür.")
        self.plot = pg.PlotWidget(background=C.BG_PLOT)
        self.plot.setLabel("bottom", "Yay")
        self.plot.getAxis("left").enableAutoSIPrefix(False)  # the label names the unit: no "(x0.001)" scale
        self.plot.showGrid(x=True, y=True, alpha=0.25)
        self.plot.setMenuEnabled(False)
        self.addWidget(self.empty)
        self.addWidget(self.plot)
        self.quantity = ""

    def reset(self) -> None:
        self.quantity = ""
        self.plot.clear()
        self.setCurrentWidget(self.empty)

    def _set_axis(self, quantity: str) -> None:
        """The quantity comes from the first arc event; a cost uses a log axis, NIS its expected 1."""
        self.quantity = quantity
        self.plot.clear()
        self.plot.setLabel("left", QUANTITY_LABELS[quantity])
        self.plot.setLogMode(y=quantity == "final_cost")
        if quantity == "normalized_mean_nis":
            self.plot.addItem(pg.InfiniteLine(1.0, angle=0, pen=pg.mkPen(C.TEXT_MUTED, style=Qt.DashLine)))

    def set_arcs(self, arcs: Sequence[ArcEvent]) -> None:
        if arcs and arcs[0].quantity != self.quantity:
            self._set_axis(arcs[0].quantity)
        log_y = self.quantity == "final_cost"
        # A zero cost has no logarithm; 1e-300 keeps it on the axis (same floor as ConvergenceView).
        points = [(arc.index + 1, max(arc.value, 1e-300) if log_y else arc.value)
                  for arc in arcs if arc.value is not None]
        for item in list(self.plot.listDataItems()):
            self.plot.removeItem(item)
        if not points:
            self.setCurrentWidget(self.empty)
            return
        x, y = zip(*points)
        bottom = self.plot.getAxis("bottom")
        bottom.setTicks([[(k, str(k)) for k in x]] if len(x) <= _LABELLED_ARCS_MAX else None)
        self.plot.plot(list(x), list(y), pen=pg.mkPen(C.NAV_ACTIVE, width=2), symbol="o", symbolSize=7,
                       symbolBrush=C.NAV_ACTIVE)
        self.setCurrentWidget(self.plot)

    @property
    def point_count(self) -> int:
        return sum(len(item.getData()[0]) for item in self.plot.listDataItems())
