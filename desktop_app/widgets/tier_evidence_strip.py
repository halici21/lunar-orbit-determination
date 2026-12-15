"""Arşiv › Test koşuları: one row per test tier with its latest recorded verdict.

Each row shows the tier, a status pill (✓ Geçti, ✕ Kaldı, ↺ Eski, – Kayıt yok), when it
last ran with its counts, and a button that runs the tier again through the Koşu page.
The verdict comes from ``services.test_evidence``; this widget only displays it.
"""
from __future__ import annotations

from collections.abc import Iterable

from PyQt5.QtCore import Qt, pyqtSignal
from PyQt5.QtWidgets import QFrame, QGridLayout, QLabel, QPushButton, QWidget

from services.test_evidence import TRACKED_TIERS, TierEvidence, age_text
from styles.tokens import Status
from styles.workspace_light import set_role
from widgets.status_pill import StatusPill

__all__ = ["TIER_LABELS", "evidence_summary", "TierEvidenceStrip"]

TIER_LABELS = {"commit": "commit · L0+L1+L7", "desktop": "desktop · Qt", "pr": "pr · çekirdekli",
               "nightly": "nightly · tam regresyon"}
_NEEDS_RUN = (Status.STALE, Status.UNKNOWN, Status.FAIL)


def evidence_summary(evidence: TierEvidence) -> str:
    """One line: age, counts and commit of the latest run, or why there is none."""
    record = evidence.record
    if record is None:
        return "Kayıt yok · bu kademe bu çalışma ağacında hiç koşulmadı"
    failed = (record.get("failed") or 0) + (record.get("errors") or 0)
    when = "zaman kayıt yok" if evidence.age is None else age_text(evidence.age)
    commit = str(record.get("commit") or "")[:7] or "commit kayıt yok"
    return (f"{when} · {record.get('passed', 0)} geçti, {failed} başarısız, {record.get('skipped', 0)} atlandı"
            f" · {commit}")


class TierEvidenceStrip(QFrame):
    """Tier rows; ``run_requested`` carries the tier name the user wants to run."""

    run_requested = pyqtSignal(str)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        set_role(self, "tierStrip")
        grid = QGridLayout(self)
        grid.setContentsMargins(12, 10, 12, 10)
        grid.setHorizontalSpacing(12)
        grid.setVerticalSpacing(6)
        grid.setColumnStretch(2, 1)
        self.pills: dict[str, StatusPill] = {}
        self.summaries: dict[str, QLabel] = {}
        self.buttons: dict[str, QPushButton] = {}
        for row, tier in enumerate(TRACKED_TIERS):
            name = QLabel(TIER_LABELS[tier])
            set_role(name, "readoutLabel")
            pill = StatusPill(Status.UNKNOWN)
            summary = QLabel("")
            summary.setTextFormat(Qt.PlainText)
            set_role(summary, "readoutContext")
            button = QPushButton("Çalıştır")
            button.setAccessibleName(f"{tier} kademesini çalıştır")
            button.clicked.connect(lambda _checked, t=tier: self.run_requested.emit(t))
            for column, widget in enumerate((name, pill, summary, button)):
                grid.addWidget(widget, row, column)
            self.pills[tier], self.summaries[tier], self.buttons[tier] = pill, summary, button
        self._running: str | None = None
        self._evidence: tuple[TierEvidence, ...] = ()

    def set_evidence(self, evidence: Iterable[TierEvidence]) -> None:
        self._evidence = tuple(evidence)
        for item in self._evidence:
            reasons = " · ".join(item.reasons)
            self.pills[item.tier].set_status(item.status, rule=reasons or "Güncel commit üzerinde, son 3 gün içinde koşuldu")
            self.summaries[item.tier].setText(evidence_summary(item))
            self.summaries[item.tier].setToolTip(reasons)
            button = self.buttons[item.tier]
            button.setProperty("primary", item.status in _NEEDS_RUN)
            button.style().unpolish(button)
            button.style().polish(button)
        if self._running is not None:
            self.pills[self._running].set_status(Status.RUNNING, rule="Koşu sayfasında çalışıyor")

    def set_running(self, tier: str | None) -> None:
        """Disable every run button while one tier runs; ``None`` enables them again."""
        if tier is not None and tier not in TRACKED_TIERS:
            raise ValueError(f"untracked test tier {tier!r}")
        if self._running is not None and tier is None:
            self.pills[self._running].set_status(Status.UNKNOWN)  # until the re-read evidence says more
        self._running = tier
        for name, button in self.buttons.items():
            button.setEnabled(tier is None)
            button.setText("Çalışıyor…" if name == tier else "Çalıştır")
        self.set_evidence(self._evidence)
