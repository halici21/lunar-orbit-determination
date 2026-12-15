"""A status shown as glyph, word and colour, never by colour alone (desktop design brief §4.5).

The colour comes from the ``statusPill`` role of the workspace stylesheet
(``styles.workspace_light``), so the pill follows the active palette.
"""
from __future__ import annotations

from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QLabel, QSizePolicy, QWidget

from styles.motion import start_pulse, stop_pulse
from styles.tokens import STATUS_SPECS, Status
from styles.workspace_light import set_role

__all__ = ["StatusPill", "status_text"]


def status_text(status: Status, detail: str = "") -> str:
    """Visible text of a status: ``"✓ Geçti"`` or ``"✓ Geçti · 97 %"`` with a detail."""
    spec = STATUS_SPECS[Status(status)]
    return f"{spec.glyph} {spec.word}" + (f" · {detail}" if detail else "")


class StatusPill(QLabel):
    """One status. ``rule`` explains in the tooltip which check produced it."""

    def __init__(self, status: Status = Status.UNKNOWN, detail: str = "", rule: str = "",
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setTextFormat(Qt.PlainText)
        self.setAlignment(Qt.AlignCenter)
        self.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
        self.status = Status.UNKNOWN
        set_role(self, "statusPill")
        self.set_status(status, detail, rule)

    def set_status(self, status: Status, detail: str = "", rule: str = "") -> None:
        self.status = Status(status)
        text = status_text(self.status, detail)
        self.setText(text)
        self.setAccessibleName(text)
        self.setToolTip(rule)
        self.setProperty("status", self.status.value)
        # Re-polish so the [status=...] selector of the stylesheet applies the new colour.
        self.style().unpolish(self)
        self.style().polish(self)
        # A running job breathes; the glyph and word already say it, so motion adds nothing new.
        if self.status is Status.RUNNING:
            start_pulse(self)
        else:
            stop_pulse(self)
