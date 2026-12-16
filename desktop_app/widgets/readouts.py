"""Hero value and metric tiles: one recorded number with its unit, frame and epoch.

Desktop design brief §4.2, §4.4, §4.6 and §7. A readout shows a value that the record
holds; it never computes or fills one. ``None`` and non-finite values are shown as
``–`` with the status "Kayıt yok", not as zero.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QFrame, QHBoxLayout, QLabel, QVBoxLayout, QWidget

from styles.tokens import SPACING_PX, Status
from styles.workspace_light import set_role
from widgets.status_pill import StatusPill

__all__ = ["Reading", "Readout", "HeroValue", "MetricTile", "format_reading"]

_MISSING = "–"


@dataclass(frozen=True)
class Reading:
    """One displayed quantity. ``context`` names frame and epoch, e.g. ``"RIC · 2026-09-18 04:10 TDB"``."""
    label: str
    value: float | None
    unit: str
    decimals: int = 2
    context: str = ""
    status: Status | None = None
    rule: str = ""

    def __post_init__(self) -> None:
        if not self.label.strip():
            raise ValueError("a reading needs a label")
        if self.value is not None and not self.unit.strip():
            raise ValueError(f"reading {self.label!r} has a value but no unit")
        if not 0 <= self.decimals <= 12:
            raise ValueError(f"decimals must be in [0, 12], got {self.decimals}")

    @property
    def recorded(self) -> bool:
        return self.value is not None and math.isfinite(self.value)


def format_reading(reading: Reading) -> str:
    """The number as shown: fixed decimals, or ``–`` when the record has no finite value."""
    return f"{reading.value:.{reading.decimals}f}" if reading.recorded else _MISSING


class Readout(QFrame):
    """Label, value with unit, context line and an optional status pill."""
    VALUE_ROLE = "metricValue"

    def __init__(self, reading: Reading, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACING_PX[0])
        self.label = self._text("readoutLabel")
        self.value = self._text(self.VALUE_ROLE)
        self.value.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.unit = self._text("readoutUnit")
        self.context = self._text("readoutContext")
        self.pill = StatusPill(parent=self)
        number_row = QHBoxLayout()
        number_row.setSpacing(SPACING_PX[1])
        number_row.addWidget(self.value, 0, Qt.AlignBaseline)
        number_row.addWidget(self.unit, 0, Qt.AlignBaseline)
        number_row.addStretch()
        layout.addWidget(self.label)
        layout.addLayout(number_row)
        layout.addWidget(self.context)
        layout.addWidget(self.pill, 0, Qt.AlignLeft)
        self.reading = reading
        self.set_reading(reading)

    def _text(self, role: str) -> QLabel:
        label = QLabel(self)
        label.setTextFormat(Qt.PlainText)
        return set_role(label, role)

    def set_reading(self, reading: Reading) -> None:
        self.reading = reading
        self.label.setText(reading.label)
        self.value.setText(format_reading(reading))
        self.unit.setText(reading.unit if reading.recorded else "")
        self.context.setText(reading.context)
        self.context.setVisible(bool(reading.context))
        status = reading.status if reading.recorded else Status.UNKNOWN
        if status is not None:
            self.pill.set_status(status, rule=reading.rule)
        self.pill.setVisible(status is not None)
        spoken = f"{reading.label}: {format_reading(reading)} {self.unit.text()}".strip()
        self.setAccessibleName(f"{spoken}, {reading.context}" if reading.context else spoken)


class HeroValue(Readout):
    """The verdict number of a screen; at most one per screen (brief §6.2)."""
    VALUE_ROLE = "heroValue"


class MetricTile(Readout):
    """A secondary number under the hero value."""
    VALUE_ROLE = "metricValue"
