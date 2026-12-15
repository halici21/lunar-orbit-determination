"""Empty and failure states (desktop design brief §7, "EmptyState" and "ErrorPanel").

An empty state is an instrument waiting for input: it may show a dimmed preview of what
will appear and offers the one action that fills it. A failure states what failed, why,
what to do next and whether partial results exist; technical details stay behind a
disclosure.
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (
    QFrame, QGraphicsOpacityEffect, QLabel, QPlainTextEdit, QPushButton, QVBoxLayout, QWidget,
)

from styles.tokens import SPACING_PX, Status
from styles.workspace_light import set_role
from widgets.status_pill import StatusPill

__all__ = ["EmptyState", "ErrorReport", "ErrorPanel"]

#: Opacity of the preview in an empty state: visible structure, no claim.
_PREVIEW_OPACITY = 0.35


def _label(text: str, role: str, parent: QWidget) -> QLabel:
    label = QLabel(text, parent)
    label.setTextFormat(Qt.PlainText)
    label.setWordWrap(True)
    return set_role(label, role)


class EmptyState(QWidget):
    """Title, one sentence, an optional dimmed preview and at most one action."""

    def __init__(self, title: str, text: str, action_text: str = "",
                 on_action: Callable[[], None] | None = None, preview: QWidget | None = None,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        if bool(action_text) != (on_action is not None):
            raise ValueError("an empty-state action needs both its text and its callback")
        layout = QVBoxLayout(self)
        layout.setSpacing(SPACING_PX[2])
        layout.addStretch()
        self.preview = preview
        if preview is not None:
            effect = QGraphicsOpacityEffect(preview)
            effect.setOpacity(_PREVIEW_OPACITY)
            preview.setGraphicsEffect(effect)
            preview.setEnabled(False)
            layout.addWidget(preview, 0, Qt.AlignHCenter)
        self.title = _label(title, "stateTitle", self)
        self.text = _label(text, "stateText", self)
        for label in (self.title, self.text):
            label.setAlignment(Qt.AlignHCenter)
            layout.addWidget(label)
        self.action = None
        if on_action is not None:
            self.action = QPushButton(action_text, self)
            self.action.setProperty("primary", True)
            self.action.clicked.connect(on_action)
            layout.addWidget(self.action, 0, Qt.AlignHCenter)
        layout.addStretch()


@dataclass(frozen=True)
class ErrorReport:
    """A failure as the user needs it (desktop UX workflow, "Error handling")."""
    what: str
    why: str
    next_step: str
    partial_results: tuple[str, ...] = ()
    details: str = ""

    def __post_init__(self) -> None:
        missing = [name for name in ("what", "why", "next_step") if not getattr(self, name).strip()]
        if missing:
            raise ValueError(f"an error report needs {', '.join(missing)}")


class ErrorPanel(QFrame):
    """Shows one :class:`ErrorReport`; details open on request."""

    def __init__(self, report: ErrorReport, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        set_role(self, "errorPanel")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(*(SPACING_PX[3],) * 4)
        layout.setSpacing(SPACING_PX[1])
        self.pill = StatusPill(Status.FAIL, parent=self)
        self.what = _label(report.what, "stateTitle", self)
        self.why = _label(f"Neden: {report.why}", "stateText", self)
        self.next_step = _label(f"Ne yapmalı: {report.next_step}", "stateText", self)
        partial = ("Kısmi sonuçlar: " + ", ".join(report.partial_results)
                   if report.partial_results else "Kısmi sonuç yok.")
        self.partial = _label(partial, "stateText", self)
        for widget in (self.pill, self.what, self.why, self.next_step, self.partial):
            layout.addWidget(widget, 0, Qt.AlignLeft if widget is self.pill else Qt.Alignment())
        self.details = QPlainTextEdit(report.details, self)
        self.details.setReadOnly(True)
        set_role(self.details, "log")
        self.details.setVisible(False)
        self.toggle = QPushButton("Teknik ayrıntılar ▸", self)
        set_role(self.toggle, "disclosure")
        self.toggle.setEnabled(bool(report.details))
        self.toggle.clicked.connect(self._toggle_details)
        layout.addWidget(self.toggle, 0, Qt.AlignLeft)
        layout.addWidget(self.details)
        self.report = report

    def _toggle_details(self) -> None:
        shown = not self.details.isVisible()
        self.details.setVisible(shown)
        self.toggle.setText("Teknik ayrıntılar ▾" if shown else "Teknik ayrıntılar ▸")
