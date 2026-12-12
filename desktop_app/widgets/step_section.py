"""One collapsible step of the Senaryo form (desktop design brief §9.1).

The header names the step; while the step is collapsed a one-line summary of its values
stands under the header, so a collapsed form still says what will run.
"""
from __future__ import annotations

from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QFrame, QLabel, QPushButton, QSizePolicy, QVBoxLayout, QWidget

from styles.workspace_light import set_role

__all__ = ["StepSection"]


class StepSection(QFrame):
    """Header button (number and title), summary line, and a body that opens and closes."""

    def __init__(self, number: int, title: str, body: QWidget, expanded: bool = True,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        if number < 1:
            raise ValueError("step numbers start at 1")
        if not title.strip():
            raise ValueError("a step needs a title")
        self.title = f"{number}. {title}"
        set_role(self, "stepSection")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 8)
        layout.setSpacing(4)
        self.toggle = QPushButton(self)
        self.toggle.setCheckable(True)
        set_role(self.toggle, "stepHeader")
        self.toggle.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
        self.summary = QLabel(self)
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setWordWrap(True)
        set_role(self.summary, "caption")
        layout.addWidget(self.toggle)
        layout.addWidget(self.summary)
        self.body = body
        layout.addWidget(body)
        self.toggle.setChecked(expanded)
        self.toggle.toggled.connect(self._show)
        self._show(expanded)

    def _show(self, expanded: bool) -> None:
        self.body.setVisible(expanded)
        self.summary.setVisible(not expanded)
        self.toggle.setText(f"{self.title}  {'⌄' if expanded else '›'}")

    def set_expanded(self, expanded: bool) -> None:
        self.toggle.setChecked(expanded)

    @property
    def expanded(self) -> bool:
        return self.toggle.isChecked()

    def set_summary(self, text: str) -> None:
        self.summary.setText(text)
        self.summary.setToolTip(text)
