"""Shared bottom drawer "Günlük · Mesajlar · Tanılama" (design brief §5.3).

One collapsible drawer under every page holds the run log, the history of status
messages and the environment diagnostics. The Koşu page opens it; other pages keep the
state the user chose. The drawer only shows records: it never re-runs a check.
"""
from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from datetime import datetime

from PyQt5.QtCore import Qt, pyqtSignal
from PyQt5.QtWidgets import (QAbstractItemView, QFrame, QHBoxLayout, QHeaderView, QLabel,
                             QPlainTextEdit, QPushButton, QSizePolicy, QTableWidget, QTableWidgetItem,
                             QTabWidget, QVBoxLayout, QWidget)

from styles.motion import SLOW_MS, animate_value
from styles.tokens import Status
from styles.workspace_light import set_role
from widgets.status_pill import status_text

__all__ = ["TAB_TITLES", "DRAWER_HEIGHT_PX", "MESSAGE_LIMIT", "Diagnostic", "diagnostics_from_report",
           "BottomDrawer"]

TAB_TITLES = ("Günlük", "Mesajlar", "Tanılama")
#: Expanded height: about eight log lines at the 13 px body size plus the tab bar, so a
#: 900 px window keeps more than half of its height for the page.
DRAWER_HEIGHT_PX = 200
#: Message history kept in memory; older lines are dropped first.
MESSAGE_LIMIT = 500
_CHECK_STATUS = {"ok": Status.PASS, "warning": Status.WARN, "error": Status.FAIL, "pending": Status.UNKNOWN}
_ORDER = {Status.FAIL: 0, Status.WARN: 1, Status.UNKNOWN: 2, Status.PASS: 3}


@dataclass(frozen=True)
class Diagnostic:
    """One recorded environment check."""

    name: str
    status: Status
    detail: str

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a diagnostic needs a name")
        object.__setattr__(self, "status", Status(self.status))


def diagnostics_from_report(report: dict | None) -> tuple[Diagnostic, ...]:
    """Environment report rows, failures first; an unknown status string raises."""
    if not report:
        return ()
    rows = []
    for record in (*report.get("checks", ()), *report.get("kernels", ())):
        if record["status"] not in _CHECK_STATUS:
            raise ValueError(f"unknown environment check status {record['status']!r}")
        rows.append(Diagnostic(record["name"], _CHECK_STATUS[record["status"]], str(record.get("detail", ""))))
    return tuple(sorted(rows, key=lambda row: _ORDER[row.status]))


class BottomDrawer(QFrame):
    """Collapsible tabbed drawer; ``expanded_changed`` reports every state change."""

    expanded_changed = pyqtSignal(bool)

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        set_role(self, "bottomDrawer")
        self.setSizePolicy(QSizePolicy.Preferred, QSizePolicy.Maximum)  # a high window gives its height to the page
        layout = QVBoxLayout(self)
        layout.setContentsMargins(16, 4, 16, 6)
        layout.setSpacing(4)
        header = QHBoxLayout()
        self.toggle = QPushButton()
        self.toggle.setCheckable(True)
        self.toggle.setFlat(True)
        self.toggle.setAccessibleName("Günlük, mesajlar ve tanılama çekmecesi")
        self.toggle.toggled.connect(self._on_toggled)
        header.addWidget(self.toggle)
        self.latest = QLabel("")
        self.latest.setTextFormat(Qt.PlainText)
        set_role(self.latest, "caption")
        header.addWidget(self.latest, 1)
        layout.addLayout(header)

        self.tabs = QTabWidget()
        self.log_host = QWidget()
        self._log_layout = QVBoxLayout(self.log_host)
        self._log_layout.setContentsMargins(0, 0, 0, 0)
        self.log_placeholder = QLabel("Henüz çalışan bir koşu yok. Senaryo sayfasından başlatın.")
        set_role(self.log_placeholder, "caption")
        self._log_layout.addWidget(self.log_placeholder, 0, Qt.AlignTop)
        self.messages = QPlainTextEdit()
        self.messages.setReadOnly(True)
        self.messages.setMaximumBlockCount(MESSAGE_LIMIT)
        self.messages.setPlaceholderText("Henüz mesaj yok.")
        set_role(self.messages, "log")
        self.diagnostics = QTableWidget(0, 3)
        self.diagnostics.setHorizontalHeaderLabels(["Bileşen / dosya", "Durum", "Ayrıntı"])
        self.diagnostics.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.diagnostics.verticalHeader().hide()
        self.diagnostics.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        for widget, title in zip((self.log_host, self.messages, self.diagnostics), TAB_TITLES):
            self.tabs.addTab(widget, title)
        self.tabs.setFixedHeight(DRAWER_HEIGHT_PX)
        layout.addWidget(self.tabs)
        self.log_widget: QWidget | None = None
        self._animation = None
        self.set_expanded(False)

    # ------------------------------------------------------------------
    def is_expanded(self) -> bool:
        return self.toggle.isChecked()

    def set_expanded(self, expanded: bool) -> None:
        if self.toggle.isChecked() != expanded:
            self.toggle.setChecked(expanded)  # emits through _on_toggled
        else:
            self._on_toggled(expanded)

    def show_tab(self, title: str) -> None:
        self.tabs.setCurrentIndex(TAB_TITLES.index(title))

    def attach_log(self, widget: QWidget) -> None:
        """Host the run log; the drawer owns it from now on."""
        if self.log_widget is not None:
            raise ValueError("the drawer already hosts a run log")
        self.log_placeholder.hide()
        self._log_layout.addWidget(widget, 1)
        self.log_widget = widget

    def add_message(self, text: str, when: datetime | None = None) -> None:
        """Append one status message with its local wall-clock time."""
        stamp = (when or datetime.now()).strftime("%H:%M:%S")
        self.messages.appendPlainText(f"{stamp}  {text}")
        self.latest.setText(text)

    def set_diagnostics(self, rows: Iterable[Diagnostic]) -> None:
        rows = tuple(rows)
        self.diagnostics.setRowCount(len(rows))
        for index, row in enumerate(rows):
            for column, text in enumerate((row.name, status_text(row.status), row.detail)):
                item = QTableWidgetItem(text)
                item.setToolTip(text)
                self.diagnostics.setItem(index, column, item)
        problems = sum(row.status in (Status.FAIL, Status.WARN) for row in rows)
        self.tabs.setTabText(2, f"Tanılama · {problems}" if problems else "Tanılama")

    # ------------------------------------------------------------------
    def _on_toggled(self, expanded: bool) -> None:
        self.toggle.setText(" · ".join(TAB_TITLES) + (" ▾" if expanded else " ▸"))
        self._slide(expanded)
        self.expanded_changed.emit(expanded)

    def _slide(self, expanded: bool) -> None:
        """Open or close the tab area; with motion off the height jumps."""
        if self._animation is not None:
            self._animation.stop()  # DeleteWhenStopped releases it
            self._animation = None
        start = self.tabs.height() if self.tabs.isVisible() else 0
        self.tabs.setVisible(True)
        self._animation = animate_value(self, start, DRAWER_HEIGHT_PX if expanded else 0, SLOW_MS,
                                        self.tabs.setFixedHeight)
        if self._animation is None:
            self._settle()
        else:
            self._animation.finished.connect(self._settle)

    def _settle(self) -> None:
        self._animation = None
        self.tabs.setFixedHeight(DRAWER_HEIGHT_PX)
        self.tabs.setVisible(self.is_expanded())
