"""Accent bar beside the highlighted sidebar entry; it glides when the location changes.

The checked entry keeps its own highlight (``workspaceNavButton:checked``), so the bar
only shows where the selection came from. With motion off it jumps.
"""
from __future__ import annotations

from PyQt5.QtCore import QEvent, QObject, QRect, Qt
from PyQt5.QtWidgets import QFrame, QWidget

from styles.motion import BASE_MS, animate_value
from styles.workspace_light import set_role

__all__ = ["NavIndicator"]

WIDTH_PX = 3
INSET_PX = 7  #: vertical inset inside the entry, so the bar reads as a mark, not a border


class NavIndicator(QFrame):
    """Child of the sidebar widget; :meth:`follow` moves it to an entry button."""

    def __init__(self, parent: QWidget) -> None:
        super().__init__(parent)
        set_role(self, "navIndicator")
        self.setAttribute(Qt.WA_TransparentForMouseEvents)
        self.target: QWidget | None = None
        self._animation = None
        self.hide()

    def follow(self, button: QWidget | None) -> None:
        """Glide to ``button``; ``None`` hides the bar (a location with no sidebar entry)."""
        if button is self.target:
            return
        if self.target is not None:
            self.target.removeEventFilter(self)
        self.target = button
        self._stop()
        if button is None:
            self.hide()
            return
        button.installEventFilter(self)
        end = self.rect_for(button)
        start = self.geometry() if self.isVisible() else end
        self.show()
        self.raise_()
        self._animation = animate_value(self, start, end, BASE_MS, self.setGeometry)
        if self._animation is not None:
            self._animation.finished.connect(self._forget)

    @staticmethod
    def rect_for(button: QWidget) -> QRect:
        g = button.geometry()
        return QRect(g.x(), g.y() + INSET_PX, WIDTH_PX, max(0, g.height() - 2 * INSET_PX))

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:  # noqa: N802 - Qt override
        # The sidebar re-lays out (window resize, font load): snap to the entry at once.
        if watched is self.target and event.type() in (QEvent.Move, QEvent.Resize):
            self._stop()
            self.setGeometry(self.rect_for(self.target))
        return False

    def _stop(self) -> None:
        if self._animation is not None:
            self._animation.stop()  # DeleteWhenStopped releases it
            self._animation = None

    def _forget(self) -> None:
        self._animation = None
