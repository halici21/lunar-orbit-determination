"""PyQtGraph diagnostics using the original recorded row IDs and elapsed seconds."""
from __future__ import annotations

import bisect
import math

import numpy as np
from numpy.typing import NDArray
from PyQt5.QtCore import Qt, pyqtSignal
from PyQt5.QtGui import QFocusEvent, QKeyEvent, QMouseEvent, QWheelEvent
from PyQt5.QtWidgets import QLabel, QVBoxLayout, QWidget
import pyqtgraph as pg

from services.tracking_results import TrackingResults
from styles.theme import C

__all__ = ["TrackingChart"]

_BUCKETS = 1600


def _segments(
    x: NDArray[np.float64], y: NDArray[np.float64], arcs: tuple[int, ...],
    lo: float, hi: float,
) -> tuple[NDArray[np.intp], NDArray[np.bool_]]:
    """Preserve bucket extrema and endpoints without joining arcs or missing values."""
    valid = np.flatnonzero(np.isfinite(y))
    arc_ids = np.asarray(arcs)
    breaks = (np.diff(valid) != 1) | (arc_ids[valid[:-1]] != arc_ids[valid[1:]])
    groups = np.cumsum(np.r_[False, breaks])[:valid.size]
    if valid.size > _BUCKETS:
        buckets = ((x[valid] - lo) / (hi - lo) * _BUCKETS).astype(np.intp)
        starts = np.r_[0, np.flatnonzero(breaks | (np.diff(buckets) != 0)) + 1]
        keep = []
        for start, end in zip(starts, np.r_[starts[1:], valid.size]):
            values = y[valid[start:end]]
            keep.extend((start, end - 1, start + values.argmin(), start + values.argmax()))
        subset = np.unique(keep)
        valid, groups = valid[subset], groups[subset]
    connect = np.zeros(valid.size, dtype=np.bool_)
    connect[:-1] = groups[:-1] == groups[1:]
    return valid, connect


class TrackingChart(QWidget):
    selected = pyqtSignal(int)
    zoomRequested = pyqtSignal(float, float)
    stepRequested = pyqtSignal(int)

    def __init__(self, key: str, title: str, unit: str, bls_key: str | None = None,
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.key, self.title, self.unit, self.bls_key = key, title, unit, bls_key
        self.result: TrackingResults | None = None
        self.indices: tuple[int, ...] = ()
        self.time_range = (0., 1.)
        self.selected_index: int | None = None
        self.linear = False
        self._times: list[float] = []
        self._options = (self.linear, self.title)
        self.setMinimumSize(220, 165)
        self.setFocusPolicy(Qt.StrongFocus)
        self.setAccessibleName(f"{title}, {unit}. Sol ve sağ okla kayıt seçin.")
        self.setToolTip("Tıkla: kaydı seç · Tekerlek veya +/−: ortak zaman aralığı")
        self._build_plot()
        self._refresh_series()
        self.cursor.hide()

    def _build_plot(self) -> None:
        self.plot = pg.PlotWidget(background=C.BG_PLOT)
        self.plot.setAttribute(Qt.WA_TransparentForMouseEvents)
        self.plot.setFocusPolicy(Qt.NoFocus)
        self.plot.viewport().setFocusPolicy(Qt.NoFocus)
        self.axes = self.plot.getPlotItem()
        self.axes.hideButtons()
        self.axes.setMenuEnabled(False)
        self.axes.disableAutoRange()
        self.axes.showGrid(y=True, alpha=.2)
        for side in ("bottom", "left"):
            axis = self.axes.getAxis(side)
            axis.setTextPen(C.TEXT_MUTED)
            axis.setPen(C.BORDER_MID)
            axis.enableAutoSIPrefix(False)
        self.axes.setLabel("bottom", "Geçen süre", units="s", color=C.TEXT_MUTED)
        self.axes.getAxis("left").setWidth(48)
        self.curve = self.axes.plot()
        self.batch_points = self.axes.plot(pen=None, symbol="o", symbolSize=7,
                                          symbolBrush=C.BG_PLOT, symbolPen=C.NAV_ACTIVE)
        self.marker = self.axes.plot(pen=None, symbol="o", symbolSize=9, symbolBrush=C.NAV_ACTIVE,
                                     symbolPen=C.BG_PLOT)
        self.cursor = pg.InfiniteLine(angle=90, pen=pg.mkPen(C.NAV_ACTIVE, style=Qt.DotLine))
        self.axes.addItem(self.cursor, ignoreBounds=True)
        self.message = pg.TextItem(color=C.TEXT_MUTED, anchor=(.5, .5))
        self.axes.addItem(self.message, ignoreBounds=True)
        self.caption = QLabel()
        self.caption.setProperty("role", "caption")
        self.caption.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(1)
        layout.addWidget(self.plot, 1)
        layout.addWidget(self.caption)

    def set_data(self, result: TrackingResults | None, indices: tuple[int, ...],
                 time_range: tuple[float, float], selected: int | None) -> None:
        source_changed = result is not self.result or indices is not self.indices
        options = (self.linear, self.title)
        redraw = source_changed or time_range != self.time_range or self._options != options
        if source_changed:
            self._times = [result.updates[i]["t_s"] for i in indices] if result else []
        self.result, self.indices, self.time_range, self.selected_index = result, indices, time_range, selected
        if redraw:
            self._options = options
            self._refresh_series()
        self._move_cursor()

    def _refresh_series(self) -> None:
        result = self.result
        rows = [result.updates[i] for i in self.indices] if result else []
        batch = bool(result and result.metadata.get("record_kind") == "arc_solution")
        lo, hi = self.time_range
        x = np.asarray(self._times, dtype=np.float64)
        y = np.asarray([row.get(self.key) for row in rows], dtype=np.float64)
        arc_ids = tuple(row["arc_id"] for row in rows)
        references = self._bls_points(result, rows)
        values = np.r_[y[np.isfinite(y)], [point[1] for point in references]]
        log = not self.linear and self.key != "normalized_nis" and values.size > 0 and bool((values > 0).all())
        self.axes.setLogMode(y=log)
        self.axes.setTitle(f"{self.title} · {self.unit}", color=C.TEXT_PRIMARY, size="10pt")
        label = f"○ {result.metadata.get('estimator_type', 'Çözücü').upper()} yay çözümü" if batch else "UKF güncellemesi"
        if references:
            label += " · ○ BLS yay sonu"
        self.caption.setText(f"{label} · {'logaritmik' if log else 'doğrusal'}" if values.size else "")
        points, connect = _segments(x, y, arc_ids, lo, hi)
        self.curve.setData(x[points], y[points], connect=connect,
                           pen=None if batch else pg.mkPen(C.TEXT_PRIMARY),
                           symbol="o" if batch or points.size < 400 else None,
                           symbolSize=7 if batch else 4, symbolPen=C.TEXT_PRIMARY,
                           symbolBrush=C.BG_PLOT if batch else C.TEXT_PRIMARY)
        times, errors = zip(*references) if references else ((), ())
        self.batch_points.setData(times, errors)
        self._set_axes(lo, hi, values, log)
        self.message.setText("" if values.size else ("Bu tanılama alanı kaynakta yok" if rows else "Bu görünümde kayıt yok"))

    def _bls_points(self, result: TrackingResults | None, rows: list[dict]) -> list[tuple[float, float]]:
        if not result or self.bls_key is None:
            return []
        lo, hi = self.time_range
        visible_arcs = {row["arc_id"] for row in rows if row.get(self.key) is not None}
        return [(arc["end_s"], arc[self.bls_key]) for arc in result.arcs
                if arc["arc_id"] in visible_arcs and lo <= arc["end_s"] <= hi]

    def _set_axes(self, lo: float, hi: float, values: NDArray[np.float64], log: bool) -> None:
        low, high = 0., 1.
        if values.size:
            maximum = float(values.max())
            if log:
                low = float(math.floor(math.log10(float(values.min()))))
                high = max(low + 1., math.ceil(math.log10(maximum)))
            else:
                high = max(1e-12, maximum + maximum * .075)
                if not math.isfinite(high):
                    high = maximum
        self.axes.setRange(xRange=(lo, hi), yRange=(low, high), padding=0, disableAutoRange=True)
        self.message.setPos(lo + (hi - lo) / 2, low + (high - low) / 2)

    def _move_cursor(self) -> None:
        row = self.result.updates[self.selected_index] if self.result and self.selected_index is not None else None
        if not row:
            self.cursor.hide()
            self.marker.clear()
            return
        t_s = row["t_s"]
        self.cursor.setValue(t_s)
        self.cursor.show()
        if row.get(self.key) is None:
            self.marker.clear()
        else:
            self.marker.setData([t_s], [row[self.key]])

    def _time_at(self, x: int) -> float:
        rect = self.axes.getViewBox().sceneBoundingRect()
        left = self.plot.mapFromScene(rect.topLeft()).x()
        right = self.plot.mapFromScene(rect.topRight()).x()
        lo, hi = self.time_range
        return lo + max(0., min(1., (x - left) / max(1, right - left))) * (hi - lo)

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.LeftButton and self._times:
            target = self._time_at(event.x())
            i = bisect.bisect_left(self._times, target)
            neighbors = (n for n in (i - 1, i) if 0 <= n < len(self._times))
            self.selected.emit(self.indices[min(neighbors, key=lambda n: abs(self._times[n] - target))])
            self.setFocus()
            event.accept()
        else:
            super().mousePressEvent(event)

    def wheelEvent(self, event: QWheelEvent) -> None:
        if self.result and event.angleDelta().y():
            self._zoom(self._time_at(round(event.position().x())), math.exp(-event.angleDelta().y() * .002))
            event.accept()
        else:
            super().wheelEvent(event)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if event.key() in (Qt.Key_Left, Qt.Key_Right):
            self.stepRequested.emit(-1 if event.key() == Qt.Key_Left else 1)
        elif event.key() in (Qt.Key_Plus, Qt.Key_Equal, Qt.Key_Minus):
            lo, hi = self.time_range
            self._zoom(lo + (hi - lo) / 2, 1.4 if event.key() == Qt.Key_Minus else .7)
        else:
            super().keyPressEvent(event)

    def focusInEvent(self, event: QFocusEvent) -> None:
        self.axes.getViewBox().setBorder(pg.mkPen(C.NAV_ACTIVE))
        super().focusInEvent(event)

    def focusOutEvent(self, event: QFocusEvent) -> None:
        self.axes.getViewBox().setBorder(None)
        super().focusOutEvent(event)

    def _zoom(self, t_s: float, factor: float) -> None:
        lo, hi = self.time_range
        self.zoomRequested.emit(t_s - (t_s - lo) * factor, t_s + (hi - t_s) * factor)
