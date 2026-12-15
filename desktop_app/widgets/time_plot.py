"""Time-series plot base of the workspace (desktop design brief §8).

* Time axis in UTC calendar time (pyqtgraph ``DateAxisItem`` with ``utcOffset=0``).
  Epochs are POSIX seconds on the UTC scale; the caller converts TDB/ET records at the
  display boundary and says so in the series name.
* The uncertainty is drawn: ``value ± n·σ`` as a filled band from the recorded 1σ.
* Rejected or edited points keep their own marker shape and their count is in the legend.
* All plots added to one :class:`TimeCursorGroup` share one time cursor.

The plot only displays recorded arrays; it never recomputes a statistic.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pyqtgraph as pg
from numpy.typing import NDArray
from PyQt5 import sip
from PyQt5.QtCore import QObject, pyqtSignal
from PyQt5.QtWidgets import QWidget

from styles.theme import C

__all__ = ["TimeSeries", "TimePlot", "TimeCursorGroup", "UTC_AXIS_LABEL"]

UTC_AXIS_LABEL = "Zaman (UTC)"
#: Alpha (0–255) of the σ band fill: the band must not hide the series it surrounds.
_BAND_ALPHA = 60


def _vector(name: str, values: object) -> NDArray[np.float64]:
    array = np.array(values, dtype=np.float64)  # a copy: the caller's array is never touched
    if array.ndim != 1:
        raise ValueError(f"{name} must be one-dimensional, got shape {array.shape}")
    array.setflags(write=False)
    return array


@dataclass(frozen=True)
class TimeSeries:
    """One recorded quantity over time; ``sigma`` is the recorded 1σ in the same unit."""
    name: str
    epochs_utc_posix_s: NDArray[np.float64]
    values: NDArray[np.float64]
    sigma: NDArray[np.float64] | None = None
    rejected: NDArray[np.bool_] | None = field(default=None)

    def __post_init__(self) -> None:
        epochs = _vector("epochs_utc_posix_s", self.epochs_utc_posix_s)
        values = _vector("values", self.values)
        if epochs.size != values.size:
            raise ValueError(f"{epochs.size} epochs but {values.size} values")
        if not np.all(np.isfinite(epochs)) or np.any(np.diff(epochs) < 0):
            raise ValueError("epochs must be finite and non-decreasing")
        object.__setattr__(self, "epochs_utc_posix_s", epochs)
        object.__setattr__(self, "values", values)
        if self.sigma is not None:
            sigma = _vector("sigma", self.sigma)
            if sigma.size != values.size or not np.all(np.isfinite(sigma)) or np.any(sigma < 0):
                raise ValueError("sigma must be finite, non-negative and one per epoch")
            object.__setattr__(self, "sigma", sigma)
        if self.rejected is not None:
            rejected = np.array(self.rejected, dtype=bool)
            if rejected.shape != values.shape:
                raise ValueError("rejected must hold one flag per epoch")
            rejected.setflags(write=False)
            object.__setattr__(self, "rejected", rejected)

    @property
    def accepted_mask(self) -> NDArray[np.bool_]:
        return ~self.rejected if self.rejected is not None else np.ones(self.values.size, dtype=bool)


class TimePlot(pg.PlotWidget):
    """One quantity against UTC time, with an optional ±n·σ band and a movable cursor."""
    cursor_moved = pyqtSignal(float)

    def __init__(self, quantity: str, unit: str, n_sigma: float = 3.0, parent: QWidget | None = None) -> None:
        if not quantity.strip() or not unit.strip():
            raise ValueError("a time plot needs the quantity and its unit")
        if not n_sigma > 0:
            raise ValueError(f"n_sigma must be positive, got {n_sigma}")
        super().__init__(parent, background=C.BG_PLOT,
                         axisItems={"bottom": pg.DateAxisItem(orientation="bottom", utcOffset=0)})
        self.n_sigma = float(n_sigma)
        item = self.getPlotItem()
        item.showGrid(x=True, y=True, alpha=0.25)
        item.setLabel("bottom", UTC_AXIS_LABEL, color=C.TEXT_MUTED)
        item.setLabel("left", f"{quantity} ({unit})", color=C.TEXT_MUTED)
        item.getAxis("left").enableAutoSIPrefix(False)  # the label names the unit: no "(x0.001)" scale
        for name in ("bottom", "left"):
            axis = item.getAxis(name)
            axis.setPen(pg.mkPen(C.BORDER_MID))
            axis.setTextPen(pg.mkPen(C.TEXT_MUTED))
        self.legend = item.addLegend(offset=(-10, 10), labelTextColor=C.TEXT_SECONDARY)
        self.cursor = pg.InfiniteLine(angle=90, movable=True, pen=pg.mkPen(C.TEXT_SECONDARY, width=1))
        self.cursor.setZValue(10)
        self.cursor.sigPositionChanged.connect(self._emit_cursor)
        self.series: TimeSeries | None = None
        self.line: pg.PlotDataItem | None = None
        self.band_lower: pg.PlotCurveItem | None = None
        self.band_upper: pg.PlotCurveItem | None = None
        self.rejected_points: pg.ScatterPlotItem | None = None

    def _emit_cursor(self, line: pg.InfiniteLine) -> None:
        self.cursor_moved.emit(float(line.value()))

    def set_series(self, series: TimeSeries) -> None:
        """Replace what is drawn with ``series``."""
        item = self.getPlotItem()
        item.clear()
        self.legend.clear()
        self.series = series
        self.band_lower = self.band_upper = self.rejected_points = None
        t, v, ok = series.epochs_utc_posix_s, series.values, series.accepted_mask
        if series.sigma is not None:
            self._draw_band(t, v, series.sigma)
        self.line = item.plot(t[ok], v[ok], pen=pg.mkPen(C.NAV_ACTIVE, width=1.6),
                              symbol="o", symbolSize=4, symbolBrush=C.NAV_ACTIVE,
                              symbolPen=None, name=series.name)
        if series.rejected is not None and series.rejected.any():
            bad = series.rejected
            self.rejected_points = pg.ScatterPlotItem(
                t[bad], v[bad], symbol="x", size=9, pen=pg.mkPen(C.TEXT_PRIMARY), brush=None)
            item.addItem(self.rejected_points)
            self.legend.addItem(self.rejected_points, f"Reddedilen ({int(bad.sum())})")
        item.addItem(self.cursor, ignoreBounds=True)
        if t.size:
            self.cursor.setValue(float(t[0]))

    def _draw_band(self, t: NDArray[np.float64], v: NDArray[np.float64], sigma: NDArray[np.float64]) -> None:
        item = self.getPlotItem()
        edge = pg.mkPen(C.NAV_ACTIVE, width=0.8)
        self.band_lower = pg.PlotCurveItem(t, v - self.n_sigma * sigma, pen=edge)
        self.band_upper = pg.PlotCurveItem(t, v + self.n_sigma * sigma, pen=edge)
        fill = pg.mkColor(C.NAV_ACTIVE)
        fill.setAlpha(_BAND_ALPHA)
        band = pg.FillBetweenItem(self.band_lower, self.band_upper, brush=pg.mkBrush(fill))
        for curve in (self.band_lower, self.band_upper, band):
            item.addItem(curve)
        # The legend draws its sample from PlotDataItem options, which FillBetweenItem lacks:
        # an undrawn PlotDataItem with the band's edge and fill stands in for it.
        self.band_legend_sample = pg.PlotDataItem(pen=edge, fillLevel=0.0, fillBrush=pg.mkBrush(fill))
        self.legend.addItem(self.band_legend_sample, f"±{self.n_sigma:g}σ")


class TimeCursorGroup(QObject):
    """Keeps the cursors of several :class:`TimePlot` widgets on one epoch."""
    moved = pyqtSignal(float)

    def __init__(self, parent: QObject | None = None) -> None:
        super().__init__(parent)
        self.plots: list[TimePlot] = []
        self._syncing = False

    def add(self, plot: TimePlot) -> None:
        # Bound-method connections: Qt drops them when either object is destroyed.
        self.plots.append(plot)
        plot.cursor_moved.connect(self._sync)

    def _sync(self, epoch_utc_posix_s: float) -> None:
        if self._syncing:
            return
        source = self.sender()
        self.plots = [plot for plot in self.plots if not sip.isdeleted(plot)]
        self._syncing = True
        try:
            for plot in self.plots:
                if plot is not source:
                    plot.cursor.setValue(epoch_utc_posix_s)
        finally:
            self._syncing = False
        self.moved.emit(epoch_utc_posix_s)
