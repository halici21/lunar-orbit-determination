"""Geometry preview block of the Senaryo preview column (desktop work package D5b).

It shows one ``services.scenario_geometry`` document: the run's truth orbit in 3D
(``widgets.tracking_plots.StoredOrbit``), the station contact plan (the Gantt chart of
the Görünürlük page) and the measurement rows per station. The document comes from the
form that was current when the user pressed "Geometriyi hesapla"; when the form changes,
the block says so and keeps the old document until the next computation.
Units: the document holds s and m; the 3D view shows km.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (QHBoxLayout, QLabel, QPushButton, QTableWidget, QTableWidgetItem, QTabWidget,
                             QVBoxLayout, QWidget)

from lunar_od.units import S_PER_DAY
from styles.tokens import SPACING_PX
from styles.workspace_light import set_role
from widgets.tracking_plots import StoredOrbit

__all__ = ["ScenarioGeometryPanel", "count_rows"]

_IDLE = ("Koşunun kendi referans yörüngesini, istasyon temaslarını ve ölçüm yaylarını SPICE ile "
         "hesaplar; çözüm yapmaz. Hesap ayrı bir süreçte çalışır.")
_STALE = "Form değişti; aşağıdaki geometri önceki forma aittir. Yeniden hesaplayın."


@dataclass(frozen=True)
class _PreviewOrbit:
    """The ``StoredOrbit`` view of a geometry document (truth states, MCI J2000)."""

    states: tuple[dict, ...]
    metadata: dict


def count_rows(geometry: dict) -> list[tuple[str, int, int, int]]:
    """(station, measurement rows, observables, contacts) per station of a geometry document."""
    per_row = len(geometry["observables"])
    return [(name, rows, rows * per_row, len(geometry["contacts"][name]))
            for name, rows in geometry["rows_by_station"].items()]


def _caption(text: str = "") -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.PlainText)
    return set_role(label, "caption")


class ScenarioGeometryPanel(QWidget):
    """Compute / stop buttons, a status line and three tabs: 3D orbit, contacts, counts."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setObjectName("scenarioGeometryPanel")
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, SPACING_PX[3], 0, 0)
        layout.setSpacing(SPACING_PX[2])
        title = QLabel("Geometri önizlemesi")
        title.setObjectName("workspaceSummaryTitle")
        layout.addWidget(title)
        row = QHBoxLayout()
        self.compute_button = QPushButton("Geometriyi hesapla")
        self.compute_button.setObjectName("computeGeometryButton")
        self.cancel_button = QPushButton("Durdur")
        self.cancel_button.setObjectName("cancelGeometryButton")
        self.cancel_button.setEnabled(False)
        row.addWidget(self.compute_button)
        row.addWidget(self.cancel_button)
        row.addStretch()
        layout.addLayout(row)
        self.status = _caption(_IDLE)
        self.status.setObjectName("geometryStatus")
        layout.addWidget(self.status)
        self.tabs = QTabWidget(self)
        self.tabs.setObjectName("geometryTabs")
        self.orbit = StoredOrbit(title="Koşunun referans yörüngesi (truth) · ölçüm öncesi önizleme")
        self.contacts = QWidget()
        self._contacts_layout = QVBoxLayout(self.contacts)
        self._contacts_layout.setContentsMargins(0, 0, 0, 0)
        self.counts = QTableWidget(0, 4)
        self.counts.setObjectName("geometryCounts")
        self.counts.setHorizontalHeaderLabels(["İstasyon", "Ölçüm satırı", "Gözlenebilir", "Temas"])
        self.counts.verticalHeader().setVisible(False)
        self.counts.setEditTriggers(QTableWidget.NoEditTriggers)
        self.counts_note = _caption()
        counts_page = QWidget()
        counts_layout = QVBoxLayout(counts_page)
        counts_layout.setContentsMargins(0, 0, 0, 0)
        counts_layout.addWidget(self.counts)
        counts_layout.addWidget(self.counts_note)
        self.tabs.addTab(self.orbit, "3B yörünge")
        self.tabs.addTab(self.contacts, "Temas planı")
        self.tabs.addTab(counts_page, "Ölçüm sayıları")
        self.tabs.setMinimumHeight(360)
        self.tabs.setVisible(False)
        layout.addWidget(self.tabs)
        self.geometry: dict | None = None
        self._canvas: QWidget | None = None

    def set_running(self, running: bool) -> None:
        self.compute_button.setEnabled(not running)
        self.cancel_button.setEnabled(running)
        if running:
            self.status.setText("Geometri hesaplanıyor (SPICE yükleme, yörünge, görünürlük, ölçüm yayları)…")

    def show_error(self, message: str) -> None:
        self.set_running(False)
        self.status.setText(f"Geometri hesaplanamadı: {message}")

    def mark_stale(self, stale: bool) -> None:
        if self.geometry is not None and self.compute_button.isEnabled():
            self.status.setText(_STALE if stale else self._summary())

    def show_geometry(self, geometry: dict) -> None:
        self.set_running(False)
        self.geometry = geometry
        self.orbit.set_result(_PreviewOrbit(
            tuple({"t_s": t, "x_m": x, "y_m": y, "z_m": z} for t, (x, y, z)
                  in zip(geometry["orbit_t_s"], geometry["orbit_m"])), {"frame": geometry["frame"]}))
        self._show_contacts(geometry)
        self._show_counts(geometry)
        self.status.setText(self._summary())
        self.tabs.setVisible(True)

    def _summary(self) -> str:
        geometry = self.geometry or {}
        rows = sum(arc["rows"] for arc in geometry.get("arcs", ()))
        return (f"Epok {geometry.get('epoch_utc')} UTC · {len(geometry.get('arcs', ()))} ölçüm yayı · "
                f"{rows} ölçüm satırı ({', '.join(geometry.get('observables', ()))}).")

    def _show_contacts(self, geometry: dict) -> None:
        from controllers.visibility_controller import _draw_gantt
        from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
        from services.scenario_geometry import visibility_mask
        t = np.arange(geometry["n_samples"]) * geometry["sample_step_s"]
        figure = _draw_gantt({"t_eval_s": t, "raw_mask": visibility_mask(geometry),
                              "station_names": geometry["stations"],
                              "duration_days": float(t[-1] / S_PER_DAY) if t.size else 0.0})
        if self._canvas is not None:
            self._canvas.deleteLater()
        self._canvas = FigureCanvasQTAgg(figure)
        self._canvas.setObjectName("geometryContactCanvas")
        self._canvas.setMinimumHeight(220)
        self._contacts_layout.addWidget(self._canvas)

    def _show_counts(self, geometry: dict) -> None:
        rows = count_rows(geometry)
        self.counts.setRowCount(len(rows))
        for index, values in enumerate(rows):
            for column, value in enumerate(values):
                item = QTableWidgetItem(str(value))
                item.setTextAlignment(Qt.AlignVCenter | (Qt.AlignLeft if column == 0 else Qt.AlignRight))
                self.counts.setItem(index, column, item)
        self.counts.resizeColumnsToContents()
        arcs = geometry["arcs"]
        self.counts_note.setText(
            f"Bir ölçüm satırı: {', '.join(geometry['observables'])}. Temas: istasyonun görünür örnek "
            f"dizisi. Yay başına satır: {', '.join(str(arc['rows']) for arc in arcs) or 'yay yok'}.")
