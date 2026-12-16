"""Views of the Çözüm trust panel (design brief §9.3): header, evidence tabs, provenance.

Each view shows a record or says that the record does not hold it ("Kayıt yok" with the
file that would fill it). The views draw; ``services.trust_panel`` decides what to draw.
"""
from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import (QAbstractItemView, QGridLayout, QHeaderView, QLabel, QPushButton, QStackedWidget,
                             QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget)

from services.project_paths import display_path
from services.trust_panel import TrustSummary
from services.trust_records import CONVERGENCE_SUFFIX, PASS_RESIDUALS_SUFFIX, Iteration, PassResidual
from styles.theme import C
from styles.workspace_light import set_role
from widgets.readouts import HeroValue, MetricTile, Reading
from widgets.states import EmptyState

__all__ = ["TrustHeader", "ResidualsView", "ConsistencyView", "ConvergenceView", "ProductsView",
           "ProvenanceStrip", "provenance_text"]

_NO_RUN = Reading("Son 3σ konum belirsizliği (RSS)", None, "", context="Açık sonuç yok")


class TrustHeader(QWidget):
    """Hero value and four metric tiles; each tile names its rule in the pill tooltip.

    ``columns`` tiles stand next to each other: 4 on a full page, 2 in half a page.
    """

    def __init__(self, parent: QWidget | None = None, *, columns: int = 4) -> None:
        super().__init__(parent)
        grid = QGridLayout(self)
        grid.setContentsMargins(0, 0, 0, 0)
        grid.setHorizontalSpacing(24)
        grid.setVerticalSpacing(12)
        self.hero = HeroValue(_NO_RUN)
        grid.addWidget(self.hero, 0, 0, -1, 1, Qt.AlignTop)
        grid.setColumnStretch(0, 2)
        self.tiles = [MetricTile(Reading(label, None, "")) for label in
                      ("Artık RMS", "Yakınsama", "NIS tutarlılığı", "Konum hatası")]
        for index, tile in enumerate(self.tiles):
            grid.addWidget(tile, index // columns, 1 + index % columns, Qt.AlignTop)
            grid.setColumnStretch(1 + index % columns, 1)
        if columns < len(self.tiles):  # narrow header: long labels and contexts take a second line
            for readout in (self.hero, *self.tiles):
                readout.label.setWordWrap(True)
                readout.context.setWordWrap(True)
        self.setAccessibleName("Çözüm güven özeti")

    def set_summary(self, summary: TrustSummary | None) -> None:
        if summary is None:
            self.hero.set_reading(_NO_RUN)
            for tile in self.tiles:
                tile.set_reading(Reading(tile.reading.label, None, ""))
            return
        self.hero.set_reading(summary.hero)
        for tile, reading in zip(self.tiles, summary.tiles, strict=True):
            tile.set_reading(reading)


class _EvidenceView(QStackedWidget):
    """Content page, or an empty state that names the file which would fill it."""

    def __init__(self, title: str, missing: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.empty = EmptyState(title, missing)
        self.content = QWidget()
        self.addWidget(self.empty)
        self.addWidget(self.content)

    def show_content(self, present: bool) -> None:
        self.setCurrentWidget(self.content if present else self.empty)

    @property
    def has_content(self) -> bool:
        return self.currentWidget() is self.content


def _table(headers: Sequence[str]) -> QTableWidget:
    table = QTableWidget(0, len(headers))
    table.setHorizontalHeaderLabels(list(headers))
    table.setEditTriggers(QAbstractItemView.NoEditTriggers)
    table.verticalHeader().hide()
    table.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
    return table


def _fill(table: QTableWidget, rows: Sequence[Sequence[str]]) -> None:
    table.setRowCount(len(rows))
    for r, row in enumerate(rows):
        for c, text in enumerate(row):
            item = QTableWidgetItem(text)
            item.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter if c >= 3 else Qt.AlignLeft | Qt.AlignVCenter)
            table.setItem(r, c, item)


def _plot(left: str, bottom: str) -> pg.PlotWidget:
    plot = pg.PlotWidget(background=C.BG_PLOT)
    plot.setLabel("left", left)
    plot.setLabel("bottom", bottom)
    for side in ("left", "bottom"):
        plot.getAxis(side).enableAutoSIPrefix(False)  # the label names the unit: no "(x0.001)" scale
    plot.showGrid(x=True, y=True, alpha=0.25)
    plot.setMenuEnabled(False)
    return plot


class ResidualsView(_EvidenceView):
    """Post-fit residual per tracking pass: a bar per pass and the table."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Artık kaydı yok", "Bu koşu ölçüm artığı kaydetmedi. Koşu klasöründe "
                         f"<ad>{PASS_RESIDUALS_SUFFIX} olursa geçiş başına artık burada görünür.", parent)
        layout = QVBoxLayout(self.content)
        self.plot = _plot("Artık", "Geçiş")
        key = QLabel("Çubuk: geçiş RMS · ◆: geçiş ortalaması")
        set_role(key, "caption")
        layout.addWidget(key)
        self.table = _table(("Geçiş", "İstasyon", "Ölçüm", "N", "Ortalama", "RMS", "Birim", "σ"))
        layout.addWidget(self.plot, 1)
        layout.addWidget(self.table, 1)

    def set_passes(self, passes: Sequence[PassResidual]) -> None:
        self.plot.clear()
        self.show_content(bool(passes))
        if not passes:
            return
        unit = passes[0].unit
        same = [p for p in passes if p.unit == unit]
        self.plot.setLabel("left", f"Artık ({unit})")
        x = np.array([p.pass_id for p in same], dtype=float)
        self.plot.addItem(pg.BarGraphItem(x=x, height=[p.rms for p in same], width=0.6,
                                          brush=pg.mkBrush(C.NAV_ACTIVE), pen=pg.mkPen(None)))
        self.plot.addItem(pg.ScatterPlotItem(x=x, y=[p.mean for p in same], symbol="d", size=8,
                                             brush=pg.mkBrush(C.TEXT_PRIMARY), name="ortalama"))
        _fill(self.table, [(str(p.pass_id), p.station_id, p.measurement, str(p.n), f"{p.mean:.3f}",
                            f"{p.rms:.3f}", p.unit, "–" if p.sigma is None else f"{p.sigma:.3f}") for p in passes])


class ConsistencyView(_EvidenceView):
    """Per-update NIS with the mean and the 95 % χ² interval of the mean."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("NIS kaydı yok", "Bu kayıt güncelleme başına NIS içermiyor (yay çözümünde NIS "
                         "yay ortalamasıdır). Sıralı süzgeç koşularında burada görünür.", parent)
        layout = QVBoxLayout(self.content)
        self.verdict = QLabel()
        self.verdict.setWordWrap(True)
        set_role(self.verdict, "summary")
        self.plot = _plot("NIS (boyutsuz)", "T+ (sa)")
        layout.addWidget(self.verdict)
        layout.addWidget(self.plot, 1)

    def set_nis(self, rows: Sequence[Mapping], summary: TrustSummary | None) -> None:
        self.plot.clear()
        nis = summary.nis if summary else None
        self.show_content(nis is not None)
        if nis is None:
            return
        used = [r for r in rows if r.get("nis") is not None]
        t = np.array([r["t_s"] / 3600 for r in used])
        values = np.array([r["nis"] for r in used])
        rejected = np.array([r.get("accepted") is False for r in used])
        self.plot.addItem(pg.ScatterPlotItem(x=t[~rejected], y=values[~rejected], size=5,
                                             brush=pg.mkBrush(C.NAV_ACTIVE), pen=pg.mkPen(None)))
        if rejected.any():  # a distinct shape, not only a colour (brief §8.6)
            self.plot.addItem(pg.ScatterPlotItem(x=t[rejected], y=values[rejected], symbol="x", size=8,
                                                 pen=pg.mkPen(C.RED)))
        band = pg.LinearRegionItem((nis.lower, nis.upper), orientation="horizontal", movable=False,
                                   brush=pg.mkBrush(C.GREEN + "40"))
        self.plot.addItem(band)
        self.plot.addItem(pg.InfiniteLine(nis.mean, angle=0, pen=pg.mkPen(C.TEXT_PRIMARY, width=2)))
        state = "aralığın içinde" if nis.inside else "aralığın dışında"
        self.verdict.setText(
            f"Ortalama NIS {nis.mean:.3f}, %95 χ² aralığı {nis.lower:.3f}–{nis.upper:.3f} ({state}). "
            f"N={nis.count} kabul edilen güncelleme, m={nis.dimension} ölçüm boyutu, {nis.excluded} reddedilen "
            "dışarıda. Aralık yalnız güncellemeler beyazsa geçerlidir; tek koşudan genelleme yapılmaz.")


class ConvergenceView(_EvidenceView):
    """Batch iterations: cost (log scale) and residual RMS."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Yineleme kaydı yok", "Bu koşu yineleme geçmişi kaydetmedi (sıralı süzgeç ya da "
                         f"eski kayıt). Koşu klasöründe <ad>{CONVERGENCE_SUFFIX} olursa burada görünür.", parent)
        layout = QVBoxLayout(self.content)
        self.cost_plot = _plot("Maliyet (boyutsuz, log)", "Yineleme")
        self.cost_plot.setLogMode(y=True)
        self.rms_plot = _plot("Artık RMS (m)", "Yineleme")
        self.table = _table(("Yineleme", "Maliyet", "RMS (m)", "λ", "Konum adımı (m)"))
        layout.addWidget(self.cost_plot, 1)
        layout.addWidget(self.rms_plot, 1)
        layout.addWidget(self.table, 1)

    def set_history(self, history: Sequence[Iteration]) -> None:
        for plot in (self.cost_plot, self.rms_plot):
            plot.clear()
        self.show_content(bool(history))
        if not history:
            return
        k = [h.iteration for h in history]
        pen = pg.mkPen(C.NAV_ACTIVE, width=2)
        self.cost_plot.plot(k, [max(h.cost, 1e-300) for h in history], pen=pen, symbol="o", symbolSize=5)
        self.rms_plot.plot(k, [h.rms_m for h in history], pen=pen, symbol="o", symbolSize=5)
        _fill(self.table, [(str(h.iteration), f"{h.cost:.6g}", f"{h.rms_m:.4f}",
                            "–" if h.lam is None else f"{h.lam:.3g}",
                            "–" if h.pos_step_m is None else f"{h.pos_step_m:.4g}") for h in history])


class ProductsView(QWidget):
    """Exports of the open run; each button calls the console action of the same name."""

    def __init__(self, actions: Sequence[tuple[str, Callable[[], None]]], parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        intro = QLabel("Açık koşunun ürünleri. CCSDS dosyaları kayıtlı yay çözümlerinden ve kovaryanstan "
                       "yazılır; görünüm CSV'si filtrelenmiş kayıtları içerir.")
        intro.setWordWrap(True)
        set_role(intro, "caption")
        layout.addWidget(intro)
        self.buttons: dict[str, QPushButton] = {}
        for text, callback in actions:
            button = QPushButton(text)
            button.clicked.connect(callback)
            layout.addWidget(button, 0, Qt.AlignLeft)
            self.buttons[text] = button
        layout.addStretch()

    def set_available(self, available: Mapping[str, bool]) -> None:
        for text, enabled in available.items():
            self.buttons[text].setEnabled(enabled)


def provenance_text(name: str, metadata: Mapping, sources: Sequence[Mapping], evidence: Sequence[str]) -> str:
    """One line: run, producer, commit with tree state, seed, folder and evidence count."""
    commit = metadata.get("commit")
    dirty = metadata.get("working_tree_dirty")
    tree = "temiz" if dirty is False else "yerel değişiklik var" if dirty is True else "ağaç kayıt yok"
    seed = metadata.get("seed")
    folder = display_path(Path(sources[0]["path"]).parent) if sources else "kayıt yok"
    return (f"Köken · {name} · üretici {metadata.get('producer') or 'kayıt yok'} · "
            f"commit {str(commit)[:7] + f' ({tree})' if commit and commit != 'Bilinmiyor' else 'kayıt yok'} · "
            f"seed {seed if seed is not None else 'kayıt yok'} · {len(sources)} kaynak + {len(evidence)} kanıt "
            f"dosyası · {folder}")


class ProvenanceStrip(QLabel):
    """Bottom line of a result (brief §7): where every number on the page came from."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__("Köken · açık sonuç yok", parent)
        self.setTextFormat(Qt.PlainText)
        self.setTextInteractionFlags(Qt.TextSelectableByMouse)
        set_role(self, "caption")

    def set_run(self, name: str, metadata: Mapping, sources: Sequence[Mapping], evidence: Sequence[str]) -> None:
        self.setText(provenance_text(name, metadata, sources, evidence))
        self.setToolTip("\n".join([*(f"{s['path']}  sha256 {s['sha256'][:12]}" for s in sources), *evidence]))
