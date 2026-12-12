"""Capture the D1 desktop components on both palettes (real widgets, offscreen).

Usage: ``python tools/capture_component_gallery.py OUTPUT_DIR``. Writes
``desktop-d1-components-<palette>.png`` per palette. The values are a fixed
illustration (no run is loaded); every component is the production widget.
"""
from __future__ import annotations

import argparse
import os
import sys
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
if os.name == "nt":
    os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"))
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "desktop_app"), str(ROOT)]

import numpy as np  # noqa: E402
from PyQt5.QtGui import QFont  # noqa: E402
from PyQt5.QtWidgets import QApplication, QGridLayout, QHBoxLayout, QLabel, QVBoxLayout, QWidget  # noqa: E402

EPOCH0_UTC_POSIX_S = 1_789_689_600.0  # 2026-09-18 00:00:00 UTC
SIZE_PX = (1280, 760)


def _gallery() -> QWidget:
    from styles.tokens import Status
    from widgets.readouts import HeroValue, MetricTile, Reading
    from widgets.states import EmptyState, ErrorPanel, ErrorReport
    from widgets.status_pill import StatusPill
    from widgets.time_plot import TimeCursorGroup, TimePlot, TimeSeries

    root = QWidget()
    layout = QVBoxLayout(root)
    pills = QHBoxLayout()
    for status in Status:
        pills.addWidget(StatusPill(status))
    pills.addStretch()
    layout.addLayout(pills)
    readouts = QHBoxLayout()
    readouts.addWidget(HeroValue(Reading("3σ konum belirsizliği (RSS)", 61.894, "m", 1,
                                         "RIC · 2026-09-18 04:10:00 TDB", Status.PASS)))
    readouts.addWidget(MetricTile(Reading("Artık/σ RMS", 1.07, "–", 2, "N = 124", Status.PASS)))
    readouts.addWidget(MetricTile(Reading("NIS χ² aralığında", 91.0, "%", 0, "beklenen 95 %", Status.WARN)))
    readouts.addWidget(MetricTile(Reading("Referansa göre hata", None, "", status=Status.PASS)))
    layout.addLayout(readouts)
    t = EPOCH0_UTC_POSIX_S + 600.0 * np.arange(40)
    error = 40.0 * np.exp(-np.arange(40) / 12.0) + 3.0 * np.sin(np.arange(40))
    sigma = 18.0 * np.exp(-np.arange(40) / 15.0) + 2.0
    rejected = np.zeros(40, dtype=bool)
    rejected[[7, 23]] = True
    plots = QGridLayout()
    group = TimeCursorGroup(root)
    for column, (quantity, unit, scale) in enumerate((("Radyal hata", "m", 1.0), ("Hız hatası", "mm/s", 0.4))):
        plot = TimePlot(quantity, unit)
        plot.set_series(TimeSeries(f"{quantity} (sentetik örnek)", t, error * scale, sigma * scale, rejected))
        plot.setMinimumHeight(260)
        group.add(plot)
        plots.addWidget(plot, 0, column)
    plot.cursor.setValue(float(t[12]))
    layout.addLayout(plots)
    states = QHBoxLayout()
    states.addWidget(EmptyState("Temas planı henüz yok", "İstasyonları seçin ve görünürlüğü hesaplayın.",
                                "Görünürlüğü hesapla", lambda: None, preview=QLabel("◌ ◌ ◌  istasyon haritası")))
    states.addWidget(ErrorPanel(ErrorReport("Koşu durdu", "SPICE kernel eksik: de440.bsp",
                                            "Ayarlar → SPICE verilerini indirin", ("yay 1 çözümü",), "...")))
    layout.addLayout(states)
    return root


def capture(output: Path) -> list[Path]:
    app = QApplication.instance() or QApplication([])
    app.setFont(QFont("Segoe UI", 10))
    app.setStyle("Fusion")
    from styles.appearance import PALETTES, apply_palette
    from styles.workspace_light import workspace_stylesheet
    output.mkdir(parents=True, exist_ok=True)
    written = []
    for name in PALETTES:
        apply_palette(name)
        app.setStyleSheet(workspace_stylesheet())
        gallery = _gallery()
        gallery.resize(*SIZE_PX)
        gallery.show()
        for _ in range(10):
            app.processEvents()
        path = output / f"desktop-d1-components-{name.replace('_', '-')}.png"
        if not gallery.grab().save(str(path)):
            raise OSError(f"could not write {path}")
        gallery.close()
        written.append(path)
    apply_palette()
    return written


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    for path in capture(parser.parse_args().output):
        print(path)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
