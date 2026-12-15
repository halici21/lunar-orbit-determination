"""D1 components: StatusPill, HeroValue/MetricTile, EmptyState, ErrorPanel, TimePlot.

Contracts from the desktop design brief: status is glyph + word (§4.5), a missing record
shows "Kayıt yok" and never a number (§4.6), the σ band is value ± n·σ of the recorded σ
(§8.4), the time axis is UTC (§8.2), all plots of a group share one cursor (§8.3), and
inputs are validated on creation (engineering rules).
"""
from __future__ import annotations

import os

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pyqtgraph as pg
import pytest
from PyQt5.QtWidgets import QApplication, QLabel

from styles.tokens import STATUS_SPECS, Status
from styles.workspace_light import workspace_stylesheet
from widgets.readouts import HeroValue, MetricTile, Reading, format_reading
from widgets.states import EmptyState, ErrorPanel, ErrorReport
from widgets.status_pill import StatusPill, status_text
from widgets.time_plot import UTC_AXIS_LABEL, TimeCursorGroup, TimePlot, TimeSeries

EPOCH0_UTC_POSIX_S = 1_789_689_600.0  # 2026-09-18 00:00:00 UTC
EPOCHS = EPOCH0_UTC_POSIX_S + 600.0 * np.arange(6)


@pytest.fixture(scope="module")
def app():
    application = QApplication.instance() or QApplication([])
    application.setStyleSheet(workspace_stylesheet())
    return application


@pytest.mark.parametrize("status", list(Status))
def test_status_pill_shows_glyph_and_word_and_names_itself(app, qtbot, status):
    pill = StatusPill(status, detail="97 %", rule="NIS χ² aralığı")
    qtbot.addWidget(pill)
    spec = STATUS_SPECS[status]
    assert pill.text() == f"{spec.glyph} {spec.word} · 97 %"
    assert pill.accessibleName() == pill.text()
    assert pill.property("status") == status.value and pill.toolTip() == "NIS χ² aralığı"


def test_status_pill_changes_state_in_place(app, qtbot):
    pill = StatusPill(Status.RUNNING)
    qtbot.addWidget(pill)
    pill.set_status(Status.FAIL)
    assert pill.status is Status.FAIL and pill.text() == status_text(Status.FAIL)
    with pytest.raises(ValueError):
        pill.set_status("passed")


def test_hero_value_shows_value_unit_context_and_status(app, qtbot):
    hero = HeroValue(Reading("3σ konum belirsizliği", 61.894, "m", decimals=1,
                             context="RIC · 2026-09-18 04:10:00 TDB", status=Status.PASS))
    qtbot.addWidget(hero)
    assert (hero.value.text(), hero.unit.text()) == ("61.9", "m")
    assert hero.value.property("role") == "heroValue"
    assert hero.pill.text() == status_text(Status.PASS)
    assert "RIC" in hero.accessibleName() and "61.9 m" in hero.accessibleName()


@pytest.mark.parametrize("value", [None, float("nan"), float("inf")])
def test_a_missing_value_reads_kayit_yok_and_never_a_number(app, qtbot, value):
    tile = MetricTile(Reading("Artık/σ RMS", value, "–" if value is None else "1", status=Status.PASS))
    qtbot.addWidget(tile)
    assert tile.value.text() == "–" and tile.unit.text() == ""
    assert tile.pill.status is Status.UNKNOWN and tile.pill.isVisibleTo(tile)
    assert tile.value.property("role") == "metricValue"


def test_reading_is_validated_on_creation():
    with pytest.raises(ValueError, match="label"):
        Reading(" ", 1.0, "m")
    with pytest.raises(ValueError, match="no unit"):
        Reading("Konum", 1.0, "")
    with pytest.raises(ValueError, match="decimals"):
        Reading("Konum", 1.0, "m", decimals=-1)
    assert format_reading(Reading("Konum", 1.23456, "m", decimals=3)) == "1.235"


def test_reading_without_status_hides_the_pill(app, qtbot):
    tile = MetricTile(Reading("Güncelleme", 42.0, "adet", decimals=0))
    qtbot.addWidget(tile)
    assert not tile.pill.isVisibleTo(tile)


def test_empty_state_offers_one_action_and_dims_its_preview(app, qtbot):
    calls = []
    preview = QLabel("harita")
    empty = EmptyState("Temas planı yok", "İstasyonları seçin.", "Görünürlüğü hesapla",
                       lambda: calls.append(1), preview=preview)
    qtbot.addWidget(empty)
    empty.action.click()
    assert calls == [1]
    assert preview.graphicsEffect().opacity() < 0.5 and not preview.isEnabled()
    with pytest.raises(ValueError):
        EmptyState("t", "x", action_text="Hesapla")


def test_error_report_needs_what_why_and_next_step():
    with pytest.raises(ValueError, match="why, next_step"):
        ErrorReport("Koşu durdu", "", " ")


def test_error_panel_states_partial_results_and_hides_details_until_asked(app, qtbot):
    panel = ErrorPanel(ErrorReport("Koşu durdu", "SPICE kernel eksik: de440.bsp",
                                   "Ayarlar → SPICE verilerini indirin", ("yay 1 çözümü",), "Traceback ..."))
    qtbot.addWidget(panel)
    assert panel.pill.status is Status.FAIL
    assert "yay 1 çözümü" in panel.partial.text()
    assert not panel.details.isVisibleTo(panel)
    panel.toggle.click()
    assert panel.details.isVisibleTo(panel) and panel.details.toPlainText() == "Traceback ..."
    bare = ErrorPanel(ErrorReport("a", "b", "c"))
    qtbot.addWidget(bare)
    assert "Kısmi sonuç yok" in bare.partial.text() and not bare.toggle.isEnabled()


def _series(**overrides):
    values = dict(name="Konum hatası (TDB kaydından UTC'ye)", epochs_utc_posix_s=EPOCHS,
                  values=[5.0, 4.0, 3.0, 2.5, 2.0, 1.5], sigma=[2.0, 1.5, 1.0, 0.8, 0.7, 0.6],
                  rejected=[False, False, True, False, False, False])
    values.update(overrides)
    return TimeSeries(**values)


def test_time_series_validates_and_copies_its_inputs():
    epochs = EPOCHS.copy()
    series = _series(epochs_utc_posix_s=epochs)
    epochs[0] = 0.0
    assert series.epochs_utc_posix_s[0] == EPOCH0_UTC_POSIX_S
    assert not series.values.flags.writeable
    for bad in (dict(values=[1.0]), dict(sigma=[-1.0] * 6), dict(sigma=[np.nan] * 6),
                dict(epochs_utc_posix_s=EPOCHS[::-1]), dict(rejected=[True])):
        with pytest.raises(ValueError):
            _series(**bad)


def test_time_plot_draws_the_recorded_sigma_band_and_rejected_points(app, qtbot):
    plot = TimePlot("Konum hatası", "m", n_sigma=3.0)
    qtbot.addWidget(plot)
    series = _series()
    plot.set_series(series)
    # Oracle: value ± 3σ of the recorded arrays; exact in float64 for these inputs.
    np.testing.assert_array_equal(plot.band_upper.getData()[1], series.values + 3.0 * series.sigma)
    np.testing.assert_array_equal(plot.band_lower.getData()[1], series.values - 3.0 * series.sigma)
    line_t, line_v = plot.line.getData()
    np.testing.assert_array_equal(line_t, EPOCHS[series.accepted_mask])
    assert line_v.size == 5 and plot.rejected_points.data.size == 1
    labels = [label.text for _, label in plot.legend.items]
    assert labels == ["±3σ", series.name, "Reddedilen (1)"]


def test_time_plot_axis_is_utc_calendar_time_with_unit_on_the_value_axis(app, qtbot):
    plot = TimePlot("Hız hatası", "m/s")
    qtbot.addWidget(plot)
    axis = plot.getPlotItem().getAxis("bottom")
    assert isinstance(axis, pg.DateAxisItem) and axis.utcOffset == 0
    assert axis.labelText == UTC_AXIS_LABEL
    assert plot.getPlotItem().getAxis("left").labelText == "Hız hatası (m/s)"
    with pytest.raises(ValueError):
        TimePlot("Hız hatası", "")
    with pytest.raises(ValueError):
        TimePlot("Hız hatası", "m/s", n_sigma=0.0)


def test_time_plot_without_sigma_or_rejections_draws_only_the_series(app, qtbot):
    plot = TimePlot("NIS", "–")
    qtbot.addWidget(plot)
    plot.set_series(_series(sigma=None, rejected=None))
    assert plot.band_upper is None and plot.rejected_points is None
    assert [label.text for _, label in plot.legend.items] == [_series().name]


def test_plots_in_one_group_share_the_cursor_epoch(app, qtbot):
    plots = [TimePlot("Konum hatası", "m"), TimePlot("Hız hatası", "m/s"), TimePlot("NIS", "–")]
    for plot in plots:
        qtbot.addWidget(plot)
    group = TimeCursorGroup(plots[0])
    moved = []
    group.moved.connect(moved.append)
    for plot in plots:
        plot.set_series(_series())
        group.add(plot)
    plots[1].cursor.setValue(float(EPOCHS[3]))
    assert [plot.cursor.value() for plot in plots] == [EPOCHS[3]] * 3
    assert moved[-1] == EPOCHS[3]


def test_cursor_group_skips_a_deleted_plot(app, qtbot):
    from PyQt5 import sip
    keep, gone = TimePlot("Konum hatası", "m"), TimePlot("Hız hatası", "m/s")
    qtbot.addWidget(keep)
    group = TimeCursorGroup(keep)
    for plot in (keep, gone):
        plot.set_series(_series())
        group.add(plot)
    sip.delete(gone)
    keep.cursor.setValue(float(EPOCHS[2]))
    assert group.plots == [keep]


def test_settings_page_lists_two_palettes_and_shows_a_retired_choice(app, qtbot, tmp_path):
    from PyQt5.QtCore import QSettings
    from PyQt5.QtWidgets import QWidget
    from controllers.system_pages_controller import SettingsController
    from styles import appearance

    host = QWidget()
    qtbot.addWidget(host)
    host._settings = QSettings(str(tmp_path / "settings.ini"), QSettings.IniFormat)
    host._settings.setValue(appearance.THEME_KEY, "gece")
    try:
        appearance.load_saved_theme(host._settings)
        page = SettingsController(host)
        combo = page._theme_combo
        assert [combo.itemData(i) for i in range(combo.count())] == ["workspace", "workspace_light"]
        assert combo.currentData() == "workspace"
        assert "gece" in page._saved.text() and "varsayılan" in page._saved.text()
    finally:
        appearance.apply_palette(appearance.DEFAULT_THEME)
        appearance.THEME_NOTICE = ""


def test_time_plot_paints_its_band_legend_and_markers_without_error(app, qtbot):
    # pytest-qt fails this test on any exception raised inside a Qt paint call.
    plot = TimePlot("Konum hatası", "m")
    qtbot.addWidget(plot)
    plot.set_series(_series())
    plot.resize(640, 360)
    plot.show()
    qtbot.waitExposed(plot)
    assert not plot.grab().isNull()
