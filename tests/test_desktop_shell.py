"""Workspace shell of design brief §5: sidebar routes, context bar and bottom drawer."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from datetime import datetime
from types import SimpleNamespace
from unittest.mock import patch

import pytest
from PyQt5.QtCore import QSettings, Qt
from PyQt5.QtTest import QTest
from PyQt5.QtWidgets import QApplication, QPlainTextEdit, QVBoxLayout, QWidget

from app import MainWindow
from services.navigation import ENTRIES, WORKFLOW_PAGES, sidebar_owner
from styles.tokens import Status
from widgets.bottom_drawer import (BottomDrawer, Diagnostic, MESSAGE_LIMIT, TAB_TITLES,
                                   diagnostics_from_report)
from widgets.context_bar import NO_RUN_TEXT, NOT_RECORDED, ContextBar, RunContext, context_from_metadata

RECORDED = {"estimator_type": "ukf", "epoch": "2026-09-18T00:00:00", "time_scale": "TDB",
            "frame": "MOON_ME", "seed": 41000, "commit": "005fd8c0aa11", "working_tree_dirty": False}
UNRECORDED = {"estimator_type": None, "epoch": "Bilinmiyor", "time_scale": "Bilinmiyor",
              "frame": "Bilinmiyor", "seed": None, "commit": None}


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def window(app, qtbot, tmp_path):
    with patch("app.QSettings", return_value=QSettings(str(tmp_path / "shell.ini"), QSettings.IniFormat)):
        widget = MainWindow()
    widget.resize(1400, 950)
    widget.show()
    qtbot.waitExposed(widget)
    yield widget
    widget.close()
    app.processEvents()


# --- context ---------------------------------------------------------------------------------
def test_context_reads_recorded_fields_with_time_scale_and_working_tree_state():
    context = context_from_metadata("lro_sep18", RECORDED)
    assert dict(context.fields()) == {
        "Koşu": "lro_sep18", "Kestirici": "SR-UKF", "Epok": "2026-09-18T00:00:00 TDB",
        "Çerçeve": "MOON_ME", "Seed": "41000", "Commit": "005fd8c (temiz)"}
    assert context.text().startswith("Koşu: lro_sep18 · Kestirici: SR-UKF · Epok:")


def test_context_never_fills_an_unrecorded_field():
    fields = dict(context_from_metadata("eski", UNRECORDED).fields())
    assert fields.pop("Koşu") == "eski"
    assert set(fields.values()) == {NOT_RECORDED}
    partial = dict(context_from_metadata("x", {**RECORDED, "time_scale": "Bilinmiyor", "seed": True,
                                                "working_tree_dirty": "no"}).fields())
    assert partial["Epok"] == "2026-09-18T00:00:00 (zaman ölçeği kayıt yok)"
    assert partial["Seed"] == NOT_RECORDED  # a boolean is not a recorded seed
    assert partial["Commit"] == "005fd8c (çalışma ağacı kayıt yok)"
    assert dict(context_from_metadata("x", {**RECORDED, "working_tree_dirty": True}).fields())["Commit"] \
        == "005fd8c (yerel değişiklik var)"


def test_run_context_is_validated_on_creation():
    with pytest.raises(ValueError, match="run name"):
        RunContext("")
    with pytest.raises(ValueError, match="seed"):
        RunContext("x", seed=1.5)


def test_context_bar_is_inert_without_a_run_and_opens_details_with_one(app, qtbot):
    bar = ContextBar()
    qtbot.addWidget(bar)
    bar.resize(20000, 24)  # wide enough for the full text with any offscreen font
    bar.show()  # Qt delivers resize events, which re-elide the text, to shown widgets
    qtbot.waitExposed(bar)
    assert not bar.isEnabled() and bar.full_text() == NO_RUN_TEXT
    activated = []
    bar.activated.connect(lambda: activated.append(1))
    bar.set_context(context_from_metadata("lro_sep18", RECORDED))
    assert bar.isEnabled() and bar.text() == bar.full_text()
    assert "Seed: 41000" in bar.accessibleName() and "Seed: 41000" in bar.toolTip()
    bar.resize(200, 24)
    assert bar.text() != bar.full_text() and bar.text().endswith("…")
    QTest.mouseClick(bar, Qt.LeftButton)
    assert activated == [1]


# --- drawer ----------------------------------------------------------------------------------
def test_drawer_starts_collapsed_and_reports_each_state_change(app, qtbot):
    drawer = BottomDrawer()
    qtbot.addWidget(drawer)
    states = []
    drawer.expanded_changed.connect(states.append)
    assert not drawer.is_expanded() and drawer.tabs.isHidden()
    assert [drawer.tabs.tabText(i) for i in range(3)] == list(TAB_TITLES)
    drawer.set_expanded(True)
    assert drawer.is_expanded() and not drawer.tabs.isHidden() and drawer.toggle.text().endswith("▾")
    drawer.toggle.click()
    assert states == [True, False]


def test_a_high_window_gives_its_height_to_the_page_not_to_the_drawer(app, qtbot):
    host = QWidget()
    qtbot.addWidget(host)
    layout = QVBoxLayout(host)
    page, drawer = QWidget(), BottomDrawer()
    layout.addWidget(page)
    layout.addWidget(drawer)
    drawer.set_expanded(True)
    host.resize(800, 1800)
    host.show()
    app.processEvents()
    assert drawer.height() == drawer.sizeHint().height() and page.height() > 1000


def test_drawer_keeps_timed_messages_and_hosts_one_log(app, qtbot):
    drawer = BottomDrawer()
    qtbot.addWidget(drawer)
    drawer.add_message("Koşu başladı", datetime(2026, 12, 12, 12, 34, 56))
    assert drawer.messages.toPlainText() == "12:34:56  Koşu başladı"
    assert drawer.latest.text() == "Koşu başladı"
    assert drawer.messages.maximumBlockCount() == MESSAGE_LIMIT
    log = QPlainTextEdit()
    drawer.attach_log(log)
    assert log.parent() is drawer.log_host and drawer.log_placeholder.isHidden()
    with pytest.raises(ValueError, match="already hosts"):
        drawer.attach_log(QPlainTextEdit())


def test_diagnostics_put_failures_first_and_show_status_as_glyph_and_word(app, qtbot):
    report = {"checks": [{"name": "Python", "status": "ok", "detail": "3.13.2"},
                         {"name": "SPICE", "status": "error", "detail": "de440.bsp eksik"}],
              "kernels": [{"name": "naif0012.tls", "status": "warning", "detail": "eski"}]}
    rows = diagnostics_from_report(report)
    assert [(r.name, r.status) for r in rows] == [
        ("SPICE", Status.FAIL), ("naif0012.tls", Status.WARN), ("Python", Status.PASS)]
    drawer = BottomDrawer()
    qtbot.addWidget(drawer)
    drawer.set_diagnostics(rows)
    assert drawer.diagnostics.item(0, 1).text() == "✕ Kaldı"
    assert drawer.tabs.tabText(2) == "Tanılama · 2"
    assert diagnostics_from_report(None) == ()
    with pytest.raises(ValueError, match="unknown environment check status"):
        diagnostics_from_report({"checks": [{"name": "x", "status": "maybe", "detail": ""}]})
    with pytest.raises(ValueError, match="needs a name"):
        Diagnostic("", Status.PASS, "")


# --- main window -----------------------------------------------------------------------------
def test_alt_shortcuts_reach_each_sidebar_entry(window, app):
    for entry in ENTRIES:
        if entry.shortcut is None:
            continue
        QTest.keyClick(window, getattr(Qt, f"Key_{entry.shortcut}"), Qt.AltModifier)
        app.processEvents()
        assert window._nav_btns[entry.page_id].isChecked(), entry.page_id
        assert sum(button.isChecked() for button in window._nav_btns.values()) == 1
    assert {page: shortcut.key().toString() for page, shortcut in window._shortcuts.items()} == {
        e.page_id: f"Alt+{e.shortcut}" for e in ENTRIES if e.shortcut}


def test_no_location_is_reachable_from_two_sidebar_entries(window, app):
    reached = {}
    for entry in ENTRIES:
        window._nav_btns[entry.page_id].click()
        app.processEvents()
        page = window.pageStack.currentWidget()
        view = getattr(page, "current_view", None)
        reached[entry.page_id] = (id(page), view)
        assert window.pageTitleLabel.text() == entry.label
        assert window.contextBar.isVisible() == (entry.page_id in WORKFLOW_PAGES)
    assert len(set(reached.values())) == len(reached)
    window.navigate("visibility")
    window._pages["visibility"].show_tab(1)  # the surface track is a Görünürlük tab, not a sidebar entry
    assert window._nav_btns[sidebar_owner("ground_track")].isChecked()


def test_kosu_opens_the_drawer_on_the_run_log_and_leaving_restores_it(window, app):
    assert not window.drawer.is_expanded()
    window.navigate("run_monitor")
    log = window._pages["run_monitor"]._log
    assert window.drawer.is_expanded() and window.drawer.log_widget is log
    assert window.drawer.tabs.currentIndex() == TAB_TITLES.index("Günlük")
    window.navigate("scenario")
    assert not window.drawer.is_expanded()
    window.drawer.toggle.click()  # the user's own choice survives Koşu
    window.navigate("run_monitor")
    window.navigate("archive")
    assert window.drawer.is_expanded()


def test_status_messages_and_a_loaded_run_reach_the_shell(window, app):
    window.set_status("Arşiv yüklendi")
    assert window.drawer.messages.toPlainText().endswith("Arşiv yüklendi")
    assert not window.contextBar.isEnabled()
    window._on_result_loaded(SimpleNamespace(name="lro_sep18", metadata=RECORDED))
    assert window.contextBar.full_text().startswith("Koşu: lro_sep18 · Kestirici: SR-UKF")
    window.contextBar.click()  # opens the loaded run's details on Çözüm
    console = window._pages["console"]
    assert window._active_page == "console" and console.details_toggle.isChecked()
