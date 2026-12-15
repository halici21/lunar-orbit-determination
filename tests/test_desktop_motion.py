"""Desktop motion: the reduced-motion decision, and each animation's start and end state."""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from unittest.mock import patch

import pytest
from PyQt5.QtCore import QSettings
from PyQt5.QtWidgets import QApplication, QLabel

from styles import motion
from styles.motion import (BASE_MS, FAST_MS, MOTION_KEY, PULSE_MS, SLOW_MS, configure_motion, deceleration_curve,
                           fade_in, motion_enabled, motion_on, start_pulse, stop_pulse)
from styles.tokens import Status
from widgets.bottom_drawer import DRAWER_HEIGHT_PX, BottomDrawer
from widgets.context_bar import ContextBar, RunContext
from widgets.status_pill import StatusPill


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


@pytest.fixture
def moving():
    """Switch motion on for one test and off again afterwards."""
    configure_motion(True)
    yield
    configure_motion(False)


def settings_with(tmp_path, value=None):
    settings = QSettings(str(tmp_path / "motion.ini"), QSettings.IniFormat)
    if value is not None:
        settings.setValue(MOTION_KEY, value)
    return settings


def test_tokens_stay_inside_the_cited_ranges():
    # Material desktop range 150-200 ms; pulse under the WCAG 2.1 SC 2.3.1 limit of 3 Hz.
    assert 150 <= FAST_MS <= BASE_MS <= SLOW_MS <= 200
    assert 1000 / PULSE_MS < 3
    curve = deceleration_curve()
    assert curve.valueForProgress(0.0) == 0.0 and curve.valueForProgress(1.0) == 1.0
    assert curve.valueForProgress(0.5) > 0.5  # decelerates: most of the way in the first half


def test_environment_overrides_settings_and_rejects_other_values(tmp_path, monkeypatch):
    monkeypatch.setenv("LUNAR_OD_MOTION", "1")
    assert motion_enabled(settings_with(tmp_path, "off")) is True
    monkeypatch.setenv("LUNAR_OD_MOTION", "0")
    assert motion_enabled(settings_with(tmp_path, "on")) is False
    monkeypatch.setenv("LUNAR_OD_MOTION", "yes")
    with pytest.raises(ValueError, match="must be 0 or 1"):
        motion_enabled(None)


@pytest.mark.parametrize("saved, system, expected", [
    (None, True, True), (None, False, False), ("system", True, True), ("on", False, True), ("off", True, False),
])
def test_saved_choice_then_system_setting(tmp_path, monkeypatch, saved, system, expected):
    monkeypatch.delenv("LUNAR_OD_MOTION", raising=False)
    with patch.object(motion, "system_prefers_motion", return_value=system):
        assert motion_enabled(settings_with(tmp_path, saved)) is expected


def test_unknown_saved_choice_fails_and_the_window_turns_motion_off_with_a_notice(app, qtbot, tmp_path, monkeypatch):
    monkeypatch.delenv("LUNAR_OD_MOTION", raising=False)
    with pytest.raises(ValueError, match="unknown motion choice"):
        motion_enabled(settings_with(tmp_path, "fast"))
    configure_motion(True)
    with patch("app.QSettings", return_value=settings_with(tmp_path, "fast")):
        from app import MainWindow
        window = MainWindow()
    qtbot.addWidget(window)
    assert motion_on() is False
    assert "Hareket ayarı okunamadı" in window.drawer.messages.toPlainText()


def test_system_query_fails_closed(monkeypatch):
    monkeypatch.setattr(motion.sys, "platform", "linux")
    assert motion.system_prefers_motion() is False
    with pytest.raises(TypeError):
        configure_motion(1)


def test_with_motion_off_everything_jumps_to_its_end_state(app, qtbot):
    assert motion_on() is False  # tests/conftest.py sets LUNAR_OD_MOTION=0
    drawer = BottomDrawer()
    qtbot.addWidget(drawer)
    drawer.show()
    drawer.set_expanded(True)
    assert drawer.tabs.isVisible() and drawer.tabs.height() == DRAWER_HEIGHT_PX and drawer._animation is None
    pill = StatusPill(Status.RUNNING)
    qtbot.addWidget(pill)
    assert pill.graphicsEffect() is None
    assert fade_in(pill) is None


def test_drawer_slides_open_and_closed(app, qtbot, moving):
    drawer = BottomDrawer()
    qtbot.addWidget(drawer)
    drawer.show()
    drawer.set_expanded(True)
    assert drawer._animation is not None and drawer.tabs.isVisible()
    qtbot.waitUntil(lambda: drawer._animation is None, timeout=2000)
    assert drawer.tabs.height() == DRAWER_HEIGHT_PX
    drawer.set_expanded(False)
    assert drawer.tabs.isVisible()  # still visible while it closes
    qtbot.waitUntil(lambda: drawer._animation is None, timeout=2000)
    assert not drawer.tabs.isVisible() and not drawer.is_expanded()
    # Reversing half-way settles in the last requested state.
    drawer.set_expanded(True)
    drawer.set_expanded(False)
    qtbot.waitUntil(lambda: drawer._animation is None, timeout=2000)
    assert not drawer.tabs.isVisible()


def test_running_pill_pulses_and_stops_with_its_state(app, qtbot, moving):
    pill = StatusPill(Status.RUNNING)
    qtbot.addWidget(pill)
    assert pill.graphicsEffect() is not None and pill._motion_pulse is not None
    assert pill.text() == "● Çalışıyor"  # the state is in the text, not in the motion
    pill.set_status(Status.PASS)
    assert pill.graphicsEffect() is None and pill._motion_pulse is None
    label = QLabel("●")
    qtbot.addWidget(label)
    start_pulse(label)
    start_pulse(label)  # a second start does not stack effects
    stop_pulse(label)
    stop_pulse(label)
    assert label.graphicsEffect() is None


def test_context_bar_fades_in_only_when_its_context_changes(app, qtbot, moving):
    bar = ContextBar()
    qtbot.addWidget(bar)
    bar.show()
    qtbot.waitExposed(bar)
    context = RunContext("run", "ukf", "2027-03-02 23:32:37", "TDB", "MOON_ME", 41000, "abc1234", False)
    bar.set_context(context)
    assert bar.graphicsEffect() is not None
    qtbot.waitUntil(lambda: bar.graphicsEffect() is None, timeout=2000)
    bar.set_context(context)
    assert bar.graphicsEffect() is None


def test_sidebar_indicator_glides_to_the_highlighted_entry(app, qtbot, tmp_path, monkeypatch, moving):
    monkeypatch.setenv("LUNAR_OD_MOTION", "1")
    with patch("app.QSettings", return_value=settings_with(tmp_path, "on")):
        from app import MainWindow
        window = MainWindow()
    qtbot.addWidget(window)
    window.show()
    qtbot.waitExposed(window)
    window.navigate("archive")
    indicator = window.navIndicator
    target = window._nav_btns["archive"]
    assert indicator.target is target and indicator.isVisible()
    qtbot.waitUntil(lambda: indicator._animation is None, timeout=2000)
    assert indicator.geometry() == indicator.rect_for(target)
    assert indicator.geometry().width() == 3 and target.geometry().contains(indicator.geometry().center())
    window.navigate("ground_track")  # a view of Görünürlük: the bar follows its owner
    assert indicator.target is window._nav_btns["visibility"]


@pytest.mark.parametrize("enabled", [False, True])
def test_the_orbit_preview_turns_by_itself_only_with_motion_on(app, qtbot, tmp_path, enabled):
    configure_motion(enabled)
    try:
        with patch("app.QSettings", return_value=settings_with(tmp_path, "on" if enabled else "off")), \
                patch.object(motion, "motion_enabled", return_value=enabled):
            from app import MainWindow
            window = MainWindow()
        qtbot.addWidget(window)
        window._startup_timer.stop()
        window.show()
        window.navigate("orbit_designer")
        designer = window._pages["visibility"].track._orbit_designer
        assert designer._rotation_toggle.isChecked() is enabled
        assert designer._preview_timer.isActive() is enabled
        window.close()
        app.processEvents()  # a pending canvas draw must not outlive the window
    finally:
        configure_motion(False)


def test_settings_page_saves_the_choice_and_applies_it_at_once(app, qtbot, tmp_path, monkeypatch):
    monkeypatch.delenv("LUNAR_OD_MOTION", raising=False)
    settings = settings_with(tmp_path, "off")
    with patch("app.QSettings", return_value=settings):
        from app import MainWindow
        window = MainWindow()
    qtbot.addWidget(window)
    assert motion_on() is False
    page = window._ensure_page("settings")
    page._motion_combo.setCurrentIndex(page._motion_combo.findData("on"))
    try:
        assert settings.value(MOTION_KEY) == "on" and motion_on() is True
        assert "hareketler açık" in page._motion_state.text()
    finally:
        configure_motion(False)
