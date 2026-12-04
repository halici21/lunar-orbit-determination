"""Exercise the actual tutorial menu, child solver, reader and cancellation."""
import time
from pathlib import Path
import pytest
from PyQt5.QtWidgets import QApplication
from services import project_paths
from services.tracking_results import load_tracking_results
from services.run_comparison import load_run_comparison


def wait(qt, predicate, timeout=60):
    deadline = time.monotonic() + timeout
    while not predicate() and time.monotonic() < deadline:
        qt.processEvents()
        time.sleep(.005)
    qt.processEvents()
    assert predicate(), "Tutorial Qt workflow timed out"


def _isolate_session(monkeypatch, desktop, tmp_path):
    """Never let a test window save its session into the user's real settings."""
    from PyQt5.QtCore import QSettings
    settings = QSettings(str(tmp_path / "tutorial-window.ini"), QSettings.IniFormat)
    monkeypatch.setattr(desktop, "QSettings", lambda *args, **kwargs: settings)


def test_menu_runs_real_solver_and_produces_two_readable_seeded_runs(monkeypatch, tmp_path):
    import app as desktop
    _isolate_session(monkeypatch, desktop, tmp_path)
    monkeypatch.setattr(project_paths, "RESULTS_DIR", tmp_path)
    qt = QApplication.instance() or QApplication([])
    window = desktop.MainWindow()
    try:
        action = window.menuBar().actions()[-1].menu().actions()[0]
        action.trigger()
        monitor = window._pages["run_monitor"]
        wait(qt, lambda: monitor._result_path is not None and not monitor._worker.is_running)
        path = monitor._result_path
        assert path.is_relative_to(tmp_path)
        result = load_tracking_results(path)
        assert len(result.updates) == 124 and result.metadata["seed"] == 41000
        assert result.metadata["frame"].startswith("Synthetic")
        assert "Level 0" in result.metadata["producer"]
        assert result.updates[-1]["position_error_m"] < 1000.
        other = path.with_name("tutorial_seed_41001_ukf_updates.csv")
        comparison = load_run_comparison(path, other)
        assert len(comparison.pairs) == 124
        assert comparison.right.metadata["seed"] == 41001
        assert comparison.differences
    finally:
        window.close()
        qt.processEvents()


def test_cancelled_tutorial_cannot_publish_success(monkeypatch, tmp_path):
    import app as desktop
    _isolate_session(monkeypatch, desktop, tmp_path)
    monkeypatch.setattr(project_paths, "RESULTS_DIR", tmp_path)
    qt = QApplication.instance() or QApplication([])
    window = desktop.MainWindow()
    try:
        window.start_tutorial()
        monitor = window._pages["run_monitor"]
        folder = Path(monitor._job_context["folder"])
        monitor._cancel()
        wait(qt, lambda: not monitor._worker.is_running)
        assert monitor._result_path is None
        assert not (folder / "completed.json").exists()
    finally:
        window.close()
        qt.processEvents()


def test_recorded_tutorial_preserves_epoch_window_and_projection_fallback(monkeypatch, tmp_path):
    import app as desktop
    from PyQt5.QtCore import QPointF, Qt
    from PyQt5.QtTest import QTest
    from PyQt5.QtWidgets import QFileDialog
    from widgets import recorded_orbit

    _isolate_session(monkeypatch, desktop, tmp_path)
    qt = QApplication.instance() or QApplication([])
    window = desktop.MainWindow()
    window.resize(1440, 900)
    window.show()
    try:
        action = window.menuBar().actions()[-1].menu().actions()[1]
        action.trigger()
        console = window._pages["console"]
        wait(qt, lambda: console.result is not None)
        assert console.view_tabs.currentWidget() is console.graph_page
        plots = console.splitter.widget(0)
        assert plots.verticalScrollBar().maximum() == 0
        assert plots.viewport().rect().contains(console.timeline_panel.mapTo(plots.viewport(),
                                                       console.timeline_panel.rect().bottomRight()))
        console.set_time_range(500., 720.)
        console.station_combo.setCurrentIndex(console.station_combo.findData(2))
        console.apply_filters()
        qt.processEvents()
        index = next(i for i in console.visible_indices if
                     console.result.updates[i]["t_s"] == 600 and console.result.updates[i]["station_id"] == 2)
        chart = console.charts[0]
        scene_point = chart.axes.getViewBox().mapViewToScene(QPointF(600, 1))
        point = chart.plot.mapFromScene(scene_point)
        point.setY(chart.height() // 2)
        QTest.mouseClick(chart, Qt.LeftButton, pos=point)
        assert console.selected_index == index
        assert console.orbit.selected_t == chart.cursor.value() == 600

        console.view_tabs.setCurrentWidget(console.orbit)
        monkeypatch.setattr(recorded_orbit, "_has_opengl", lambda: False)
        console.orbit.use_3d.click()
        assert not console.orbit.use_3d.isChecked()
        assert console.orbit._projection.isVisible()
        assert "OpenGL" in console.orbit.caption.text()
        assert console.orbit.selected_t == 600

        console.play_button.click()
        wait(qt, lambda: console.selected_index != index, timeout=5)
        console.play_button.click()
        assert not console._play_timer.isActive()
        console.select_index(index)

        right = Path(console.result.sources[0]["path"]).with_name("tutorial_seed_41001_ukf_updates.csv")
        monkeypatch.setattr(QFileDialog, "getOpenFileName", lambda *args: (str(right), ""))
        console.compare_button.click()
        compare = window._pages["comparison"]
        wait(qt, lambda: compare.comparison is not None)
        assert len(compare.comparison.pairs) == 124
        assert compare.charts[0].time_range == console.charts[0].time_range
        left_index, right_index = compare.comparison.pairs[compare.charts[0].selected_pair]
        for result, i in ((compare.comparison.left, left_index), (compare.comparison.right, right_index)):
            row = result.updates[i]
            assert (row["t_s"], row["arc_id"], row["station_id"]) == (600, 1, 2)
    finally:
        window.close()
        qt.processEvents()
