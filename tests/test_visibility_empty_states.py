"""Both Görünürlük tabs wait with a dimmed map and the one action that fills it (design brief §9.5)."""
from __future__ import annotations

import pytest
from PyQt5.QtCore import QSettings
from PyQt5.QtWidgets import QGraphicsOpacityEffect

from controllers import ground_track_controller, visibility_controller
from controllers.visibility_workspace_controller import VisibilityWorkspaceController
from widgets.mission_plots import StationWorldMap
from widgets.tool_empty_states import LunarMapPreview


@pytest.fixture
def workspace(qtbot, tmp_path, monkeypatch):
    settings = QSettings(str(tmp_path / "visibility.ini"), QSettings.IniFormat)
    monkeypatch.setattr("PyQt5.QtCore.QSettings", lambda *a, **k: settings)
    started: list[str] = []
    for module, name in ((visibility_controller, "_VisWorker"), (ground_track_controller, "_TrackWorker")):
        monkeypatch.setattr(getattr(module, name), "start", lambda self, name=name: started.append(name))
    widget = VisibilityWorkspaceController()
    qtbot.addWidget(widget)
    widget.resize(1200, 800)
    widget.show()
    widget.started = started
    yield widget
    widget.shutdown()


@pytest.mark.parametrize("view, tool, preview, worker", [
    (0, "contact", StationWorldMap, "_VisWorker"), (1, "track", LunarMapPreview, "_TrackWorker")])
def test_waiting_tab_has_a_dimmed_map_and_one_working_action(workspace, view, tool, preview, worker):
    workspace.show_tab(view)
    page = getattr(workspace, tool)
    empty = page.empty_state
    assert empty.isVisible() and isinstance(empty.preview, preview) and not empty.preview.isEnabled()
    assert isinstance(empty.preview.graphicsEffect(), QGraphicsOpacityEffect)
    assert empty.preview.graphicsEffect().opacity() < 0.5  # dimmed: structure, not a result
    assert not empty.preview.grab().isNull()
    assert empty.action.text() == page.computeBtn.text()
    empty.action.click()
    assert workspace.started == [worker]
    assert not empty.action.isEnabled()  # the computation runs


@pytest.mark.parametrize("view, tool", [(0, "contact"), (1, "track")])
def test_action_needs_a_selected_station(workspace, view, tool):
    workspace.show_tab(view)
    page = getattr(workspace, tool)
    page._deselect_all()
    assert not page.empty_state.action.isEnabled()
    page._checkboxes["Madrid DSN"].setChecked(True)
    assert page.empty_state.action.isEnabled()


def test_station_map_marks_the_stations_of_the_next_computation(workspace):
    page = workspace.contact
    preview = page.empty_state.preview
    assert {s["name"] for s in preview.stations} == set(page._checkboxes)
    assert preview.active == set(page._checkboxes)
    page._deselect_all()
    page._checkboxes["Canberra DSN"].setChecked(True)
    assert preview.active == {"Canberra DSN"}


def test_failed_first_computation_keeps_the_empty_state(workspace, monkeypatch):
    monkeypatch.setattr(visibility_controller, "_show_error_dialog", lambda *args: None)
    page = workspace.contact
    page.empty_state.action.click()
    page._on_fail("Kernel unavailable")
    assert page.empty_state.isVisible() and page.empty_state.action.isEnabled()
