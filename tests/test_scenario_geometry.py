"""D5b Senaryo geometry preview: truth orbit, station contacts and measurement rows.

Oracles: hand-made arrays with known windows and rows; the row layouts that
``lunar_od.measurements`` and ``lunar_od.two_way_range`` document; and, with the SPICE
kernels, a full run of the same form, whose ``ArcResult.num_observations`` and
``observed_station_ids`` come from the estimator's own station column.
"""
import json
import os
import sys
import time
from dataclasses import replace
from pathlib import Path
from types import SimpleNamespace

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PyQt5.QtWidgets import QApplication

from models.scenario_model import ScenarioModel
from services.scenario_execution import execution_payload, submission_text
from services.scenario_geometry import (GEOMETRY_SCHEMA, OBSERVABLES, compute_scenario_geometry, contact_windows,
                                        geometry_from_json, summarize_geometry, visibility_mask)
from widgets.scenario_geometry_panel import ScenarioGeometryPanel, count_rows

ROOT = Path(__file__).resolve().parents[1]
_APP = None


@pytest.fixture
def app():
    """One QApplication kept alive for the module: a widget without one aborts the process."""
    global _APP
    _APP = QApplication.instance() or QApplication([])
    return _APP


def _arc(arc_id, times, station_ids, station_column):
    rows = np.zeros((len(times), station_column + 2))
    rows[:, 0], rows[:, station_column] = times, station_ids
    return SimpleNamespace(arc_id=arc_id, t_pass_s=np.asarray(times, dtype=float), obs_data=rows)


def _mask(n):
    mask = np.zeros((n, 2), dtype=bool)
    mask[1:4, 0] = mask[6:9, 0] = mask[2:9, 1] = True
    return mask


def _document(measurement_type="range_rate", n=10, t=None):
    t = np.arange(n) * 60.0 if t is None else t
    truth = np.column_stack([np.full(n, 1.8e6), np.arange(n) * 1.0e3, np.zeros(n), np.ones((n, 3))])
    mask = _mask(n)
    column = len(OBSERVABLES[measurement_type]) + 1
    arcs = (_arc(0, [60.0, 120.0, 180.0], [1, 1, 2], column), _arc(3, [360.0, 420.0], [2, 2], column))
    stations = (SimpleNamespace(name="A"), SimpleNamespace(name="B"))
    return summarize_geometry(t_eval_s=t, truth=truth, stations=stations, visibility_mask=mask,
                              segments=([1, 6], [3, 8]), arcs=arcs, measurement_type=measurement_type,
                              epoch_utc="2027-03-02 23:32:37")


def test_contact_windows_are_the_runs_of_visible_samples():
    t = np.arange(8) * 10.0
    visible = np.array([1, 1, 0, 0, 1, 0, 1, 1], dtype=bool)
    assert contact_windows(t, visible) == [[0.0, 10.0], [40.0, 40.0], [60.0, 70.0]]
    assert contact_windows(t, np.zeros(8, dtype=bool)) == []


@pytest.mark.parametrize("measurement_type", sorted(OBSERVABLES))
def test_rows_are_counted_per_station_from_the_documented_column(measurement_type):
    # Row layouts: position [t, range, az, el, station, ...] (lunar_od.measurements), range rate
    # [t, range, range rate, az, el, station, ...], two-way range [t3, range, station, ...]
    # (lunar_od.two_way_range): the station id follows the observables.
    assert len(OBSERVABLES[measurement_type]) + 1 == {"position": 4, "range_rate": 5, "two_way_range": 2}[
        measurement_type]
    document = _document(measurement_type)
    assert document["rows_by_station"] == {"A": 2, "B": 3}
    assert [(arc["arc_id"], arc["rows"], arc["rows_by_station"]) for arc in document["arcs"]] == [
        (0, 3, {"A": 2, "B": 1}), (3, 2, {"B": 2})]
    assert document["contacts"] == {"A": [[60.0, 180.0], [360.0, 480.0]], "B": [[120.0, 480.0]]}
    assert document["segments"] == [[60.0, 180.0], [360.0, 480.0]]
    assert geometry_from_json(json.loads(json.dumps(document))) == document
    np.testing.assert_array_equal(visibility_mask(document), _mask(10).T)


def test_a_grid_that_is_not_the_runners_is_refused():
    with pytest.raises(ValueError, match="düzgün aralıklı"):
        _document(t=np.array([0.0, 60.0, 130.0, 180.0, 240.0, 300.0, 360.0, 420.0, 480.0, 540.0]))


def test_the_orbit_is_thinned_but_keeps_both_ends():
    document = _document(n=7001)
    # ceil(7001 / 3000) = 3: every third sample, plus the last one.
    assert len(document["orbit_t_s"]) == len(range(0, 7001, 3)) + 1
    assert document["orbit_t_s"][0] == 0.0 and document["orbit_t_s"][-1] == 7000 * 60.0
    assert document["n_samples"] == 7001 and document["sample_step_s"] == 60.0
    assert visibility_mask(document).shape == (2, 7001)


@pytest.mark.parametrize("change", [
    lambda d: d.update(schema="other"), lambda d: d.pop("arcs"), lambda d: d["contacts"].pop("B"),
    lambda d: d["contacts"]["A"].append([480.0, 600.0]), lambda d: d.update(n_samples=0),
    lambda d: d["orbit_m"].pop(), lambda d: d["rows_by_station"].pop("A"),
])
def test_a_malformed_geometry_document_is_refused(change):
    document = _document()
    change(document)
    with pytest.raises(ValueError):
        geometry_from_json(document)


def test_the_panel_shows_the_document_and_marks_a_changed_form(app):
    panel = ScenarioGeometryPanel()
    panel.show()
    assert not panel.tabs.isVisible()
    document = _document("position")
    panel.show_geometry(document)
    assert panel.tabs.isVisible() and panel.geometry is document
    assert count_rows(document) == [("A", 2, 6, 2), ("B", 3, 9, 1)]
    assert [panel.counts.item(0, c).text() for c in range(4)] == ["A", "2", "6", "2"]
    assert "2 ölçüm yayı · 5 ölçüm satırı (menzil, azimut, yükseliş)" in panel.status.text()
    panel.mark_stale(True)
    assert panel.status.text().startswith("Form değişti")
    panel.mark_stale(False)
    assert "ölçüm yayı" in panel.status.text()
    panel.close()


@pytest.mark.parametrize("measurement_type", ["range_rate", "position"])
def test_the_preview_rows_are_the_rows_a_full_run_estimates_from(measurement_type, tmp_path):
    from lunar_od import scenario_config_from_mapping, spice_loader
    spice_loader.required_kernel_paths()  # kernel-backed: fails, not skips, without kernels
    sys.path.insert(0, str(ROOT / "examples"))
    from run_scenario_config import run_configured_scenario
    model = replace(ScenarioModel(), measurement_type=measurement_type, duration_days=0.5, max_arcs=2,
                    estimator_type="bls_lm")
    geometry = compute_scenario_geometry(model)
    config_mapping, options = execution_payload(model)
    config = scenario_config_from_mapping({**config_mapping, "output_dir": str(tmp_path)})
    result = run_configured_scenario(config, measurement_seed=options["measurement_seed"],
                                     cold_start_seed=options["cold_start_seed"], manifest_dir=tmp_path,
                                     desktop_options=options)
    names = geometry["stations"]
    assert geometry["arcs"], "the form must give at least one arc"
    assert [(arc["rows"], sorted(arc["rows_by_station"])) for arc in geometry["arcs"]] == [
        (arc.num_observations, sorted(names[i] for i in arc.observed_station_ids)) for arc in result.arc_results]
    assert geometry["measurement_type"] == measurement_type and geometry_from_json(geometry) is geometry


def test_the_page_computes_the_geometry_in_its_own_process(app):
    from lunar_od import spice_loader
    spice_loader.required_kernel_paths()  # kernel-backed: fails, not skips, without kernels
    from controllers.scenario_builder_controller import ScenarioBuilderController
    page = ScenarioBuilderController()
    page.show()
    try:
        assert page.geometry_runner.start()
        assert not page.geometry.compute_button.isEnabled() and not page.geometry_runner.start()
        deadline = time.monotonic() + 300.0  # the 1-day default form needs about 4 s on the reference PC
        while page.geometry_runner.worker.is_running and time.monotonic() < deadline:
            app.processEvents()
            time.sleep(0.05)
        app.processEvents()
        assert page.geometry.geometry is not None, page.geometry.status.text()
        assert page.geometry.geometry["schema"] == GEOMETRY_SCHEMA and page.geometry.tabs.isVisible()
        assert page.geometry_runner._form_path is None  # the temporary form file is removed
        page.seedSpin.setValue(page.seedSpin.value() + 1)
        app.processEvents()
        assert page.geometry.status.text().startswith("Form değişti")
        assert submission_text(page._widgets_to_model()) != page.geometry_runner._computed_submission
    finally:
        page.shutdown()
        page.close()
