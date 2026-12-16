"""Runs with very few arcs (one or two) through the recorded-result path.

A short run, or a run whose visibility leaves one pass, writes an arc-solution record
with one or two rows. The loader, the result summary, the Çözüm page and the
comparison must handle it, and the comparison must name the small sample instead of
presenting a tail statistic as a generalization. The records are written by the
production writer (``services.scenario_artifacts.write_console_bundle``).
"""
import os
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
import json
import math
from types import SimpleNamespace

import numpy as np
import pytest
from PyQt5.QtWidgets import QApplication

from controllers.tracking_console_controller import TrackingConsoleController
from models.scenario_model import ScenarioModel
from services.result_summary import result_summary
from services.run_comparison import describe, load_run_comparison
from services.run_details import load_run_with_details
from services.scenario_artifacts import write_console_bundle
from services.scenario_execution import prepare_desktop_job
from services.tracking_results import load_tracking_results
from tests.test_tracking_console import wait_until

ARC_SPACING_S = 7200.0  # two hours between pass starts, a typical lunar-orbit pass cadence


def few_arc_run(root, n_arcs, estimator="bls_lm", name="few", error_offset_m=0.0):
    """Write one arc-solution record with ``n_arcs`` rows through the production writer."""
    model = ScenarioModel(name=name, estimator_type=estimator, output_dir=str(root))
    job, folder, _run_id = prepare_desktop_job(model, root)
    payload = json.loads(job.read_text())
    (folder / "effective_config.json").write_text(json.dumps(payload["config"]))
    (folder / f"{name}_force_model_manifest.json").write_text('{"fixture":true}')
    arcs, solved = [], []
    for k in range(n_arcs):
        t0 = 10.0 + ARC_SPACING_S * k
        arcs.append(SimpleNamespace(arc_id=k + 1, t_pass_s=np.array([t0, t0 + 40.0, t0 + 90.0]),
                                    obs_data=np.array([[t0], [t0 + 80.0]])))
        solved.append(SimpleNamespace(
            arc_id=k + 1, estimated_state=np.array([1800000.0 + k, 0.0, 0.0, 0.0, 1600.0, 0.0]),
            final_position_error_m=25.0 + 5.0 * k + error_offset_m, final_velocity_error_mps=0.2,
            ukf_normalized_mean_nis=1.3 if estimator == "ukf" else float("nan"),
            operational_success=True, stop_reason="Converged", observed_station_ids=(0, 2)))
    end = 10.0 + ARC_SPACING_S * n_arcs
    truth = np.array([[1800025.0, 0.0, 0.0, 0.0, 1599.8, 0.0], [1800000.0, 10000.0, 0.0, 0.0, 1600.0, 0.0]])
    return write_console_bundle(SimpleNamespace(estimator_type=estimator, arc_results=tuple(solved)), arcs,
        [10.0, end], truth, "2027-03-02 23:32:37", config=SimpleNamespace(name=name, output_dir=str(folder)),
        job_path=job, options=payload["options"], project_root=root)


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


@pytest.mark.parametrize("estimator", ["bls_lm", "srif", "ukf"])
@pytest.mark.parametrize("n_arcs", [1, 2])
def test_a_one_or_two_arc_record_loads_with_every_arc(tmp_path, estimator, n_arcs):
    result, details = load_run_with_details(few_arc_run(tmp_path, n_arcs, estimator))
    assert result.metadata["record_kind"] == "arc_solution"
    assert [row["arc_id"] for row in result.updates] == list(range(1, n_arcs + 1))
    assert [row["position_error_m"] for row in result.updates] == [25.0 + 5.0 * k for k in range(n_arcs)]
    text = "\n".join(result_summary(result, details))
    assert f"N={n_arcs}" in text


def test_the_solution_page_shows_a_single_arc_record(app, tmp_path):
    path = few_arc_run(tmp_path, 1)
    page = TrackingConsoleController()
    try:
        page.open_result(path)
        wait_until(app, lambda: page.result is not None, timeout=10)
        assert len(page.result.updates) == 1
        assert page.table_model.rowCount() == 1
        assert "N=1" in page.result_overview.text()
        assert [page.arc_combo.itemText(i) for i in range(page.arc_combo.count())] == ["Tümü", "1"]
    finally:
        page.close()


def test_one_matched_arc_is_compared_and_named_a_small_sample(tmp_path):
    left = few_arc_run(tmp_path / "a", 1, name="left")
    right = few_arc_run(tmp_path / "b", 1, name="right", error_offset_m=3.0)
    comparison = load_run_comparison(left, right)
    assert len(comparison.pairs) == 1 and comparison.time_compatible
    assert any("Eşleşen N=1; küçük örneklem" in note for note in comparison.notes)
    paired = comparison.metrics["paired"]["position_error_m"]
    # With one value every statistic is that value; nothing is extrapolated.
    assert paired["A"] == {"N": 1, "median": 25.0, "p95": 25.0, "max": 25.0, "rms": 25.0}
    assert paired["B"]["max"] == 28.0


def test_two_runs_with_different_arc_counts_pair_only_the_common_arcs(tmp_path):
    left = few_arc_run(tmp_path / "a", 1, name="left")
    right = few_arc_run(tmp_path / "b", 2, name="right")
    comparison = load_run_comparison(left, right)
    assert len(comparison.pairs) == 1
    assert comparison.metrics["all"]["position_error_m"]["B"]["N"] == 2


def test_statistics_of_one_and_two_values_are_exact():
    assert describe([]) == {"N": 0, "median": None, "p95": None, "max": None, "rms": None}
    two = describe([3.0, 4.0])
    # Linear-interpolated quantiles of two values (run_comparison.quantile); RMS of (3, 4).
    assert two["median"] == pytest.approx(3.5, rel=1e-15)  # float64 round-off
    assert two["p95"] == pytest.approx(3.95, rel=1e-15)
    assert two["rms"] == pytest.approx(math.sqrt(12.5), rel=1e-15)


def test_a_record_with_no_arc_is_refused_not_shown_empty(tmp_path):
    with pytest.raises(ValueError, match="Görüntülenecek yay çözümü yok"):
        few_arc_run(tmp_path, 0)
    assert not list(tmp_path.rglob("*_arc_solutions.csv"))
    with pytest.raises(Exception):
        load_tracking_results(tmp_path / "missing_arc_solutions.csv")
