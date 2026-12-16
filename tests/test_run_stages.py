"""D4 Koşu page: stage events from the job process drive the stage strip and the arc chart.

Desktop design brief §9.2 and §10 (D4 "stage events come from the worker; cancel and
failure paths tested"). The process tests run a real child through the page's own
``ProcessWorker``; nothing advances on a timer.
"""
from __future__ import annotations

import math
from pathlib import Path
import time
from types import SimpleNamespace

import pytest
from PyQt5.QtWidgets import QApplication

from controllers.run_monitor_controller import RunMonitorController
from services.run_stages import (
    STAGE_PREFIX, STAGES, ArcEvent, StageEvent, StageTracker, format_arc_event, format_stage_event,
    parse_stage_line, partial_results,
)
from styles.tokens import Status
from widgets.states import ErrorPanel


@pytest.fixture
def app():
    return QApplication.instance() or QApplication([])


def wait(app, condition, timeout=15):
    end = time.monotonic() + timeout
    while not condition() and time.monotonic() < end:
        app.processEvents()
        time.sleep(.005)
    assert condition()


def _arc(cost=2.5, nis=float("nan"), iterations=4, stop="Converged"):
    return SimpleNamespace(stats=SimpleNamespace(final_cost=cost, iterations=iterations),
                           ukf_normalized_mean_nis=nis, stop_reason=stop)


def _solve_lines(count, done, estimator="bls_lm"):
    lines = [format_stage_event("kernels", None), format_stage_event("measurements", None),
             format_stage_event("solve", count)]
    lines += [format_arc_event(i, count, estimator, _arc(cost=10.0 ** -i, nis=1.0 + i / 10)) for i in range(done)]
    return lines


# --- the event contract ---------------------------------------------------------------

def test_events_round_trip_and_ordinary_lines_pass_through():
    stage = parse_stage_line(format_stage_event("solve", 3))
    arc = parse_stage_line(format_arc_event(1, 3, "ukf", _arc(nis=1.25)))
    assert stage == StageEvent("solve", 3)
    assert arc == ArcEvent(1, 3, "normalized_mean_nis", 1.25, 4, "Converged")
    assert parse_stage_line("Koşu abc: bls_lm / position, 6 sa") is None
    assert parse_stage_line("LUNAR_OD_RESULT {}") is None


def test_non_finite_estimator_values_travel_as_missing():
    event = parse_stage_line(format_arc_event(0, 1, "bls_lm", _arc(cost=float("inf"))))
    assert event.value is None
    with pytest.raises(ValueError, match="finite"):
        ArcEvent(0, 1, "final_cost", math.nan, 1, "MaxIter")


@pytest.mark.parametrize("line", [
    STAGE_PREFIX + "not json",
    STAGE_PREFIX + '{"schema":"other","kind":"stage","stage":"kernels","arc_count":null}',
    STAGE_PREFIX + '{"schema":"lunar-od-stage-v1","kind":"stage","stage":"warp","arc_count":null}',
    STAGE_PREFIX + '{"schema":"lunar-od-stage-v1","kind":"stage","stage":"solve","arc_count":null}',
    STAGE_PREFIX + '{"schema":"lunar-od-stage-v1","kind":"arc","index":3,"count":3,"quantity":"final_cost",'
                   '"value":1.0,"iterations":1,"stop_reason":"x"}',
    STAGE_PREFIX + '{"schema":"lunar-od-stage-v1","kind":"note"}',
])
def test_malformed_events_fail_closed(line):
    with pytest.raises(ValueError):
        parse_stage_line(line)


def test_unknown_estimator_has_no_arc_quantity():
    with pytest.raises(ValueError, match="estimator"):
        format_arc_event(0, 1, "kalman", _arc())


def test_tracker_accepts_only_the_job_order():
    tracker = StageTracker()
    with pytest.raises(ValueError, match="cannot follow"):
        tracker.apply(StageEvent("measurements"))
    for line in _solve_lines(2, 1):
        tracker.apply(parse_stage_line(line))
    with pytest.raises(ValueError, match="report stage"):
        tracker.apply(StageEvent("report", 2))
    with pytest.raises(ValueError, match="out of order"):
        tracker.apply(ArcEvent(0, 2, "final_cost", 1.0, 1, "x"))
    tracker.apply(ArcEvent(1, 2, "final_cost", 1.0, 1, "x"))
    tracker.apply(StageEvent("report", 2))
    assert (tracker.stage, tracker.arcs_done) == ("report", 2)


def test_partial_results_lists_files_only(tmp_path):
    (tmp_path / "b.json").write_text("{}")
    (tmp_path / "a.csv").write_text("")
    (tmp_path / "sub").mkdir()
    assert partial_results(tmp_path) == ("a.csv", "b.json")
    assert partial_results(tmp_path / "missing") == ()


# --- the page, fed line by line ---------------------------------------------------------

def _monitor(tmp_path):
    monitor = RunMonitorController()
    monitor._job_context = {"folder": str(tmp_path), "run_id": "d4"}
    monitor._reset_progress()
    return monitor


def test_stage_strip_appears_with_the_first_event_and_keeps_raw_events_out_of_the_log(app, tmp_path):
    monitor = _monitor(tmp_path)
    try:
        monitor._on_stdout("Koşu d4: bls_lm / position, 6 sa")
        assert not monitor.stages.isVisibleTo(monitor)
        for line in _solve_lines(3, 2):
            monitor._on_stdout(line)
        assert monitor.stages.isVisibleTo(monitor) and monitor.arc_chart.isVisibleTo(monitor)
        assert [monitor.stages.step_state(s) for s in STAGES] == ["done", "done", "active", "pending"]
        assert monitor.stages.steps["solve"].text() == "● Yay çözümü 2/3"
        assert (monitor.stages.arc_bar.value(), monitor.stages.arc_bar.maximum()) == (2, 3)
        assert monitor.arc_chart.point_count == 2
        assert monitor.arc_chart.plot.getPlotItem().ctrl.logYCheck.isChecked()
        log = monitor._log.toPlainText()
        assert STAGE_PREFIX.strip() not in log
        assert "Yay 2/3 bitti · 0.1 · 4 yineleme · Converged" in log
    finally:
        monitor.close()


def test_sr_ukf_arcs_plot_normalized_nis_on_a_linear_axis(app, tmp_path):
    monitor = _monitor(tmp_path)
    try:
        for line in _solve_lines(2, 2, estimator="ukf"):
            monitor._on_stdout(line)
        chart = monitor.arc_chart
        assert chart.quantity == "normalized_mean_nis"
        assert not chart.plot.getPlotItem().ctrl.logYCheck.isChecked()
        assert chart.plot.getPlotItem().getAxis("left").labelText.startswith("Normalize ortalama NIS")
    finally:
        monitor.close()


def test_completed_run_closes_every_stage_and_offers_the_solution(app, tmp_path):
    monitor = _monitor(tmp_path)
    try:
        for line in _solve_lines(2, 2) + [format_stage_event("report", 2)]:
            monitor._on_stdout(line)
        monitor._pending_result = tmp_path / "fixture_arc_solutions.csv"
        monitor.autoConsoleCheck.setChecked(False)
        monitor._on_finished(0)
        assert [monitor.stages.step_state(s) for s in STAGES] == ["done"] * 4
        assert monitor.openConsoleBtn.isEnabled() and monitor.openConsoleBtn.text() == "Çözümü aç"
        assert monitor._outcome is None
    finally:
        monitor.close()


def test_a_job_of_this_workspace_shows_no_user_folder(app, tmp_path, monkeypatch, capsys):
    import services.project_paths as project_paths
    from services.scenario_artifacts import publish_completion
    monkeypatch.setattr(project_paths, "RESULTS_DIR", tmp_path / "results")
    folder = tmp_path / "results" / "job"
    folder.mkdir(parents=True)
    path = folder / "fixture_arc_solutions.csv"
    path.write_text("arc\n", encoding="utf-8")
    publish_completion(folder, "d7", path, [path])
    monitor = RunMonitorController()
    try:
        monkeypatch.setattr(monitor._worker, "run", lambda *_args, **_kwargs: None)
        monitor.preset_script(str(tmp_path / "job.py"), extra_args=["--output", str(folder)], auto_start=True,
                              job_context={"folder": str(folder), "run_id": "d7"})
        monitor._on_stdout(capsys.readouterr().out.strip())
        assert monitor._pending_result == path.resolve()
        log, short = monitor._log.toPlainText(), str(Path("results", "job"))
        assert f"Sonuç: {Path(short, path.name)}" in log and "LUNAR_OD_RESULT" not in log
        for text in (monitor.jobLabel.text(), monitor.commandPreviewLabel.text(), log):
            assert short in text and str(tmp_path) not in text
        assert str(folder) in monitor.jobLabel.toolTip() and str(folder) in monitor.commandPreviewLabel.toolTip()
    finally:
        monitor.close()


def test_events_out_of_order_stop_stage_tracking_without_guessing(app, tmp_path):
    monitor = _monitor(tmp_path)
    try:
        lines = _solve_lines(3, 1)
        for line in lines:
            monitor._on_stdout(line)
        monitor._on_stdout(lines[-1])  # the same arc twice
        assert not monitor._stages_valid
        assert "Aşama bildirimi geçersiz" in monitor._log.toPlainText()
        monitor._on_stdout(format_arc_event(1, 3, "bls_lm", _arc()))
        assert monitor._tracker.arcs_done == 1
        assert "geçersiz" in monitor.stages.note.text()
    finally:
        monitor.close()


def test_jobs_without_stage_events_keep_the_plain_log_view(app, tmp_path):
    monitor = RunMonitorController()
    try:
        monitor._reset_progress()
        monitor._on_stdout("1750 passed")
        monitor._on_stdout(format_stage_event("kernels", None))  # a test tier has no job context
        assert not monitor.stages.isVisibleTo(monitor)
        assert "LUNAR_OD_STAGE" in monitor._log.toPlainText()
    finally:
        monitor.close()


# --- the page, driven by a real job process ---------------------------------------------

def _child(tmp_path, lines, tail):
    script = tmp_path / "child_job.py"
    script.write_text("import sys, time\nfrom pathlib import Path\n"
                      f"folder = Path({str(tmp_path / 'job')!r})\n"
                      "(folder / 'effective_config.json').write_text('{}')\n"
                      + "".join(f"print({line!r}, flush=True)\n" for line in lines) + tail, encoding="utf-8")
    (tmp_path / "job").mkdir()
    return script


def _run_child(monitor, script, folder):
    monitor.preset_script(str(script), job_context={"folder": str(folder), "run_id": "d4"})
    monitor.autoConsoleCheck.setChecked(False)
    monitor._start()


def test_failure_marks_the_stopped_stage_and_lists_partial_results(app, tmp_path):
    script = _child(tmp_path, _solve_lines(3, 1),
                    "sys.stderr.write('ValueError: matris tekil\\n'); sys.stderr.flush(); sys.exit(1)\n")
    monitor = RunMonitorController()
    try:
        _run_child(monitor, script, tmp_path / "job")
        wait(app, lambda: monitor._last_exit_code is not None)
        assert monitor._last_exit_code == 1
        assert [monitor.stages.step_state(s) for s in STAGES] == ["done", "done", "failed", "pending"]
        assert monitor.arc_chart.point_count == 1
        panel = monitor._outcome
        assert isinstance(panel, ErrorPanel) and panel.pill.status is Status.FAIL
        assert panel.what.text() == "Koşu yay çözümü aşamasında durdu (çıkış kodu 1)."
        assert panel.why.text() == "Neden: ValueError: matris tekil"
        assert panel.report.partial_results == ("effective_config.json",)
        assert monitor.statusLabel.text() == "Hata (çıkış kodu 1)"
        assert not monitor.openConsoleBtn.isEnabled()
    finally:
        monitor.close()


def test_cancel_marks_the_running_stage_and_keeps_partial_files(app, tmp_path):
    release = tmp_path / "never"
    script = _child(tmp_path, _solve_lines(2, 1),
                    f"end = time.monotonic() + 20\nwhile not Path({str(release)!r}).exists() and time.monotonic() < end:\n"
                    "    time.sleep(.01)\n")
    monitor = RunMonitorController()
    try:
        _run_child(monitor, script, tmp_path / "job")
        wait(app, lambda: monitor._tracker.arcs_done == 1)
        monitor._cancel()
        wait(app, lambda: monitor._last_exit_code is not None)
        assert [monitor.stages.step_state(s) for s in STAGES] == ["done", "done", "cancelled", "pending"]
        panel = monitor._outcome
        assert panel.pill.status is Status.WARN
        assert panel.what.text() == "Koşu yay çözümü aşamasında iptal edildi."
        assert panel.report.partial_results == ("effective_config.json",)
        assert monitor.statusLabel.text().startswith("İptal edildi")
    finally:
        if monitor._worker.is_running:
            monitor._worker.cancel()
        monitor.close()


def test_a_new_run_clears_the_previous_outcome(app, tmp_path):
    script = _child(tmp_path, _solve_lines(1, 0), "sys.exit(2)\n")
    monitor = RunMonitorController()
    try:
        _run_child(monitor, script, tmp_path / "job")
        wait(app, lambda: monitor._last_exit_code is not None)
        assert monitor._outcome is not None
        monitor._last_exit_code = None
        monitor._start()
        assert monitor._outcome is None
        assert [monitor.stages.step_state(s) for s in STAGES] == ["pending"] * 4
        wait(app, lambda: monitor._last_exit_code is not None)
    finally:
        monitor.close()


def test_stage_lines_reach_the_page_only_through_the_worker_signal(app, tmp_path):
    """Guard: the page has no timer of its own that could move a stage."""
    monitor = _monitor(tmp_path)
    try:
        monitor._worker.output_line.emit(format_stage_event("kernels", None))
        assert monitor.stages.step_state("kernels") == "active"
        app.processEvents()
        time.sleep(0.6)  # longer than the worker's 500 ms elapsed tick
        app.processEvents()
        assert [monitor.stages.step_state(s) for s in STAGES] == ["active", "pending", "pending", "pending"]
    finally:
        monitor.close()
