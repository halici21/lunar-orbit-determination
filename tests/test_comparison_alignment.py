"""Alignment checklist of the Karşılaştır page: a pass needs recorded evidence (design brief §9.4)."""
from __future__ import annotations

import json
import shutil
from dataclasses import replace
from pathlib import Path

import pytest

from controllers.recorded_comparison_controller import RecordedComparisonController
from services.comparison_alignment import VARIABLE_LABELS, Alignment, build_alignment
from services.comparison_evidence import ComparedRun
from services.run_comparison import compare_results, export_comparison, load_run_comparison
from services.run_environment import RunEnvironment, load_run_environment
from services.tracking_results import ResultLoadError, TrackingResults
from styles.tokens import Status
from widgets.comparison_header import AlignmentStrip

DATA = Path(__file__).resolve().parents[1] / "docs/media/desktop/data"
TUTORIAL = tuple(DATA / f"tutorial_seed_{seed}_ukf_updates.csv" for seed in (41000, 41001))
KEYS = ("truth", "measurements", "visibility", "noise_seed", "initial_error", "initial_covariance")
CONFIG = {"estimator_type": "bls_lm", "start_mode": "cold", "noise": True, "network": "multi", "rtol": 1e-11,
          "measurement_type": "range_rate", "sample_step_s": 60.0, "duration_h": 24.0,
          "explicit_prior_std_m_mps": [200.0, 200.0, 200.0, 0.1, 0.1, 0.1]}
OPTIONS = {"measurement_seed": 42, "cold_start_seed": 7, "elevation_mask_deg": 10.0, "gap_threshold_s": 1800.0,
           "arc_mode": "visibility"}
STATION = {"station_id": 0, "name": "Madrid DSN", "lat_deg": 40.4, "lon_deg": -4.2, "alt_m": 800.0}
WINDOW = {"station_id": 0, "arc_id": 1, "start_s": 0.0, "end_s": 120.0, "samples": 3}
KERNELS = (("de440.bsp", "sha256:aa"), ("earth.bpc", "sha256:bb"))
ENVIRONMENT = RunEnvironment(KERNELS, "PREDICT", (("numpy", "2.4.3"),))


def state(t_s: float, x_m: float = 1.8e6) -> dict:
    return {"t_s": t_s, "x_m": x_m, "y_m": 0.0, "z_m": 0.0, "vx_mps": 0.0, "vy_mps": 1633.0, "vz_mps": 0.0}


def run(**metadata) -> TrackingResults:
    """One desktop-like arc-solution record with every piece of evidence the checklist reads."""
    facts = {"epoch": "2027-03-02 23:32:37", "time_scale": "ET elapsed seconds", "frame": "J2000", "origin": "Moon",
             "state_role": "truth", "record_kind": "arc_solution", "seed": 42,
             "mission_geometry": {"stations": [STATION], "windows": [WINDOW]}, **metadata}
    row = {"update_id": 1, "arc_id": 1, "t_s": 0.0, "station_id": None, "position_error_m": 1.0,
           "velocity_error_mps": 0.1, "nis": None, "normalized_nis": None, "accepted": None,
           "observed_station_ids": "0", "operational_success": True, "stop_reason": "Converged"}
    facts.setdefault("commit", "c" * 40)
    source = {"path": "missing/sample_arc_solutions.csv", "sha256": "0" * 64, "bytes": 1}
    return TrackingResults((row,), (), tuple(state(t) for t in (0.0, 60.0, 120.0)), (source,), facts, (), 0.0, "sample")


def snapshot(config: dict | None = None, options: dict | None = None) -> dict:
    return {"config": {**CONFIG, **(config or {})}, "options": {**OPTIONS, **(options or {})}, "force": {}}


def align(a: TrackingResults, b: TrackingResults, snapshots: tuple[dict, dict], variable: str = "none", *,
          environments: tuple = (ENVIRONMENT, ENVIRONMENT), differences: tuple = ()) -> Alignment:
    sides = (ComparedRun(result, snap["config"], snap["options"], snap["force"], environment)
             for result, snap, environment in zip((a, b), snapshots, environments, strict=True))
    result = build_alignment(*sides, differences, variable)
    assert tuple(row.key for row in result.rows) == KEYS
    return result


def rows(b: TrackingResults | None = None, b_snapshot: dict | None = None, variable: str = "none", **kwargs) -> dict:
    """Checklist rows of the reference run A against B, by key."""
    result = align(run(), b or run(), (snapshot(), b_snapshot or snapshot()), variable, **kwargs)
    return {row.key: row for row in result.rows}


def test_equal_records_pass_every_row():
    assert {row.status for row in rows().values()} == {Status.PASS}


def test_changed_truth_fails_with_its_largest_distance():
    shifted = replace(run(), states=(state(0.0), state(60.0, 1.8e6 + 3.0), state(120.0, 1.8e6 + 5.0)))
    row = rows(shifted)["truth"]
    assert row.status is Status.FAIL
    assert "2/3 ortak epokta farklı" in row.detail and "5 m" in row.detail  # 5.0 m offset in x


def test_coarser_sampling_of_the_same_truth_still_passes():
    assert rows(replace(run(), states=(state(0.0), state(120.0))))["truth"].status is Status.PASS


@pytest.mark.parametrize("other", [
    replace(run(), states=()), run(epoch="Bilinmiyor"), run(state_role=None),
    replace(run(), states=(state(0.0), state(90.0), state(150.0))),  # one shared epoch is not the trajectory
    replace(run(), states=(state(0.0),)),
], ids=["no-states", "no-epoch", "no-role", "one-shared-epoch", "one-recorded-epoch"])
def test_truth_without_evidence_is_unknown(other):
    assert rows(other)["truth"].status is Status.UNKNOWN


def test_another_epoch_is_another_truth():
    row = rows(run(epoch="2027-04-01 00:00:00"))["truth"]
    assert row.status is Status.FAIL and "epoch" in row.detail


def test_states_that_are_not_a_reference_are_not_a_truth():
    both = run(state_role="estimate")
    row = align(both, both, (snapshot(), snapshot())).rows[0]
    assert row.status is Status.UNKNOWN


@pytest.mark.parametrize("group, name, row_key", [
    ("config", "sample_step_s", "measurements"), ("options", "elevation_mask_deg", "visibility"),
    ("config", "noise", "noise_seed"), ("config", "start_mode", "initial_error"),
    ("config", "explicit_prior_std_m_mps", "initial_covariance"),
])
def test_a_setting_one_run_did_not_record_is_never_a_pass(group, name, row_key):
    partial = snapshot()
    del partial[group][name]
    row = rows(b_snapshot=partial)[row_key]
    assert row.status is Status.UNKNOWN and row.detail.startswith("kayıtta yok")


def test_empty_records_are_unknown_everywhere():
    bare = replace(run(), metadata={"record_kind": "arc_solution"}, states=())
    empty = {"config": {}, "options": {}, "force": {}}
    result = align(bare, bare, (empty, empty), environments=(None, None))
    assert {row.status for row in result.rows} == {Status.UNKNOWN}


def test_unrecorded_observation_epochs_leave_both_schedule_rows_unknown():
    result = rows(run(mission_geometry=None))
    assert result["measurements"].status is result["visibility"].status is Status.UNKNOWN


def test_other_observation_windows_and_stations_fail():
    later = {**WINDOW, "end_s": 60.0, "samples": 2}
    moved = {**STATION, "lat_deg": 41.0}
    windows = rows(run(mission_geometry={"stations": [STATION], "windows": [later]}))
    assert windows["measurements"].status is windows["visibility"].status is Status.FAIL
    assert "N=3 ve N=2" in windows["measurements"].detail
    stations = rows(run(mission_geometry={"stations": [moved], "windows": [WINDOW]}))
    assert stations["visibility"].status is Status.FAIL and stations["measurements"].status is Status.PASS


def test_seed_is_irrelevant_only_when_both_runs_are_noise_free():
    quiet, other_seed = {"noise": False}, {"measurement_seed": 43}
    pair = (snapshot(quiet), snapshot(quiet, other_seed))
    assert align(run(), run(), pair).rows[3].status is Status.PASS
    assert rows(b_snapshot=snapshot(options=other_seed))["noise_seed"].status is Status.FAIL


def test_declared_variable_is_named_and_a_second_difference_still_fails():
    seeds = snapshot(options={"measurement_seed": 43, "cold_start_seed": 8})
    result = rows(b_snapshot=seeds, variable="measurement_seed")
    assert result["noise_seed"].status is Status.WARN and "incelenen değişken" in result["noise_seed"].detail
    assert result["initial_error"].status is Status.FAIL  # the start error moved with the seed
    mixed = snapshot({"measurement_type": "position", "sample_step_s": 30.0})
    row = rows(b_snapshot=mixed, variable="measurement_type")["measurements"]
    assert row.status is Status.FAIL and row.detail.startswith("sample_step_s")


def test_a_consequence_of_the_declared_variable_is_not_an_undeclared_difference():
    single = run(mission_geometry={"stations": [STATION], "windows": [{**WINDOW, "samples": 2}]})
    result = rows(single, snapshot({"network": "single"}), "network")
    assert result["visibility"].status is result["measurements"].status is Status.WARN


def test_declaring_a_variable_that_did_not_change_excuses_nothing():
    shifted = replace(run(), states=tuple(state(t, 1.9e6) for t in (0.0, 60.0, 120.0)))
    assert rows(shifted, variable="rtol")["truth"].status is Status.FAIL
    changed = rows(shifted, snapshot({"rtol": 1e-9}), "rtol")
    assert changed["truth"].status is Status.WARN


@pytest.mark.parametrize("config, options, force", [
    ({"initial_orbit_moon_pa": {"semi_major_axis_m": 1.84e6}}, {}, {}), ({"atol": 1e-9}, {}, {}),
    ({}, {"ephemeris_step_s": 60.0}, {}), ({}, {}, {"truth": {"fingerprint": "other"}}),
], ids=["initial-orbit", "atol", "ephemeris-step", "truth-force-model"])
def test_the_declared_variable_does_not_excuse_another_cause_of_the_truth(config, options, force):
    shifted = replace(run(), states=tuple(state(t, 1.9e6) for t in (0.0, 60.0, 120.0)))
    other = {**snapshot({"rtol": 1e-9, **config}, options), "force": force}
    row = rows(shifted, other, "rtol")["truth"]
    assert row.status is Status.FAIL and "3/3 ortak epokta farklı" in row.detail


def test_the_sampling_step_never_excuses_another_truth():
    shifted = replace(run(), states=tuple(state(t, 1.9e6) for t in (0.0, 60.0, 120.0)))
    assert rows(shifted, snapshot({"sample_step_s": 30.0}), "sample_step_s")["truth"].status is Status.FAIL


def test_a_second_schedule_setting_takes_the_excuse_from_both_schedule_rows():
    other = run(mission_geometry={"stations": [STATION], "windows": [{**WINDOW, "samples": 2}]})
    result = rows(other, snapshot({"network": "single"}, {"arc_mode": "prescribed"}), "network")
    assert result["visibility"].status is result["measurements"].status is Status.FAIL


@pytest.mark.parametrize("variable", ["estimator_type", "max_iter", "ukf_alpha"])
def test_estimator_variables_excuse_no_row(variable):
    a, b = snapshot({variable: 1}), snapshot({variable: 2, "sample_step_s": 30.0})
    assert align(run(), run(), (a, b), variable).rows[1].status is Status.FAIL


def arcs(*numbers: int) -> dict:
    return {"stations": [STATION], "windows": [{**WINDOW, "arc_id": number} for number in numbers]}


def test_a_dropped_arc_gives_the_later_arcs_another_start_draw():
    # run_batch_arc_sequence gives draw n to the n-th solved arc: arc 4 has draw 4 in A and 3 in B.
    a, b = run(mission_geometry=arcs(1, 2, 3, 4)), run(mission_geometry=arcs(1, 2, 4))
    row = align(a, b, (snapshot(), snapshot())).rows[4]
    assert row.status is Status.FAIL and row.detail.startswith("yay 4:")
    single = snapshot({"network": "single"})
    assert align(a, b, (snapshot(), single), "network").rows[4].status is Status.FAIL  # a second, hidden variable
    assert align(b, b, (snapshot(), snapshot())).rows[4].status is Status.PASS


def test_a_handoff_start_depends_on_the_first_arc_only():
    formal = snapshot({"start_mode": "formal"})
    a, b, late = (run(mission_geometry=arcs(*n)) for n in ((1, 2, 3), (1, 3), (2, 3)))
    row = align(a, b, (formal, formal)).rows[4]
    assert row.status is Status.PASS and "yalnız ilk yay" in row.detail
    assert align(a, late, (formal, formal)).rows[4].status is Status.FAIL


def test_a_start_mode_neither_run_recorded_is_missing():
    partial = snapshot()
    del partial["config"]["start_mode"]
    assert align(run(), run(), (partial, partial)).rows[4].status is Status.UNKNOWN


@pytest.mark.parametrize("environment, text", [
    (replace(ENVIRONMENT, earth_orientation="MEASURED"), "Dünya yönelimi"),
    (replace(ENVIRONMENT, kernels=(KERNELS[0], ("earth.bpc", "sha256:cc"))), "earth.bpc"),
    (replace(ENVIRONMENT, kernels=KERNELS[::-1]), "yükleme sırası"),
], ids=["orientation", "kernel-content", "load-order"])
def test_other_kernels_are_another_measurement_model(environment, text):
    row = rows(environments=(ENVIRONMENT, environment))["measurements"]
    assert row.status is Status.FAIL and text in row.detail


def test_unrecorded_kernels_are_never_a_pass():
    row = rows(environments=(ENVIRONMENT, None))["measurements"]
    assert row.status is Status.UNKNOWN and "kernel" in row.detail


def test_code_and_package_differences_are_named_beside_the_rows():
    pair = (snapshot(), snapshot())
    assert align(run(), run(), pair).remarks == ()
    assert align(run(), run(commit="d" * 40), pair).remarks == ("kod sürümleri farklı",)
    assert align(run(code_hashes={"a.py": "1"}), run(code_hashes={"a.py": "2"}), pair).remarks == ("kod sürümleri farklı",)
    assert align(run(), run(commit="Bilinmiyor"), pair).remarks == ("kod sürümü kayıtta yok",)
    assert align(run(), run(working_tree_dirty=True), pair).remarks == ("commit edilmemiş kodla koşuldu: B",)
    packages = replace(ENVIRONMENT, packages=(("numpy", "2.4.4"),))
    assert align(run(), run(), pair, environments=(ENVIRONMENT, packages)).remarks == ("paket sürümleri farklı",)


def test_differences_outside_the_checklist_are_counted():
    differences = tuple({"field": f} for f in (
        "config.max_iter", "config.sample_step_s", "options.measurement_seed", "force.estimator.a",
        "force.estimator.b", "metadata.commit", "config"))
    pair = (snapshot(), snapshot({"sample_step_s": 30.0, "max_iter": 3}))
    result = align(run(), run(), pair, differences=differences)
    assert result.uncovered == ("config.max_iter", "force.estimator", "config")
    assert "listede olmayan 3 ayar farkı" in result.summary
    pair[0]["config"]["max_iter"] = 10
    assert align(run(), run(), pair, "max_iter", differences=differences).uncovered == ("force.estimator", "config")


def test_a_truth_setting_without_an_effect_is_still_reported():
    differences = ({"field": "config.atol"},)
    result = align(run(), run(), (snapshot(), snapshot({"atol": 1e-9})), differences=differences)
    assert result.rows[0].status is Status.PASS and result.uncovered == ("config.atol",)


@pytest.mark.parametrize("text", ["[]", "{", "{}", '{"spice_kernels": [], "packages": {}, "earth_orientation": {}}'])
def test_a_damaged_provenance_file_is_refused(tmp_path, text):
    assert load_run_environment(tmp_path / "x_arc_solutions.csv", "x") is None
    (tmp_path / "x_run_provenance.json").write_text(text, encoding="utf-8")
    with pytest.raises(ResultLoadError, match="x_run_provenance.json"):
        load_run_environment(tmp_path / "x_arc_solutions.csv", "x")


def test_a_damaged_evidence_file_is_noted_and_the_comparison_goes_on(tmp_path):
    folder = tmp_path / "records"
    shutil.copytree(DATA, folder)
    (folder / "tutorial_seed_41000_convergence.csv").write_text("iteration,cost\n1,2\n", encoding="utf-8")
    comparison = load_run_comparison(*(folder / path.name for path in TUTORIAL))
    assert any(note.startswith("A: kanıt dosyası kullanılmadı") for note in comparison.notes)
    assert len(comparison.alignment.rows) == 6


def test_tutorial_pair_differs_in_its_two_seeds_only():
    comparison = load_run_comparison(*TUTORIAL)
    status = {row.key: row.status for row in comparison.alignment.rows}
    assert [key for key in KEYS if status[key] is Status.FAIL] == ["noise_seed", "initial_error"]
    assert sum(value is Status.PASS for value in status.values()) == 4


def test_report_keeps_the_checklist(tmp_path):
    folder = tmp_path / "records"
    shutil.copytree(DATA, folder)
    comparison = load_run_comparison(*(folder / path.name for path in TUTORIAL), "measurement_seed")
    path, _ = export_comparison(comparison, tmp_path / "report.json")
    report = json.loads(path.read_text(encoding="utf-8"))
    assert [(row["key"], row["status"]) for row in report["alignment"]["rows"]] == [
        (row.key, row.status.value) for row in comparison.alignment.rows]
    assert report["alignment"]["uncovered"] == report["alignment"]["remarks"] == []
    seed = next(d for d in report["differences"] if d["field"] == "options.measurement_seed")
    assert seed["role"] == "Seçilen değişken"


@pytest.fixture
def page(qtbot):
    widget = RecordedComparisonController()
    qtbot.addWidget(widget)
    widget.resize(1240, 900)
    widget.show()
    return widget


def test_page_shows_both_trust_headers_and_six_pills(page):
    assert page.header.alignment.isHidden() and not page.source_panel.isHidden()
    comparison = load_run_comparison(*TUTORIAL)
    page.accept_comparison(comparison)
    assert [cell.pill.status for cell in page.header.alignment.cells] == [r.status for r in comparison.alignment.rows]
    for cell, row in zip(page.header.alignment.cells, comparison.alignment.rows, strict=True):
        assert row.rule == cell.pill.toolTip() and row.detail in cell.accessibleName()
    for card, trust in zip(page.header.cards, comparison.trust, strict=True):
        assert card.trust.isVisible() and card.trust.hero.reading == trust.hero
        assert [tile.reading for tile in card.trust.tiles] == list(trust.tiles)
    assert page.source_panel.isHidden()  # the pair is named by its cards, its paths fold away
    page.source_toggle.click()
    assert not page.source_panel.isHidden()


def test_chosen_files_fold_away_until_a_load_does_not_finish(page, qtbot, tmp_path, monkeypatch):
    monkeypatch.setattr(page, "start_job", lambda *_args: None)
    page.set_files(*TUTORIAL)
    assert page.source_panel.isHidden()
    page.cancel_load()
    assert not page.source_panel.isHidden()
    monkeypatch.undo()
    page.set_files(tmp_path / "missing_ukf_updates.csv", TUTORIAL[1])
    assert page.source_panel.isHidden()
    qtbot.waitUntil(lambda: "İşlem başarısız" in page.status_label.text())
    assert not page.source_panel.isHidden()


def test_every_declarable_variable_is_on_the_page(page):
    assert [page.variable.itemData(i) for i in range(page.variable.count())] == list(VARIABLE_LABELS)


def test_checklist_wraps_to_two_rows_on_a_narrow_page(qtbot):
    # The strip alone: the minimum width of the whole page depends on the fonts of the machine.
    strip = AlignmentStrip()
    qtbot.addWidget(strip)
    strip.set_alignment(align(run(), run(commit="d" * 40), (snapshot(), snapshot())))
    assert strip.remarks.text() == "kod sürümleri farklı"
    strip.resize(1240, 200)
    strip.show()
    qtbot.waitUntil(lambda: len({cell.y() for cell in strip.cells}) == 1)
    strip.resize(912, 200)  # its width on the 960 px minimum of the comparison page
    qtbot.waitUntil(lambda: len({cell.y() for cell in strip.cells}) == 2)
    assert strip.width() == 912
