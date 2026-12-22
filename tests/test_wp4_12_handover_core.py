"""WP4.12: handover rule, gates, validity controls and verdict of the IEKS start study.

Oracles: a linear model (index zero), a closed-form quadratic model, invariance under a change of
units, hand-built observation schedules, exact chi-square quantiles as NEES samples and a stubbed
solver. No SPICE.
"""
from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pytest
from scipy import stats

import wp4_12_handover_core as core
import wp4_12_ieks_start as driver
import wp4_12_start_evaluation as evaluation
from lunar_od.measurements import PassGeometry

SPEC = driver.load_spec()
RULE = SPEC["design"]["handover_rule"]
CELLS = SPEC["design"]["cells"]
ESTIMATORS = ("REF", *SPEC["design"]["estimators"])
TRIALS = SPEC["design"]["trials_per_cell"]


# --- the nonlinearity index ------------------------------------------------------------------

def _random_problem(seed: int = 5) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    root = rng.standard_normal((6, 6)) + 3.0 * np.eye(6)
    return rng.standard_normal((20, 6)), root @ root.T


def test_principal_directions_rebuild_the_covariance():
    _, covariance = _random_problem()
    d = core.principal_directions(covariance)
    np.testing.assert_allclose(d @ d.T, covariance, rtol=1e-12, atol=1e-12)      # eigh round-off


def test_linear_model_has_no_nonlinearity():
    design, covariance = _random_problem()
    offset = np.arange(20.0)
    assert core.future_nonlinearity(lambda d: offset + design @ d, design, covariance) < 1e-12   # round-off


def test_scalar_quadratic_model_matches_the_closed_form():
    """z = a d + b d^2: s = b sigma^2 and Q1 = a sigma / sqrt(1 + a^2 sigma^2)."""
    a, b, sigma = 3.0, 0.2, 0.7
    expected = b * sigma**2 * a * sigma / np.sqrt(1.0 + (a * sigma) ** 2)
    value = core.future_nonlinearity(lambda d: a * d + b * d**2, np.array([[a]]), np.array([[sigma**2]]))
    assert value == pytest.approx(expected, rel=1e-12, abs=0.0)


def test_index_is_the_shift_of_a_linear_update():
    """Independent oracle: the update with the noise s moves the state by P+ H' s; its size in P+."""
    design, covariance = _random_problem()
    rng = np.random.default_rng(6)
    curvature = rng.standard_normal((20, 6, 6)) * 1e-2
    predicted = lambda d: design @ d + np.einsum("kij,i,j->k", curvature, d, d)          # noqa: E731
    information = design.T @ design + np.linalg.inv(covariance)
    shifts = []
    for d in core.principal_directions(covariance).T:
        s = np.einsum("kij,i,j->k", curvature, d, d)
        shift = np.linalg.solve(information, design.T @ s)
        shifts.append(np.sqrt(shift @ information @ shift))
    assert core.future_nonlinearity(predicted, design, covariance) == pytest.approx(max(shifts), rel=1e-10)


def test_index_does_not_depend_on_the_units():
    design, covariance = _random_problem()
    units = np.array([1e-3] * 3 + [1e3] * 3)
    cubic = lambda d: design @ d + 0.01 * (design @ d) ** 2                              # noqa: E731
    reference = core.future_nonlinearity(cubic, design, covariance)
    scaled = core.future_nonlinearity(lambda d: cubic(d / units), design / units, covariance * np.outer(units, units))
    assert reference > 1e-3 and scaled == pytest.approx(reference, rel=1e-10)


# --- window growth and the acceptance conditions ---------------------------------------------

def test_windows_grow_skip_empty_steps_and_keep_the_last_observations():
    t = np.concatenate([np.arange(0.0, 61.0), np.arange(200.0, 261.0)]) * 60.0          # a gap of 139 min
    sizes = list(core.window_sizes(t, 1800.0, 20))
    assert sizes == [31, 61, 72, 102]               # 30, 60, 210 and 240 min; the last one leaves exactly 20
    assert list(core.window_sizes(t, 1800.0, 21)) == [31, 61, 72]
    assert list(core.window_sizes(t, 1800.0, 51)) == [31, 61]


def test_cost_limit_has_the_predeclared_tail():
    assert stats.chi2.sf(core.cost_limit(632), 632) == pytest.approx(1e-6, rel=1e-6)     # chi2.isf accuracy


def test_constants_agree_with_the_predeclaration_text():
    assert f"the next {driver.NU_HORIZON} observations" in RULE["nu"]["schedule"]
    assert f"first {driver.SHORT_WINDOW_S / 60:g} min" in SPEC["design"]["estimators"]["SHORT_SRUKF"]["start"]
    assert f"isf({core.COST_TAIL:.0e}".replace("e-06", "e-6") in RULE["accept_when_all"]["map_cost_max"]


def _problem(measurement_type: str) -> SimpleNamespace:
    """12 h of one-minute epochs; every geometry row and truth row holds its own epoch."""
    t = np.arange(0.0, 43200.0, 60.0)
    obs = np.zeros((t.size, 7))
    obs[:, 0], obs[:, 5 if measurement_type == "position" else 6] = t, np.arange(1, t.size + 1)
    rows = np.repeat(t[:, None], 3, axis=1)
    geo = PassGeometry(t, rows, rows, np.repeat(rows[:, :, None], 3, axis=2), (), measurement_type)
    return SimpleNamespace(cell={"measurement_type": measurement_type}, t=t, obs=obs, geo=geo,
                           truth=np.repeat(t[:, None], 6, axis=1), start=np.zeros(6), p0=np.eye(6), end=t.size - 1)


@pytest.mark.parametrize(("measurement_type", "column"), [("position", 5), ("range_rate", 6)])
def test_cut_problem_keeps_the_geometry_of_every_observation(measurement_type, column):
    """The index selects the station geometry too: an uncut geometry array gives the arc start instead."""
    rest = driver.remaining_problem(_problem(measurement_type), 240, np.ones(6), np.eye(6))
    index = rest.obs[:, column].astype(int) - 1
    assert rest.obs[0, 0] == 241 * 60.0
    for history in (rest.t, rest.geo.t_s, *(getattr(rest.geo, n)[:, 0] for n in ("earth_pos_mci_m", "earth_vel_mci_mps")),
                    rest.geo.x_j2000_to_itrf93[:, 0, 0], rest.truth[:, 0]):
        np.testing.assert_array_equal(history[index], rest.obs[:, 0])
    assert rest.t[rest.end] == rest.obs[-1, 0]


def _stub(monkeypatch: pytest.MonkeyPatch, nu: float = 0.1, **change: object) -> dict[str, object]:
    """Handover of a stubbed solver that gives the same answer in every window."""
    def fit(_: object, count: int) -> dict[str, object]:
        return {"k": count - 1, "x": np.ones(6), "p": np.eye(6), "converged": True, "cost": 0.0, **change}

    monkeypatch.setattr(driver, "_window_fit", fit)
    monkeypatch.setattr(driver, "nonlinearity_index", lambda rest, horizon: nu)
    monkeypatch.setattr(driver.handoff, "orbit_frame_nees", lambda *_: 6.0)
    return driver.handover(_problem("range_rate"), RULE)


def test_handover_takes_the_first_window_when_every_condition_holds(monkeypatch):
    out = _stub(monkeypatch)
    assert out["ok"] and out["windows"] == 1 and out["time_min"] == 30.0
    assert out["rest"].obs[0, 0] == 1860.0                    # no observation is used twice


@pytest.mark.parametrize("change", [
    {"nu": 0.301}, {"converged": False}, {"cost": 1e9}, {"cost": float("nan")},
    {"p": np.diag([1.0, 1.0, 1.0, 1.0, 1.0, -1.0])}])
def test_one_failed_condition_blocks_every_window(monkeypatch, change):
    out = _stub(monkeypatch, **change)
    assert not out["ok"] and out["failure"] == "no handover" and out["windows"] == 21     # 660 min leave 59 < 60


def test_histories_of_different_length_keep_their_common_last_updates():
    rows = [{"WARM_EKF": {"ok": True, "failure": "", "nees_epoch": np.arange(9.0 - n, 9.0)}} for n in (5, 3)]
    rows.append({"WARM_EKF": {"ok": False, "failure": "no handover"}})
    history = driver._stack_estimator(rows, "WARM_EKF")["nees_epoch"]
    np.testing.assert_array_equal(history, [[6.0, 7.0, 8.0], [6.0, 7.0, 8.0], [np.nan] * 3])


# --- gates and verdict -----------------------------------------------------------------------

def test_rms_ratio_of_a_scaled_error_is_exact():
    reference = np.random.default_rng(1).chisquare(3, 50)
    out = core.rms_ratio(1.2 * reference, reference, seed=2)
    assert out["ratio"] == pytest.approx(1.2, rel=1e-12) and out["upper_97.5"] == pytest.approx(1.2, rel=1e-12)


@pytest.mark.parametrize(("ekf", "srukf", "valid", "expected"), [
    (True, True, True, "QUALIFIED_BOTH"), (True, False, True, "QUALIFIED_EKF"),
    (False, True, True, "QUALIFIED_SRUKF"), (False, False, True, "NOT_QUALIFIED"), (True, True, False, "INVALID_SETUP")])
def test_verdict_table(ekf, srukf, valid, expected):
    assert core.verdict({"WARM_EKF": ekf, "WARM_SRUKF": srukf}, valid) == expected


def _cell(name: str, scale: dict[str, float]) -> dict[str, np.ndarray]:
    """One synthetic cell: exact chi-square quantiles times ``scale`` as NEES, matching errors."""
    nees = stats.chi2.ppf((np.arange(TRIALS) + 0.5) / TRIALS, 6)
    ones, windows = np.ones(TRIALS), np.full((TRIALS, 2), 1.0)
    a = {f"HANDOVER/{k}": ones for k in ("ok", "time_min", "nu", "nees", "windows", "elapsed_s")}
    a.update({f"HANDOVER/{k}": windows for k in driver.WINDOW_KEYS})
    for e in ESTIMATORS:
        error = np.zeros((TRIALS, 6))
        error[:, 0] = np.sqrt(nees * scale.get(e, 1.0))
        error[:, 3] = 1e-3
        a.update({f"{e}/{k}": v for k, v in {
            "nees": nees * scale.get(e, 1.0), "ok": ones.astype(bool), "error": error, "error_orbit": error + 1e-3 * np.eye(6)[
                np.arange(TRIALS) % 6], "covariance_orbit": np.tile(np.eye(6), (TRIALS, 1, 1)), "nees_cartesian": nees,
            "log_score": ones, "energy_score_m": ones, "prediction_nees": ones, "prediction_error_m": ones,
            "elapsed_s": ones, "warnings": 0 * ones, "failure": np.full(TRIALS, "")}.items()})
    a["REF/decrement"] = 0.01 * ones
    a["control/residual_at_truth_sigma"], a["control/bound_position_rms_m"] = np.array(1e-3), np.array(1.0)
    if name in driver.CONTROL_CELLS:
        a["control/v2_restart_sigma"] = np.zeros(3)
    if name == "W0":
        a["control/v5_repeat"] = np.ones(3, bool)
    return a


def _study(**change: dict[str, float]) -> dict[str, dict[str, np.ndarray]]:
    """All cells with the SR-UKF optimistic in W2; ``change`` sets the NEES scales of a cell."""
    return {n: _cell(n, {**({"SRUKF": 5.0, "SHORT_SRUKF": 5.0} if n == "W2" else {}), **change.get(n, {})}) for n in CELLS}


@pytest.mark.parametrize(("change", "expected"), [
    ({}, "QUALIFIED_BOTH"),
    ({"W7": {"WARM_SRUKF": 1.5}}, "QUALIFIED_EKF"),
    ({"W3": {"WARM_SRUKF": 1.5, "WARM_EKF": 1.5}}, "QUALIFIED_BOTH"),             # the 20 km cell is not gated
    ({"W3": {"REF": 1.5}}, "QUALIFIED_BOTH"),                                      # nor are its controls
    ({"W6": {"REF": 1.5}}, "INVALID_SETUP"),
    ({"W2": {"SRUKF": 1.0}}, "INVALID_SETUP")])                                    # V3: no problem to solve
def test_evaluation_applies_gates_and_controls(change, expected):
    assert evaluation.evaluate(SPEC, _study(**change))["verdict"] == expected


def test_accuracy_gate_is_separate_from_the_consistency_gate():
    study = _study()
    study["W1"]["WARM_EKF/error"] = 1.2 * study["W1"]["WARM_EKF/error"]
    out = evaluation.evaluate(SPEC, study)
    assert out["cells"]["W1"]["gates"]["WARM_EKF"]["G1"] and not out["cells"]["W1"]["gates"]["WARM_EKF"]["G2"]
    assert out["verdict"] == "QUALIFIED_SRUKF"


def test_missing_cell_gives_no_verdict_and_20km_result_is_reported():
    study = _study(W3={"WARM_SRUKF": 1.5})
    assert evaluation.evaluate(SPEC, study)["domain_20km"] == {"WARM_EKF": True, "WARM_SRUKF": False}
    study.pop("W7")
    assert evaluation.evaluate(SPEC, study)["verdict"] == "INCOMPLETE"


def test_too_many_trials_without_handover_fail_the_candidate():
    study = _study()
    study["W5"]["WARM_EKF/ok"] = np.arange(TRIALS) >= 16                          # 5.3 %
    out = evaluation.evaluate(SPEC, study)
    assert out["cells"]["W5"]["estimators"]["WARM_EKF"]["label"] == "NOT_ROBUST" and out["verdict"] == "QUALIFIED_SRUKF"


def test_development_never_opens_the_held_out_orbit():
    with pytest.raises(SystemExit):
        driver.main(["development", "--cells", "W6"])
