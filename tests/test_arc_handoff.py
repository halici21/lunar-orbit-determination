"""``lunar_od.arc_handoff`` and its use by ``run_batch_arc_sequence`` (WP4.10-I, -I2, -I3).

Oracles: linear least squares, the Rosenbrock valley, finite differences of the MAP cost
written from the production residuals, residuals of one independent propagation, the true
state of noise-free data, the addition of information. No SPICE.
"""
from __future__ import annotations

from dataclasses import replace

import numpy as np
import pytest

from lunar_od import arc_handoff as ah
from lunar_od import estimators as est
from lunar_od.dynamics import propagate_state
from lunar_od.measurements import compute_position_residuals, compute_range_rate_residuals
from lunar_od.orbit_frame import orbit_frame_coordinates, orbit_frame_state_jacobian
from lunar_od import scenarios
from lunar_od.scenarios import run_batch_arc_sequence
from tests import test_scenarios as T

MU = 4902.800066e9                                                # m^3/s^2
OFFSET = np.array([80.0, -60.0, 40.0, 0.02, -0.01, 0.015])        # m, m/s
XI_SIGMA = np.array([1e-4, 5e-5, 1e-4, 50.0, 5e-2, 5e-2])         # rad, m, m/s
LLO = np.array([1.2e6, -1.1e6, 0.8e6, 700.0, 1100.0, 450.0])      # m, m/s


# ---------------------------------------------------------------- map_fit

def test_linear_problem_gives_the_least_squares_solution():
    rng = np.random.default_rng(11)
    units = np.array([1e-6, 1e-6, 1e-5, 10.0, 1e-2, 1e-3])
    design, y = rng.standard_normal((20, 6)) / units, rng.standard_normal(20)
    r = np.triu(rng.standard_normal((6, 6)) + 3.0 * np.eye(6)) / units
    fit = ah.map_fit(lambda xi: (y - design @ xi, design), r, np.zeros(6))
    information = design.T @ design + r.T @ r
    sigma = np.sqrt(np.diag(np.linalg.inv(information)))
    assert fit.converged and fit.detail == "DECREMENT" and fit.rejected == 0
    # normal equations in units spread over 1e7: their own error is about 1e-9 sigma
    np.testing.assert_allclose(fit.xi / sigma, np.linalg.solve(information, design.T @ y) / sigma, atol=1e-7)


def _rosenbrock(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    x, y = xi
    return np.array([1.0 - x, 10.0 * (x * x - y)]), np.array([[1.0, 0.0], [-20.0 * x, 10.0]])


@pytest.mark.parametrize("start", [[0.0, 0.0], [-1.2, 1.0]])
def test_step_control_follows_a_curved_valley_that_full_steps_leave(monkeypatch, start):
    monkeypatch.setattr(ah, "MAX_ITERATIONS", 200)                    # the classical start needs more than 40
    fit = ah.map_fit(_rosenbrock, 1e-6 * np.eye(2), np.array(start))
    assert fit.converged and fit.rejected > 0
    # the stop leaves at most 0.01 sigma; sigma of y in the valley is 2
    np.testing.assert_allclose(fit.xi, [1.0, 1.0], atol=0.02)


@pytest.mark.parametrize("offset, detail", [(0.05, "STATIONARY_AT_REJECTED_STEP"), (0.2, "")])
def test_a_rejected_step_ends_the_fit_only_when_the_correction_left_is_small(offset, detail):
    """The cost never falls, as under integration noise: 0.05 sigma left is stationary, 0.2 is not."""
    def model(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return np.array([offset if xi[0] == 0.0 else 1.0]), np.array([[1.0]])

    fit = ah.map_fit(model, np.array([[1e-9]]), np.zeros(1))
    assert fit.converged == bool(detail) and fit.detail == detail
    assert ah._stop_reason(fit) == ("Converged" if detail else "DampingLimit")


def test_iteration_limit_is_reported(monkeypatch):
    monkeypatch.setattr(ah, "MAX_ITERATIONS", 1)
    fit = ah.map_fit(_rosenbrock, 1e-6 * np.eye(2), np.array([-1.2, 1.0]))
    assert not fit.converged and ah._stop_reason(fit) == "MaxIter"


# ---------------------------------------------------------------- prior factor, noise, tolerances

def _covariance(reference: np.ndarray, sigma: np.ndarray = XI_SIGMA) -> np.ndarray:
    to_state = orbit_frame_state_jacobian(np.zeros(6), reference)
    return to_state @ np.diag(sigma**2) @ to_state.T


def test_prior_factor_recovers_the_orbit_frame_sigmas_where_the_floor_does_not():
    sigma = np.array([1e-3, 5e-4, 1e-3, 1e-1, 1e-5, 1e-5])
    p = _covariance(LLO, sigma)
    r = ah.prior_sqrt_information(p, LLO)
    assert np.allclose(r, np.triu(r)) and np.all(np.diag(r) > 0.0)
    # P is rounded in Cartesian components: eps * (1.6 m/s)^2 / (1e-5 m/s)^2 is 6e-6 relative
    np.testing.assert_allclose(np.sqrt(np.diag(np.linalg.inv(r.T @ r))), sigma, rtol=1e-4)
    to_state = orbit_frame_state_jacobian(np.zeros(6), LLO)
    floored = np.linalg.inv(to_state.T @ est._safe_information_from_covariance(p) @ to_state)
    assert np.sqrt(floored[5, 5]) > 10.0 * sigma[5]


def test_state_factor_inverts_the_covariance_of_state_and_bias():
    rng = np.random.default_rng(3)
    sigma = np.array([50.0] * 3 + [0.05] * 3 + [10.0, 1e-3])
    a = rng.standard_normal((8, 8)) + 3.0 * np.eye(8)
    p = np.diag(sigma) @ a @ a.T @ np.diag(sigma)
    r = ah.state_sqrt_information(p, np.concatenate([LLO, [1.0, 2e-3]]))
    assert np.allclose(r, np.triu(r))
    # float64 round-off times the condition of the correlation matrix (below 1e3)
    np.testing.assert_allclose(r @ p @ r.T, np.eye(8), rtol=0, atol=1e-9)


@pytest.mark.parametrize("bad", [np.zeros((6, 6)), -np.eye(6), np.full((6, 6), np.nan),
                                 np.diag([1.0, 1.0, 1.0, 1.0, 1.0, -1e-3])])
def test_a_covariance_that_is_not_positive_definite_is_refused(bad):
    with pytest.raises(ah.ArcHandoffError):
        ah.prior_sqrt_information(bad, LLO)


def test_no_process_noise_argument_means_the_wp4_10i3_default():
    """0.01 m and 1e-6 m/s (1 sigma): WP4.10-I3 owner decision K2 = A."""
    np.testing.assert_array_equal(ah.handoff_process_noise(None), np.diag([0.01**2] * 3 + [1e-6**2] * 3))
    np.testing.assert_array_equal(ah.handoff_process_noise(np.zeros((6, 6))), np.zeros((6, 6)))


def test_tolerances_are_capped_and_never_loosened():
    assert ah.handoff_tolerances(1e-9, 1e-10) == (1e-11, 1e-12)
    assert ah.handoff_tolerances(1e-12, 1e-13) == (1e-12, 1e-13)
    with pytest.raises(ValueError):
        ah.HandoffDynamics((MU, 0.0, 0.0), None, None, 1e-9, 1e-12)


# ---------------------------------------------------------------- solve_handoff_arc

@pytest.fixture(scope="module")
def truth():
    t, x, earth, sun = T._matrix_truth_history(MU)
    stations = tuple(T._synthetic_rr_station(*s) for s in
                     ((0.0, 0.0, 0.0), (0.0, 90.0, 0.0), (45.0, -30.0, 500.0), (-35.0, 150.0, 600.0)))
    return t, x, earth, sun, stations


def _arcs(truth, kind, seed=None, starts=(0, 10), samples=9):
    t, x, _, _, stations = truth
    build = T._build_position_arc if kind == "position" else T._build_range_rate_arc
    arcs = tuple(build(i + 1, s, s + samples - 1, t, x, stations) for i, s in enumerate(starts))
    return arcs if seed is None else tuple(T._with_measurement_noise(a, seed=seed + i) for i, a in enumerate(arcs))


def _three_arcs(truth, kind):
    """Three arcs of six samples with measurement noise: arc 3 is the first one with a prior (WP4.10-I3)."""
    return _arcs(truth, kind, seed=5, starts=(0, 7, 14), samples=6)


def _dynamics(truth) -> ah.HandoffDynamics:
    return ah.HandoffDynamics((MU, 0.0, 0.0), truth[2], truth[3], 1e-12, 1e-13)


def _solve(truth, kind, arc, reference, covariance, **options):
    return ah.solve_handoff_arc(ah.HandoffArc(kind, arc.t_pass_s, arc.obs_data, arc.pass_geo, **options),
                                _dynamics(truth), reference, covariance)


def _cost(truth, kind, arc, reference, covariance, x):
    """The MAP cost from its definition: whitened residuals plus the orbit-frame prior."""
    d = _dynamics(truth)
    history = propagate_state(arc.t_pass_s, x[:6], *d.mu, d.get_earth_pos, d.get_sun_pos, rtol=1e-13, atol=1e-14)
    residuals = compute_position_residuals if kind == "position" else compute_range_rate_residuals
    weights = est._position_weight_diagonal if kind == "position" else est._range_rate_weight_diagonal
    y = residuals(history, arc.obs_data, arc.pass_geo)[0].copy().reshape(len(arc.obs_data), -1)
    y -= x[6:] if x.size > 6 else 0.0
    xi = np.concatenate([orbit_frame_coordinates(x[:6], reference[:6]), x[6:] - reference[6:]])
    to_xi = np.eye(x.size)
    to_xi[:6, :6] = np.linalg.inv(orbit_frame_state_jacobian(np.zeros(6), reference[:6]))
    prior = np.linalg.inv(to_xi @ covariance @ to_xi.T)
    return float(np.sum(weights(arc.obs_data, arc.pass_geo) * y.ravel()**2) + xi @ prior @ xi)


@pytest.mark.parametrize("kind, biases", [("position", 0), ("position", 3), ("range_rate", 0), ("range_rate", 4)])
def test_estimate_minimises_the_map_cost_and_reports_its_curvature(truth, kind, biases):
    arc = _arcs(truth, kind, seed=21)[1]
    reference = np.concatenate([arc.truth_state_history_mci[0, :6] + OFFSET, np.zeros(biases)])
    covariance = np.zeros((6 + biases, 6 + biases))
    covariance[:6, :6] = _covariance(reference[:6])
    bias_sigma = np.array([20.0, 1e-5, 1e-5] if kind == "position" else [20.0, 1e-2, 1e-5, 1e-5])[:biases]
    covariance[6:, 6:] = np.diag(bias_sigma**2)
    x, reason, stats = _solve(truth, kind, arc, reference, covariance)
    assert reason == "Converged" and stats.rank == 6 + biases
    half = np.linalg.cholesky(stats.posterior_covariance)

    def cost(step: np.ndarray) -> float:
        return _cost(truth, kind, arc, reference, covariance, x + half @ step)

    at_x = cost(np.zeros(6 + biases))
    # 6-state against 42-state integration: 1.1e-5 at rtol 1e-12, 1.7e-6 at 1e-13 (used here)
    assert at_x == pytest.approx(stats.final_cost, abs=5e-6)
    for e in np.eye(6 + biases):
        up, down = cost(e), cost(-e)
        # gradient in sigma: the fit stops below STEP_TOL_SIGMA
        assert abs(up - down) / 4.0 <= ah.STEP_TOL_SIGMA
        # unit curvature along every posterior axis; the rest is the second-order residual term
        assert (up + down) / 2.0 - at_x == pytest.approx(1.0, abs=1e-2)


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_a_weak_prior_gives_the_true_state_and_a_tight_prior_the_reference(truth, kind):
    arc = _arcs(truth, kind)[1]
    x_true = arc.truth_state_history_mci[0, :6]
    reference = x_true + OFFSET
    weak, _, stats = _solve(truth, kind, arc, reference, _covariance(reference, 1e3 * XI_SIGMA))
    sigma = np.sqrt(np.diag(stats.posterior_covariance))
    assert np.max(np.abs(weak - x_true) / sigma) <= 2.0 * ah.STEP_TOL_SIGMA
    tight, _, _ = _solve(truth, kind, arc, reference, _covariance(reference, 1e-6 * XI_SIGMA))
    # prior 1e6 times tighter than the offset's scale: the data moves the state below 1e-4 of the offset
    assert np.max(np.abs(tight - reference) / np.abs(OFFSET)) <= 1e-4


def test_outlier_rejection_removes_gross_errors(truth):
    arc = _arcs(truth, "range_rate")[1]
    x_true = arc.truth_state_history_mci[0, :6]
    obs = arc.obs_data.copy()
    obs[5, 1] += 40.0 * arc.pass_geo.stations[int(obs[5, 5]) - 1].sigma_range_m
    bad, reference = replace(arc, obs_data=obs), x_true + OFFSET
    prior = _covariance(reference, 1e3 * XI_SIGMA)
    plain, _, _ = _solve(truth, "range_rate", bad, reference, prior)
    robust, reason, stats = _solve(truth, "range_rate", bad, reference, prior, robust_outlier_rejection=True)
    sigma = np.sqrt(np.diag(stats.posterior_covariance))
    assert reason == "Converged" and stats.rejected_components == 1
    assert stats.active_weight_fraction == pytest.approx(1.0 - 1.0 / (4 * len(obs)))
    assert np.max(np.abs(robust - x_true) / sigma) <= 2.0 * ah.STEP_TOL_SIGMA
    assert np.max(np.abs(plain - x_true) / sigma) > 1.0


def test_a_dropped_prior_is_reported(truth):
    """A prior 1e3 times too tight for its offset: the arc contradicts it and determines the state alone."""
    arc = _arcs(truth, "range_rate")[1]
    x_true = arc.truth_state_history_mci[0, :6]
    reference = x_true + OFFSET
    prior = _covariance(reference, 1e-3 * XI_SIGMA)
    kept, _, _ = _solve(truth, "range_rate", arc, reference, prior)
    x, reason, stats = _solve(truth, "range_rate", arc, reference, prior, robust_outlier_rejection=True)
    sigma = np.sqrt(np.diag(stats.posterior_covariance))
    assert reason == "Converged" and stats.termination_detail.endswith("PRIOR_DROPPED")
    assert np.max(np.abs(x - x_true) / sigma) <= 2.0 * ah.STEP_TOL_SIGMA
    assert np.max(np.abs(kept - x_true) / sigma) > 1.0                        # only outlier rejection checks it


# ---------------------------------------------------------------- refit_first_arc

def _refit(truth, kind, arc, estimate, **options):
    return ah.refit_first_arc(ah.HandoffArc(kind, arc.t_pass_s, arc.obs_data, arc.pass_geo, **options),
                              _dynamics(truth), estimate, np.eye(6))


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_first_arc_refit_converges_whatever_the_estimator_left(truth, kind):
    """Noise-free data: the refit ends at the true state from an estimate that had not converged."""
    arc = _arcs(truth, kind)[0]
    x_true = arc.truth_state_history_mci[0, :6]
    x, p, refitted = _refit(truth, kind, arc, x_true + OFFSET)
    sigma = np.sqrt(np.diag(p))
    assert refitted and np.max(np.abs(x - x_true) / sigma) <= 2.0 * ah.STEP_TOL_SIGMA
    other = _refit(truth, kind, arc, x_true - 2.0 * OFFSET)[0]
    assert np.max(np.abs(x - other) / sigma) <= 4.0 * ah.STEP_TOL_SIGMA


def test_first_arc_with_little_data_hands_over_the_estimator_result(truth):
    arc = _arcs(truth, "position")[0]
    rows = arc.obs_data[:3]                                                   # 9 components, 6 unknowns
    x0 = arc.truth_state_history_mci[0, :6] + OFFSET
    x, p, refitted = _refit(truth, "position", replace(arc, obs_data=rows), x0)
    assert not refitted
    np.testing.assert_array_equal(x, x0)
    np.testing.assert_array_equal(p, np.eye(6))


def test_first_arc_refit_that_does_not_converge_is_an_error(truth, monkeypatch):
    monkeypatch.setattr(ah, "MAX_ITERATIONS", 1)
    arc = _arcs(truth, "position", seed=3)[0]
    with pytest.raises(ah.ArcHandoffError, match="did not converge"):
        _refit(truth, "position", arc, arc.truth_state_history_mci[0, :6] + 100.0 * OFFSET)


# ---------------------------------------------------------------- refit_first_arcs (WP4.10-I3)

def _handoff_arcs(kind, arcs):
    return tuple(ah.HandoffArc(kind, a.t_pass_s, a.obs_data, a.pass_geo) for a in arcs)


def _joint(truth, kind, arcs, estimate):
    return ah.refit_first_arcs(*_handoff_arcs(kind, arcs), _dynamics(truth), estimate)


# Largest residual difference between the stacked rows and one propagation at rtol 1e-13
# (both integrations at rtol 1e-13): 5.8e-7 m range, 9.3e-10 m/s range rate, 4.4e-11 and
# 9.2e-14 rad in the two angles; the tolerances are about 20 times these.
ROW_TOLERANCE = {"position": np.array([1e-5, 1e-9, 2e-12]),
                 "range_rate": np.array([1e-5, 2e-8, 1e-9, 2e-12])}


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_rows_of_the_second_arc_come_from_the_state_propagated_from_the_first_epoch(truth, kind):
    """Oracle: residuals of one propagation from the first epoch of arc 1 through both grids."""
    arcs = _arcs(truth, kind)
    x = arcs[0].truth_state_history_mci[0, :6] + OFFSET
    d = _dynamics(truth)
    joint = replace(d, rtol=ah.JOINT_FIT_RTOL, atol=ah.JOINT_FIT_ATOL)
    residual, design, _ = ah._arc_rows(_handoff_arcs(kind, arcs), joint, x, np.zeros(0))
    compute = compute_position_residuals if kind == "position" else compute_range_rate_residuals
    expected = []
    for k, arc in enumerate(arcs):
        t = np.concatenate([arcs[0].t_pass_s[:1], arc.t_pass_s]) if k else arc.t_pass_s
        history = propagate_state(t, x, *d.mu, d.get_earth_pos, d.get_sun_pos, rtol=1e-13, atol=1e-14)
        expected.append(compute(history[1:] if k else history, arc.obs_data, arc.pass_geo)[0].reshape(-1))
    columns = ROW_TOLERANCE[kind].size
    difference = np.abs(residual - np.concatenate(expected)).reshape(-1, columns)
    np.testing.assert_array_less(np.max(difference, axis=0), ROW_TOLERANCE[kind])
    step = np.array([1.0, 1.0, 1.0, 1e-3, 1e-3, 1e-3])                     # m, m/s
    slope = np.empty_like(design)
    for j in range(6):
        e = np.zeros(6)
        e[j] = step[j]
        plus, minus = (ah._arc_rows(_handoff_arcs(kind, arcs), joint, x + s * e, np.zeros(0))[0] for s in (1, -1))
        slope[:, j] = (plus - minus) / (2.0 * step[j])
    # design is d(prediction)/dx = -d(residual)/dx; central differences agree to 4.5e-9 of the
    # largest entry of each column (truncation plus integration noise), bound 1e-7
    np.testing.assert_array_less(np.max(np.abs(design + slope), axis=0), 1e-7 * np.max(np.abs(design), axis=0))


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_joint_fit_finds_the_true_state_and_adds_the_information_of_both_arcs(truth, kind):
    """Noise-free data: the fit ends at the truth from two starts; its covariance is below that of arc 1 alone."""
    arcs = _arcs(truth, kind)
    x_true = arcs[0].truth_state_history_mci[0, :6]
    x, p, stats = _joint(truth, kind, arcs, x_true + OFFSET)
    sigma = np.sqrt(np.diag(p))
    assert np.max(np.abs(x - x_true) / sigma) <= 2.0 * ah.STEP_TOL_SIGMA
    other = _joint(truth, kind, arcs, x_true - 2.0 * OFFSET)[0]
    assert np.max(np.abs(x - other) / sigma) <= 4.0 * ah.STEP_TOL_SIGMA
    assert stats.rank == 6 and stats.rejected_components == 0 and "PRIOR_DROPPED" not in stats.termination_detail
    np.testing.assert_allclose(stats.posterior_covariance, p, rtol=0, atol=0)
    alone = _refit(truth, kind, arcs[0], x_true + OFFSET)[1]
    whiten = np.linalg.inv(np.linalg.cholesky(alone))
    # P_alone - P_joint is positive semi-definite: eigenvalues of I - W P_joint W^T are >= 0
    # up to round-off of the whitening (condition of P_alone below 1e12, so 1e-6)
    assert np.min(np.linalg.eigvalsh(np.eye(6) - whiten @ p @ whiten.T)) >= -1e-6


def test_two_arcs_with_little_data_give_no_joint_fit(truth):
    arcs = tuple(replace(a, obs_data=a.obs_data[:1]) for a in _arcs(truth, "position"))   # 3 + 3 components
    assert _joint(truth, "position", arcs, arcs[0].truth_state_history_mci[0, :6] + OFFSET) is None


def test_joint_fit_that_does_not_converge_is_an_error(truth, monkeypatch):
    monkeypatch.setattr(ah, "MAX_ITERATIONS", 1)
    arcs = _arcs(truth, "position", seed=3)
    with pytest.raises(ah.ArcHandoffError, match="joint fit of the first two arcs did not converge"):
        _joint(truth, "position", arcs, arcs[0].truth_state_history_mci[0, :6] + 100.0 * OFFSET)


# ---------------------------------------------------------------- run_batch_arc_sequence

COLD = (np.array([60.0, -50.0, 35.0, 0.025, -0.020, 0.012]), np.array([80.0, -65.0, 45.0, 0.030, -0.025, 0.016]),
        np.array([-70.0, 55.0, -40.0, -0.020, 0.030, -0.014]))


def _run(truth, start_mode, estimator="srif", kind="position", arcs=None, **kwargs):
    options = dict(cold_start_bank=COLD, max_iter=20, rtol=1e-10, atol=1e-11) | kwargs
    arcs = _arcs(truth, kind, seed=5) if arcs is None else arcs
    return run_batch_arc_sequence(arcs, kind, start_mode, estimator, MU, 0.0, 0.0, truth[2], truth[3], **options)


def test_formal_and_sqrt_formal_are_one_handoff_and_leave_arc_one_alone(truth):
    cold, formal, sqrt_formal = (_run(truth, mode, arcs=_three_arcs(truth, "position"))
                                 for mode in ("cold", "formal", "sqrt_formal"))
    first, second, third = formal.arc_results
    np.testing.assert_array_equal(first.estimated_state, cold.arc_results[0].estimated_state)
    for mine, other in zip(formal.arc_results[1:], sqrt_formal.arc_results[1:]):
        np.testing.assert_array_equal(mine.estimated_state, other.estimated_state)
        np.testing.assert_array_equal(mine.posterior_covariance, other.posterior_covariance)
        assert mine.algorithmic_success and mine.condition_acceptable
    # arcs 1 and 2 are fitted without a prior; arc 3 is the first one with a prior
    assert first.prior_covariance is None and second.prior_covariance is None
    assert third.prior_sqrt_information is None
    r = sqrt_formal.arc_results[2].prior_sqrt_information
    # round-off times the condition of the prior correlation matrix
    np.testing.assert_allclose(r @ third.prior_covariance @ r.T, np.eye(6), rtol=0, atol=1e-6)


def test_result_records_the_handoff_that_ran(truth):
    profile = _run(truth, "formal", "bls_lm").numerical_profile
    assert profile["handoff_model"] == ah.HANDOFF_MODEL == "orbit_frame_map/3"
    assert (profile["rtol"], profile["handoff_rtol"], profile["handoff_atol"]) == (1e-10, 1e-11, 1e-12)
    assert (profile["handoff_joint_rtol"], profile["handoff_joint_atol"]) == (1e-13, 1e-14)
    assert profile["handoff_first_arc"] == "joint_refit_arcs_1_2"
    assert profile["handoff_process_noise_covariance"] == ah.handoff_process_noise(None).tolist()
    assert not any(key.startswith("handoff") for key in _run(truth, "hot").numerical_profile)


def test_process_noise_argument_replaces_the_default_and_is_added_once(truth):
    """Arc 3 gets the joint fit propagated from the first epoch of arc 1: Q once, not once per arc."""
    q = np.diag([4.0] * 3 + [4e-8] * 3)
    zero, default, given = (_run(truth, "formal", arcs=_three_arcs(truth, "position"),
                                 process_noise_covariance=v).arc_results[2].prior_covariance
                            for v in (np.zeros((6, 6)), None, q))
    for actual, noise in ((default, ah.handoff_process_noise(None)), (given, q)):
        # one rounding of P (below 1e6 m^2) in each difference
        np.testing.assert_allclose(actual - zero, noise, rtol=0, atol=1e-9)


def test_an_unusable_covariance_names_the_arc(truth):
    with pytest.raises(ah.ArcHandoffError, match="arc 3"):
        _run(truth, "formal", arcs=_three_arcs(truth, "position"), process_noise_covariance=-1e12 * np.eye(6))


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_arc_two_reports_the_joint_fit_and_arc_three_starts_from_it(truth, kind, monkeypatch):
    """Oracle: the joint fit the chain computed, propagated by the handoff dynamics (Phi P Phi^T, Q only at arc 3)."""
    seen = []

    def spy(first, second, dynamics, estimate):
        seen.append((dynamics, ah.refit_first_arcs(first, second, dynamics, estimate)))
        return seen[-1][1]

    monkeypatch.setattr(scenarios, "refit_first_arcs", spy)
    arcs = _three_arcs(truth, kind)
    result = _run(truth, "formal", kind=kind, arcs=arcs)
    (dynamics, (x, p, _)), = seen
    second, third = result.arc_results[1:]
    assert second.prior_covariance is None and second.stats.termination_detail.endswith("JOINT_FIT_WITH_ARC_1")
    joint = replace(dynamics, rtol=ah.JOINT_FIT_RTOL, atol=ah.JOINT_FIT_ATOL)   # amendment A3
    for k, arc_result, noise in ((1, second, np.zeros((6, 6))), (2, third, ah.handoff_process_noise(None))):
        moved = joint.augmented_history(np.array([arcs[0].t_pass_s[0], arcs[k].t_pass_s[0]]), x)[-1]
        phi = moved[6:42].reshape(6, 6, order="F")
        expected = phi @ p @ phi.T + noise
        if k == 1:
            # the same propagation as the chain's (same tolerances and span)
            np.testing.assert_allclose(second.estimated_state, moved[:6], rtol=0, atol=0)
            np.testing.assert_allclose(second.posterior_covariance, expected, rtol=1e-12, atol=0)
        else:
            np.testing.assert_allclose(third.prior_covariance, expected, rtol=1e-12, atol=0)


@pytest.mark.parametrize("joint", [True, False])
def test_every_prior_is_propagated_at_the_joint_tolerances(truth, joint, monkeypatch):
    """Amendments A3 and A4: every propagation of a batch formal chain integrates at JOINT_FIT_RTOL / JOINT_FIT_ATOL.

    At the handoff tolerances the integration error reached 0.4-0.7 posterior sigma of the thin
    joint covariance at arc 3 and 0.06 sigma at arc 12 (WP4.10-I3 V2 diagnoses, P3). The arc fits
    keep the handoff tolerances. ``joint=False`` is the single-arc fallback of WP4.10-I2.
    """
    calls = []
    original = scenarios._propagate_formal_handoff

    def spy(x, p, t0, t1, *args, rtol, atol, **kwargs):
        calls.append((t0, t1, rtol, atol))
        return original(x, p, t0, t1, *args, rtol=rtol, atol=atol, **kwargs)

    monkeypatch.setattr(scenarios, "_propagate_formal_handoff", spy)
    if not joint:
        monkeypatch.setattr(scenarios, "refit_first_arcs", lambda *args: None)
    arcs = _arcs(truth, "position", seed=5, starts=(0, 5, 10, 15), samples=5)   # 20 truth samples
    result = _run(truth, "formal", arcs=arcs, cold_start_bank=COLD + COLD[:1])
    assert result.numerical_profile["handoff_first_arc"] == ("joint_refit_arcs_1_2" if joint else "refit")
    assert (result.numerical_profile["handoff_rtol"], result.numerical_profile["handoff_atol"]) == \
        ah.handoff_tolerances(1e-10, 1e-11)                                    # the arc fits
    t = [float(a.t_pass_s[0]) for a in arcs]
    spans = [(t[0], t[1]), (t[0], t[2]), (t[2], t[3])] if joint else [(t[0], t[1]), (t[1], t[2]), (t[2], t[3])]
    assert calls == [(*span, ah.JOINT_FIT_RTOL, ah.JOINT_FIT_ATOL) for span in spans]


def test_without_a_joint_fit_the_first_arc_alone_is_refitted(truth, monkeypatch):
    monkeypatch.setattr(scenarios, "refit_first_arcs", lambda *args: None)
    result = _run(truth, "formal")
    assert result.numerical_profile["handoff_first_arc"] == "refit"
    assert result.arc_results[1].prior_covariance is not None
    assert "JOINT_FIT_WITH_ARC_1" not in result.arc_results[1].stats.termination_detail


@pytest.mark.parametrize("kind", ["position", "range_rate"])
def test_second_arc_starts_from_the_joint_fit_and_arc_one_is_reported_unchanged(truth, kind, monkeypatch):
    """One estimator iteration leaves arc 1 far from converged; the chain does not inherit that."""
    short, full = (_run(truth, "formal", kind=kind, max_iter=n, rtol=1e-12, atol=1e-13) for n in (1, 40))
    cold = _run(truth, "cold", kind=kind, max_iter=1, rtol=1e-12, atol=1e-13)
    np.testing.assert_array_equal(short.arc_results[0].estimated_state, cold.arc_results[0].estimated_state)
    assert not short.arc_results[0].algorithmic_success
    assert short.numerical_profile["handoff_first_arc"] == "joint_refit_arcs_1_2"
    sigma = np.sqrt(np.diag(full.arc_results[1].posterior_covariance))
    gap = np.abs(short.arc_results[1].estimated_state - full.arc_results[1].estimated_state) / sigma
    # both chains stop within STEP_TOL_SIGMA in each of the two arcs
    assert np.max(gap) <= 4.0 * ah.STEP_TOL_SIGMA


def test_outlier_rejection_also_works_for_position_and_warns_where_it_is_not_qualified(truth, caplog):
    arcs = _arcs(truth, "position", seed=5)
    obs = arcs[1].obs_data.copy()
    obs[2, 1] += 40.0 * arcs[1].pass_geo.stations[int(obs[2, 4]) - 1].sigma_range_m
    result = run_batch_arc_sequence((arcs[0], replace(arcs[1], obs_data=obs)), "position", "formal", "srif",
                                    MU, 0.0, 0.0, truth[2], truth[3], cold_start_bank=COLD,
                                    robust_outlier_rejection=True)
    assert result.arc_results[1].stats.rejected_components == 1 and "not qualified" not in caplog.text
    _run(truth, "formal", kind="range_rate", bias_mode="global", initial_bias=np.zeros(4),
         robust_outlier_rejection=True)
    assert "not qualified" in caplog.text
