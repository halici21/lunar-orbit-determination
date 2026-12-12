"""Sigma-point RTS smoother: exact on linear models, and on a lunar arc consistent with the filter run it reads."""
import numpy as np
import pytest

import lunar_od.filters as filters
from lunar_od.ekf import rts_smooth, run_lunar_ekf
from lunar_od.filters import UKFAdaptiveConfig, UnscentedTransformConfig, run_lunar_ukf
from lunar_od.sigma_point_smoother import SmootherError, sigma_point_rts_smooth, smooth_lunar_ukf
from tests.test_ekf_smoother import (
    MU_MOON, _add_noise, _arc, _batch_map, _earth, _linear_case, _run_linear_filter, _sun,
)

RULES = ("unscented", "cubature3", "cubature5")
Q_PSD = 1e-8  # m^2/s^3, the EU M2 value
Q_MODEL = {"process_noise": Q_PSD, "process_noise_model": "continuous_white_acceleration"}


def _linear_smoothed(rule, q_scale, seed=1):
    case = _linear_case(seed, q_scale=q_scale)
    phi, q, n = case[0], case[3], case[6].shape[0]
    history = _run_linear_filter(*case)
    smoothed = sigma_point_rts_smooth(history[0], history[1], [None] + [lambda x: phi @ x] * (n - 1),
                                      [None] + [q] * (n - 1), config=UnscentedTransformConfig(point_rule=rule))
    return case, history, smoothed


@pytest.mark.parametrize("rule", RULES)
def test_linear_model_equals_rts_and_batch_map(rule):
    case, history, smoothed = _linear_smoothed(rule, 1e-4)
    reference = rts_smooth(*history)
    x_map, p_map = _batch_map(*case)
    for x, p in ((reference.state_estimates, reference.covariances), (x_map, p_map)):
        # float64 round-off of 11 backward steps and of the 48 x 48 batch normal matrix; the states are near 1e2
        np.testing.assert_allclose(smoothed.state_estimates, x, rtol=1e-9, atol=1e-8)
        sigma = np.sqrt(np.diagonal(p, axis1=1, axis2=2))
        np.testing.assert_allclose(smoothed.covariances / (sigma[:, :, None] * sigma[:, None, :]),
                                   p / (sigma[:, :, None] * sigma[:, None, :]), rtol=0, atol=1e-9)
    np.testing.assert_allclose(smoothed.gains[:-1], reference.gains[:-1], rtol=0, atol=1e-9)
    np.testing.assert_allclose(smoothed.predicted_states[1:], history[2][1:], rtol=1e-12)
    np.testing.assert_array_equal(smoothed.state_estimates[-1], history[0][-1])
    np.testing.assert_array_equal(smoothed.covariances[-1], history[1][-1])


def test_without_process_noise_the_smoothed_states_lie_on_one_trajectory():
    case, _, smoothed = _linear_smoothed("cubature3", 0.0, seed=2)
    x = smoothed.state_estimates
    np.testing.assert_allclose(x[1:], x[:-1] @ case[0].T, rtol=0, atol=1e-8)  # round-off, as in the EKF RTS test


def test_covariance_inflation_equals_rts_with_the_inflated_prediction():
    phi, _, _, q, _, p0, _ = _linear_case(1, q_scale=1e-4)
    x = np.array([[1.0, 2.0, 0.1, 0.2], [3.0, 1.0, 0.2, 0.1]])
    p = np.array([p0, 0.5 * p0])
    predicted = 1.3 * (phi @ p0 @ phi.T + q)
    reference = rts_smooth(x, p, [x[0], phi @ x[0]], [p0, predicted], [np.eye(4), phi])
    smoothed = sigma_point_rts_smooth(x, p, [None, lambda v: phi @ v], [None, q], covariance_inflation=1.3)
    np.testing.assert_allclose(smoothed.state_estimates, reference.state_estimates, rtol=1e-12)  # round-off
    np.testing.assert_allclose(smoothed.covariances, reference.covariances, rtol=1e-10, atol=1e-12)


def test_updates_at_one_epoch_share_one_smoothed_solution():
    case = _linear_case(3, q_scale=1e-4)
    phi, q = case[0], case[3]
    x, p = _run_linear_filter(*case)[:2]
    smoothed = sigma_point_rts_smooth(x[:3], p[:3], [None, None, lambda v: phi @ v], [None, None, q])
    np.testing.assert_array_equal(smoothed.state_estimates[0], smoothed.state_estimates[1])
    np.testing.assert_array_equal(smoothed.covariances[0], smoothed.covariances[1])
    np.testing.assert_array_equal(smoothed.predicted_states[1], x[0])
    np.testing.assert_array_equal(smoothed.gains[0], np.eye(4))
    assert np.all(np.isnan(smoothed.predicted_states[0]))


def test_invalid_histories_raise():
    x, p = np.zeros((2, 2)), np.array([np.eye(2)] * 2)
    identity = [None, lambda v: v]
    with pytest.raises(SmootherError, match="N x n"):
        sigma_point_rts_smooth(np.zeros((0, 2)), np.zeros((0, 2, 2)), [], [])
    with pytest.raises(SmootherError, match="one entry per"):
        sigma_point_rts_smooth(x, p, [None], [None, None])
    with pytest.raises(SmootherError, match="not finite"):
        sigma_point_rts_smooth(x * np.nan, p, identity, [None, None])
    with pytest.raises(SmootherError, match="update 0 is not positive definite"):
        sigma_point_rts_smooth(x, np.array([np.eye(2), -5.0 * np.eye(2)]), identity, [None, None])


# ---------------------------------------------------------------------------------------------------------
# Lunar arcs
# ---------------------------------------------------------------------------------------------------------


def _lunar_run(measurement_type="position", sigma0=200.0, bias=False, **options):
    x0, t, _, geo, clean = _arc(measurement_type)
    rng = np.random.default_rng(1)
    p0 = np.diag([sigma0**2] * 3 + [(1e-3 * sigma0) ** 2] * 3)
    guess = x0 + rng.multivariate_normal(np.zeros(6), p0)
    if bias:
        size = 3 * len(geo.stations)
        guess = np.concatenate([guess, np.zeros(size)])
        p0 = np.diag(np.concatenate([np.diag(p0), np.tile([25.0, 1e-8, 1e-8], len(geo.stations))]))
        options["bias_mode"] = "station_full"
    args = (t, _add_noise(clean, measurement_type, rng), guess, p0, geo, MU_MOON, 0.0, 0.0, _earth, _sun)
    options = {"rtol": 1e-12, "atol": 1e-13, **options}
    return run_lunar_ukf(*args, **options), args, options


_SCALED = {**Q_MODEL, "adaptive_config": UKFAdaptiveConfig(
    covariance_inflation=1.05, adaptive_process_noise=True, initial_process_noise_scale=2.0)}
_ROBUST = {**Q_MODEL, "adaptive_config": UKFAdaptiveConfig(robust_measurement_update=True)}


@pytest.mark.parametrize(("measurement_type", "options"), [
    *[(kind, {**Q_MODEL, "config": UnscentedTransformConfig(point_rule=rule)})
      for kind in ("position", "range_rate") for rule in RULES],
    ("position", {}), ("position", _SCALED), ("position", _ROBUST), ("position", {"bias": True}),
])
def test_redrawn_predictions_equal_those_of_the_filter(monkeypatch, measurement_type, options):
    captured = []
    original = filters.square_root_ukf_predict

    def spy(*args, **kwargs):
        out = original(*args, **kwargs)
        captured.append((out[0].x.copy(), out[0].p.copy()))
        return out

    monkeypatch.setattr(filters, "square_root_ukf_predict", spy)
    result, args, options = _lunar_run(measurement_type, **options)
    smoothed = smooth_lunar_ukf(result, *args, **options)
    for k in np.flatnonzero(np.diff(result.t_update_s)) + 1:
        sigma = np.sqrt(np.diag(captured[k][1]))
        # 1e-15 for non-negative weights; the degree-5 rule loses digits in its weighted downdates (5e-9 seen)
        assert np.max(np.abs(smoothed.predicted_states[k] - captured[k][0]) / sigma) < 1e-7
        assert np.max(np.abs(smoothed.predicted_covariances[k] - captured[k][1]) / np.outer(sigma, sigma)) < 1e-7


def test_standard_covariance_form_gives_the_same_smoothed_solution():
    smoothed = []
    for form in ("square_root", "standard"):
        result, args, options = _lunar_run(covariance_form=form, **Q_MODEL)
        smoothed.append(smooth_lunar_ukf(result, *args, **options))
    sigma = np.sqrt(np.diagonal(smoothed[0].covariances, axis1=1, axis2=2))
    difference = np.abs(smoothed[0].state_estimates - smoothed[1].state_estimates) / sigma
    assert np.max(difference) < 1e-6  # round-off of two algebraically equal updates from a 200 m prior


def test_small_prior_agrees_with_the_ekf_smoother():
    result, args, options = _lunar_run(sigma0=20.0, **Q_MODEL)
    smoothed = smooth_lunar_ukf(result, *args, **options)
    ekf = run_lunar_ekf(*args, smooth=True, **options).smoothed
    sigma = np.sqrt(np.diagonal(ekf.covariances, axis1=1, axis2=2))
    # 20 m prior: both linearisations are adequate (phase_d3_ekf_rts_smoother.md); 0.1 sigma is the margin
    # that the filter comparison of test_ekf_smoother.py uses for the same arc
    assert np.max(np.abs(smoothed.state_estimates - ekf.state_estimates) / sigma) < 0.1
    np.testing.assert_allclose(np.sqrt(np.diagonal(smoothed.covariances, axis1=1, axis2=2)), sigma, rtol=0.05)
    assert np.all(np.diagonal(smoothed.covariances, axis1=1, axis2=2)
                  <= np.diagonal(result.covariances, axis1=1, axis2=2) * (1 + 1e-9))  # round-off margin


@pytest.mark.parametrize("change", [
    {"process_noise": 1.01 * Q_PSD}, {"process_noise": None}, {"config": UnscentedTransformConfig(alpha=0.5)},
    {"config": UnscentedTransformConfig(point_rule="cubature3")},
    {"adaptive_config": UKFAdaptiveConfig(covariance_inflation=1.001)},
])
def test_options_that_differ_from_the_filter_run_raise(change):
    result, args, options = _lunar_run(**Q_MODEL)
    with pytest.raises(SmootherError, match="do not reproduce the filter run"):
        smooth_lunar_ukf(result, *args, **{**options, **change})


def test_a_different_force_model_raises():
    result, args, options = _lunar_run(**Q_MODEL)
    args = (*args[:5], MU_MOON * (1.0 + 1e-6), *args[6:])
    with pytest.raises(SmootherError, match="do not reproduce the filter run"):
        smooth_lunar_ukf(result, *args, **options)


def test_first_observation_after_the_start_epoch():
    _, args, options = _lunar_run(sigma0=20.0, **_SCALED)
    args = (args[0], args[1][args[1][:, 0] > 0.0], *args[2:])
    smooth_lunar_ukf(run_lunar_ukf(*args, **options), *args, **options)


@pytest.mark.parametrize("option", [
    {"solve_for_k_srp": True}, {"dmc": object()}, {"frozen_state_indices": (0,)},
    {"regularization_std_by_state": {0: 1.0}}, {"fast_sigma_propagator": lambda *a: None},
    {"use_stm_linearization": True},
])
def test_unsupported_runs_are_refused(option):
    result, args, options = _lunar_run()
    with pytest.raises(SmootherError, match=f"does not support a run with {next(iter(option))}"):
        smooth_lunar_ukf(result, *args, **options, **option)


def test_unknown_option_and_unset_unsupported_options():
    result, args, options = _lunar_run()
    with pytest.raises(TypeError, match="proces_noise"):
        smooth_lunar_ukf(result, *args, proces_noise=1.0, **options)
    smooth_lunar_ukf(result, *args, solve_for_k_srp=False, frozen_state_indices=(), dmc=None, **options)
