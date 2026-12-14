"""Opt-in robust-weight covariance of the UKF update (``UKFAdaptiveConfig.robust_weight_covariance``).

EU M4 finding 3 (docs/validation/eu-m4-student-t-dof-2026-12-12.md): the Student-t weight compares the innovation
with ``S``; for range rate ``S`` is about 57 ``R``, so an outlier is nearly invisible. The opt-in value
``"measurement"`` compares it with ``R``. The default ``"innovation"`` must stay bit for bit what it was.

Oracles: the pre-change weight formula, copied verbatim (bitwise default), and a scalar random-walk range-rate model
whose steady-state prediction variance is about 56 ``R`` (``S`` about 57 ``R``, the EU M4 median).
"""
from __future__ import annotations

import numpy as np
import pytest

import lunar_od.filters as F
from lunar_od.filters import SquareRootUKFState, UKFAdaptiveConfig, UKFState

R_RR = (1e-3) ** 2  # (1 mm/s)^2 range-rate noise variance [m^2/s^2]
Q_RR = 55.0 * R_RR  # random walk: steady prior P = 56 R, so S = 57 R
OUTLIER_EPOCH = 15
OUTLIER_SIGMA = 10.0  # injected outlier in units of sqrt(R)


def _weights_before_the_option(innovation, innovation_covariance, measurement_covariance, adaptive, jitter):
    """``filters._robust_measurement_covariance`` at 005fd8c (before the option), verbatim apart from the name."""
    residual = np.asarray(innovation, dtype=float).reshape(-1)
    s_cov = F._symmetrize(np.asarray(innovation_covariance, dtype=float))
    r_cov = F._symmetrize(np.asarray(measurement_covariance, dtype=float))
    variance = np.clip(np.diag(s_cov), jitter, None)
    statistic = residual**2 / variance
    if adaptive.robust_loss == "student_t":
        dof = float(adaptive.robust_student_t_dof)
        weights = (dof + 1.0) / (dof + statistic)
    else:
        normalized_abs = np.sqrt(statistic)
        threshold = float(adaptive.robust_huber_threshold)
        weights = np.ones_like(normalized_abs)
        outlier = normalized_abs > threshold
        weights[outlier] = threshold / np.clip(normalized_abs[outlier], jitter, None)
    weights = np.clip(weights, adaptive.robust_min_component_weight, 1.0)
    scale = 1.0 / np.sqrt(weights)
    return F._symmetrize(scale[:, None] * r_cov * scale[None, :]), weights


def test_default_and_validation():
    assert UKFAdaptiveConfig().robust_weight_covariance == "innovation"
    UKFAdaptiveConfig(robust_weight_covariance="measurement")
    with pytest.raises(ValueError, match="robust_weight_covariance"):
        UKFAdaptiveConfig(robust_weight_covariance="residual")


@pytest.mark.parametrize("loss", ["student_t", "huber"])
def test_default_weights_are_bitwise_the_previous_formula(loss):
    rng = np.random.default_rng(20261212)
    adaptive = UKFAdaptiveConfig(robust_measurement_update=True, robust_loss=loss)
    for _ in range(200):
        m = int(rng.integers(1, 4))
        a = rng.standard_normal((m, m))
        r_cov = np.diag(rng.uniform(0.1, 10.0, m))
        s_cov = a @ a.T + r_cov
        innovation = 4.0 * rng.standard_normal(m)
        new = F._robust_measurement_covariance(innovation, s_cov, r_cov, adaptive, 1e-12)
        old = _weights_before_the_option(innovation, s_cov, r_cov, adaptive, 1e-12)
        for got, expected in zip(new, old):
            np.testing.assert_array_equal(got, expected)


def _range_rate_run(adaptive, square_root):
    """Scalar random-walk range rate [m/s], one 1 mm/s measurement per step, one 10-sigma outlier."""
    rng = np.random.default_rng(20261213)
    truth = 1.5e3 + np.cumsum(rng.normal(0.0, np.sqrt(Q_RR), OUTLIER_EPOCH + 5))
    z = truth + rng.normal(0.0, np.sqrt(R_RR), truth.size)
    z[OUTLIER_EPOCH] += OUTLIER_SIGMA * np.sqrt(R_RR)
    x0, p0 = np.array([z[0]]), np.array([[56.0 * R_RR]])
    state = SquareRootUKFState(x0, np.sqrt(p0)) if square_root else UKFState(x0, p0)
    predict = F.square_root_ukf_predict if square_root else F.ukf_predict
    update = F.square_root_ukf_update if square_root else F.ukf_update
    rows = []
    for k in range(1, truth.size):
        predicted, points, wm, wc = predict(state, lambda x: x, process_noise=np.array([[Q_RR]]))
        state, diagnostics = update(predicted, points, wm, wc, z[k : k + 1], lambda x: x[:1],
                                    np.array([[R_RR]]), adaptive_config=adaptive)
        rows.append((float(diagnostics.robust_component_weights[0]),
                     float(predicted.p[0, 0] + R_RR) / R_RR,  # S before the robust inflation, over R
                     abs(float(state.x[0] - predicted.x[0]))))
    return rows


@pytest.mark.parametrize("square_root", [False, True])
def test_opt_in_weight_sees_a_range_rate_outlier(square_root):
    base = dict(robust_measurement_update=True)  # Student-t, nu = 5, minimum weight 0.05
    default = _range_rate_run(UKFAdaptiveConfig(**base), square_root)
    opt_in = _range_rate_run(UKFAdaptiveConfig(**base, robust_weight_covariance="measurement"), square_root)
    w_default, s_over_r, step_default = default[OUTLIER_EPOCH - 1]
    w_opt_in, _, step_opt_in = opt_in[OUTLIER_EPOCH - 1]
    # the fixture is the EU M4 situation: S / R between 50 and 60 at the outlier
    assert 50.0 < s_over_r < 60.0
    # against S the 10-sigma outlier is about 1.3 sigma plus the prediction error; against R it is about 10 sigma
    # plus the prediction error: the opt-in weight is at least 5 times smaller (seed 20261213: 0.540 and 0.050)
    assert w_opt_in < 0.2 * w_default
    # so the outlier moves the opt-in estimate less (seed 20261213: 13.5 and 18.1 mm/s)
    assert step_opt_in < step_default
    # documented cost (docstring of filters._robust_measurement_covariance): while S >> R an inlier has
    # E[e^2 / R] = S / R, so the opt-in weight also drops for inliers (seed 20261213: median 0.13 against 1.0)
    inliers = [k for k in range(len(default)) if k != OUTLIER_EPOCH - 1]
    assert np.median([opt_in[k][0] for k in inliers]) < 0.5 < np.median([default[k][0] for k in inliers])
