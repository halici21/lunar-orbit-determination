"""EU M4: likelihood of Student-t measurement noise seen through Gaussian prediction error, and its fit.

Oracles: ``scipy.stats.t.logpdf`` (no prediction error), an adaptive QUADPACK quadrature of the convolution
(``scipy.integrate.quad``, independent of the trapezoid in log of the mixing variable), and plain UKF updates
(``filters.ukf_update`` without the robust option) for the innovation covariance before inflation.
"""
from __future__ import annotations

import math
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.stats import t as student_t

from lunar_od.filters import UKFAdaptiveConfig, UKFState, UnscentedTransformConfig, ukf_predict, ukf_update
from lunar_od.student_t_dof import (
    DOF_UPPER,
    HEAVY_TAIL_LIMIT,
    LR_LIMIT_95,
    StudentTComponents,
    StudentTDofError,
    convolved_log_likelihood,
    fit_student_t_dof,
    likelihood_ratio_statistic,
    robust_ukf_components,
)

VALUES = np.array([0.3, 5.0, -40.0])  # the last one is a 40 sigma outlier


@pytest.mark.parametrize("dof", [0.5, 2.0, 5.0, 50.0, 1000.0])
def test_without_prediction_error_it_is_the_t_density(dof):
    components = StudentTComponents(VALUES**2, np.zeros(3))
    expected = np.sum(student_t.logpdf(VALUES / 1.3, dof) - math.log(1.3))
    # trapezoid rule in log x converges exponentially; pilot error below 1e-12 (sum of three log densities)
    assert convolved_log_likelihood(components, 1.3, dof) == pytest.approx(expected, abs=1e-10)


def _quadpack(y, g, scale, dof):
    """log of int N(y - w; 0, g) t_dof(w / scale) / scale dw, adaptive quadrature."""
    density = lambda w: (math.exp(-0.5 * (y - w) ** 2 / g) / math.sqrt(2 * math.pi * g)  # noqa: E731
                         * student_t.pdf(w / scale, dof) / scale)
    half = 12.0 * math.sqrt(g)  # the product lives between w = 0 (t peak) and w = y (Gaussian peak)
    value = quad(density, min(y, 0.0) - half, max(y, 0.0) + half, epsabs=0.0, epsrel=1e-12, limit=400,
                 points=[y, 0.0])[0]
    return math.log(value)


@pytest.mark.parametrize("dof", [0.5, 2.0, 5.0, 50.0, 1000.0])
def test_with_prediction_error_it_is_the_convolution(dof):
    g = np.array([2.0, 0.5, 9.0])
    components = StudentTComponents(VALUES**2, g)
    expected = sum(_quadpack(y, gi, 1.3, dof) for y, gi in zip(VALUES, g))
    # 12 prediction sigmas beyond both peaks cut off below 1e-30 of the integrand; QUADPACK epsrel 1e-12; measured
    # difference 1.1e-12 (sum of three log densities), so 1e-10 leaves room for platform round-off only
    assert convolved_log_likelihood(components, 1.3, dof) == pytest.approx(expected, abs=1e-10)


def _updates(adaptive, measurements):
    """UKF updates of a 2-state linear model with a mixing H and unequal R; one record per measurement."""
    config = UnscentedTransformConfig(alpha=0.5)
    h = np.array([[1.0, 0.4], [-0.3, 2.0]])
    noise = np.diag([1.0, 4.0])
    predicted, sigma_x, wm, wc = ukf_predict(UKFState(x=np.zeros(2), p=np.diag([3.0, 0.5])), lambda x: x,
                                             config=config)
    return [ukf_update(predicted, sigma_x, wm, wc, z, lambda x: h @ x, noise, adaptive_config=adaptive,
                       config=config)[1] for z in measurements], noise


def _result(diagnostics):
    return SimpleNamespace(
        innovations=np.array([d.innovation for d in diagnostics]),
        innovation_covariances=np.array([d.innovation_covariance for d in diagnostics]),
        robust_component_weights=np.array([d.robust_component_weights for d in diagnostics]),
        measurement_noise_scales=np.array([d.measurement_noise_scale for d in diagnostics]),
        accepted_components=np.array([d.accepted_components for d in diagnostics]))


MEASUREMENTS = [np.array([20.0, 0.2]), np.array([0.1, -30.0]), np.array([0.5, 1.0])]


def test_the_covariance_before_robust_inflation_is_recovered():
    robust, noise = _updates(UKFAdaptiveConfig(robust_measurement_update=True, robust_student_t_dof=4.0),
                             MEASUREMENTS)
    plain, _ = _updates(None, MEASUREMENTS)
    assert np.any(_result(robust).robust_component_weights < 0.5)  # the outliers were down-weighted
    components = robust_ukf_components(_result(robust), np.repeat(noise[None], 3, axis=0))
    expected_g = np.array([np.diag(d.innovation_covariance) / np.diag(noise) - 1.0 for d in plain]).ravel()
    expected_y2 = np.array([d.innovation**2 / np.diag(noise) for d in plain]).ravel()
    # S of order 10 recovered by subtracting R (1/w - 1) with 1/w <= 20: round-off below 1e-13 absolute
    np.testing.assert_allclose(components.g, expected_g, rtol=0.0, atol=1e-12)
    np.testing.assert_allclose(components.y2, expected_y2, rtol=1e-14)


def _synthetic(dof, n=600, seed=11):
    rng = np.random.default_rng(seed)
    g = rng.uniform(0.0, 2.0, n)
    noise = rng.standard_t(dof, n) * 1.2 if math.isfinite(dof) else rng.standard_normal(n) * 1.2
    return StudentTComponents((np.sqrt(g) * rng.standard_normal(n) + noise) ** 2, g)


def test_t_data_give_a_covering_interval_and_heavy_tails():
    components = _synthetic(4.0)
    fit = fit_student_t_dof(components)
    assert fit.converged and fit.heavy_tails and fit.tail_statistic > HEAVY_TAIL_LIMIT
    low, high = fit.dof_interval
    assert low < 4.0 < high and fit.scale_interval[0] < 1.2 < fit.scale_interval[1]
    # the interval ends are roots of the profile statistic; brentq xtol 1e-6 in log(nu) gives about 1e-5 in it
    assert likelihood_ratio_statistic(components, fit, "nu", high) == pytest.approx(LR_LIMIT_95, abs=1e-3)
    assert likelihood_ratio_statistic(components, fit, "nu", 4.0) <= LR_LIMIT_95


def test_gaussian_data_give_no_heavy_tails():
    components = _synthetic(math.inf)
    fit = fit_student_t_dof(components)
    assert not fit.heavy_tails
    assert fit.scale_interval[0] < 1.2 < fit.scale_interval[1]
    if fit.dof_at_upper_bound:
        assert fit.dof == DOF_UPPER and fit.dof_interval[1] is None and fit.gaussian_limit_converged


def test_refusals():
    noise = np.diag([1.0, 4.0])
    adaptive, _ = _updates(UKFAdaptiveConfig(adaptive_measurement_noise=True), MEASUREMENTS)
    with pytest.raises(StudentTDofError, match="adaptive"):
        robust_ukf_components(_result(adaptive), np.repeat(noise[None], 3, axis=0))
    plain, _ = _updates(None, MEASUREMENTS)
    gated = _result(plain)
    gated.accepted_components[1, 0] = False
    with pytest.raises(StudentTDofError, match="gating"):
        robust_ukf_components(gated, np.repeat(noise[None], 3, axis=0))
    with pytest.raises(StudentTDofError, match="diagonal"):
        robust_ukf_components(_result(plain), np.repeat(np.array([[1.0, 0.1], [0.1, 4.0]])[None], 3, axis=0))
    with pytest.raises(StudentTDofError, match="negative"):
        robust_ukf_components(_result(plain), np.repeat(100.0 * noise[None], 3, axis=0))
    broken = _result(plain)
    broken.innovations[0, 0] = math.nan
    with pytest.raises(StudentTDofError, match="finite"):
        robust_ukf_components(broken, np.repeat(noise[None], 3, axis=0))
    with pytest.raises(StudentTDofError):
        StudentTComponents(np.array([1.0, math.inf]), np.zeros(2))
    with pytest.raises(StudentTDofError):
        convolved_log_likelihood(StudentTComponents(np.ones(2), np.zeros(2)), 1.0, -3.0)
