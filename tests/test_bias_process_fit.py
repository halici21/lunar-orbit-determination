"""EU M3: restricted likelihood of an Ornstein-Uhlenbeck measurement bias, and the GLS step that uses it.

Oracle: the dense Gaussian formulas with the covariance ``noise_models.gauss_markov_covariance`` (independent of the
scalar Kalman recursion of the module) on irregular times with three interleaved series.
"""
from __future__ import annotations

import math

import numpy as np
import pytest

from lunar_od.bias_process_fit import (
    BIAS_PROCESS_PARAMETERS,
    BiasProcessError,
    bias_process_log_likelihood,
    fit_bias_process,
    gls_step,
)
from lunar_od.noise_mle import fit_noise_mle, profile_likelihood
from lunar_od.noise_models import gauss_markov_covariance, gauss_markov_whitening_matrix

THETA = {"sigma_bias": 1.7, "tau_s": 400.0, "sigma_white": 0.6}


def _data(n=40, p=3, seed=1):
    rng = np.random.default_rng(seed)
    t = np.cumsum(rng.uniform(5.0, 90.0, n))
    groups = rng.integers(0, 3, n)
    x = rng.standard_normal((n, p)) * np.array([1.0, 1e4, 1e-3])[:p]  # columns in different units
    return t, rng.standard_normal(n), x, groups


def _dense(t, groups, theta):
    white = theta.get("sigma_white", 0.0)
    return theta["sigma_bias"] ** 2 * gauss_markov_covariance(t, groups, theta["tau_s"]) + white**2 * np.eye(t.size)


def _dense_reml(v, r, x):
    information = x.T @ np.linalg.solve(v, x)
    vr = np.linalg.solve(v, r)
    quadratic = r @ vr - (x.T @ vr) @ np.linalg.solve(information, x.T @ vr)
    logdet = lambda m: np.linalg.slogdet(m)[1]  # noqa: E731
    return -0.5 * ((r.size - x.shape[1]) * math.log(2 * math.pi) + logdet(v) + logdet(information) - logdet(x.T @ x)
                   + quadratic)


@pytest.mark.parametrize("theta", [THETA, {"sigma_bias": 0.8, "tau_s": 60.0}])
def test_restricted_likelihood_equals_the_dense_formula(theta):
    t, r, x, groups = _data()
    value = bias_process_log_likelihood(t, r, x, groups)(theta)
    # 40 values, condition numbers below 1e4: round-off below 1e-11 of a value of order 50
    assert value == pytest.approx(_dense_reml(_dense(t, groups, theta), r, x), rel=1e-10)


def test_without_partials_it_is_the_ordinary_likelihood():
    t, r, _, groups = _data()
    theta = {"sigma_bias": 1.3, "tau_s": 200.0}
    white = gauss_markov_whitening_matrix(t, groups, 200.0) @ (r / 1.3)  # Prais-Winsten; |W| gives log|V|
    log_w = np.sum(np.log(np.diag(gauss_markov_whitening_matrix(t, groups, 200.0)))) - r.size * math.log(1.3)
    expected = -0.5 * (r.size * math.log(2 * math.pi) + white @ white) + log_w
    assert bias_process_log_likelihood(t, r, None, groups)(theta) == pytest.approx(expected, rel=1e-12)


def test_the_fitted_state_does_not_matter():
    t, r, x, groups = _data()
    shifted = r + x @ np.array([3.0, -2e-3, 5e3])
    reference = bias_process_log_likelihood(t, r, x, groups)(THETA)
    # the shift is about 20 times r; round-off below 1e-12 relative after projection
    assert bias_process_log_likelihood(t, shifted, x, groups)(THETA) == pytest.approx(reference, rel=1e-10)


def test_gls_step_equals_the_dense_normal_equations():
    t, r, x, groups = _data()
    v, s = _dense(t, groups, THETA), np.linalg.norm(x, axis=0)
    # the columns differ by 1e7: the reference inverts the normal matrix of equilibrated columns (condition below 10)
    covariance = np.linalg.inv((x / s).T @ np.linalg.solve(v, x / s)) / np.outer(s, s)
    expected = covariance @ (x.T @ np.linalg.solve(v, r))
    dx, p = gls_step(t, r, x, groups, THETA)
    sigma = np.sqrt(np.diag(covariance))
    # in units of sigma, so that every element is of order 1; round-off of the dense solves is below 1e-12
    np.testing.assert_allclose(p / np.outer(sigma, sigma), covariance / np.outer(sigma, sigma), rtol=0.0, atol=1e-10)
    np.testing.assert_allclose(dx / sigma, expected / sigma, rtol=0.0, atol=1e-10)


def _long_series(sigma_white, seed=5):
    """Four series of 200 samples at 60 s: sigma_bias 2, tau 600 s, from a dense Cholesky factor."""
    rng = np.random.default_rng(seed)
    t, groups = np.repeat(60.0 * np.arange(200), 4), np.tile(np.arange(4), 200)
    one = np.linalg.cholesky(gauss_markov_covariance(t[::4], None, 600.0))
    bias = 2.0 * (one @ rng.standard_normal((200, 4))).reshape(-1)
    x = np.column_stack([np.ones(t.size), t / t[-1]])
    noise = bias + sigma_white * rng.standard_normal(t.size)
    return t, noise - x @ np.linalg.lstsq(x, noise, rcond=None)[0], x, groups


def test_pure_bias_gives_a_correlation_time_for_the_batch_estimators():
    fit = fit_bias_process(*_long_series(0.0))
    assert fit.bias.converged and not fit.white_part_present
    assert fit.correlation_time_s == fit.bias.estimate["tau_s"]
    for name, truth in (("sigma_bias", 2.0), ("tau_s", 600.0)):
        sigma = math.sqrt(fit.bias.log_covariance[fit.bias.names.index(name)][fit.bias.names.index(name)])
        assert abs(math.log(fit.bias.estimate[name] / truth)) < 4.0 * sigma  # fixed seed; 4 sigma


def test_white_part_is_found_and_the_existing_setting_is_not_offered():
    t, r, x, groups = _long_series(1.0)
    fit = fit_bias_process(t, r, x, groups)
    assert fit.bias_and_white.converged and fit.white_part_present and fit.correlation_time_s is None
    function = bias_process_log_likelihood(t, r, x, groups)
    profile = profile_likelihood(function, BIAS_PROCESS_PARAMETERS, fit.bias_and_white, "tau_s", points_per_side=4)
    assert profile.label == "identified"
    assert profile.interval_95[0] < 600.0 < profile.interval_95[1]  # fixed seed


def test_objective_works_with_the_noise_mle_for_a_fixed_white_part():
    t, r, x, groups = _long_series(1.0)
    function = bias_process_log_likelihood(t, r, x, groups)
    fixed = fit_noise_mle(lambda theta: function({**theta, "sigma_white": 1.0}), BIAS_PROCESS_PARAMETERS[:2])
    assert fixed.converged
    assert fixed.log_likelihood <= fit_noise_mle(function, BIAS_PROCESS_PARAMETERS).log_likelihood + 1e-6


def test_unusable_input_is_refused():
    t, r, x, groups = _data()
    with pytest.raises(BiasProcessError, match="full column rank"):
        bias_process_log_likelihood(t, r, np.column_stack([x, x[:, 0] * 2.0]), groups)
    with pytest.raises(BiasProcessError, match="full column rank"):
        bias_process_log_likelihood(t, r, np.zeros((t.size, 1)), groups)
    with pytest.raises(BiasProcessError, match="share an epoch"):
        bias_process_log_likelihood(np.zeros(t.size), r, x)
    with pytest.raises(BiasProcessError, match="non-decreasing"):
        bias_process_log_likelihood(t[::-1], r, x)
    with pytest.raises(BiasProcessError, match="n times"):
        bias_process_log_likelihood(t[:-1], r, x)
    with pytest.raises(BiasProcessError, match="n times"):
        bias_process_log_likelihood(t[:3], r[:3], x[:3])
    bad = r.copy()
    bad[3] = np.nan
    with pytest.raises(BiasProcessError, match="finite"):
        bias_process_log_likelihood(t, bad, x, groups)
    function = bias_process_log_likelihood(t, r, x, groups)
    for theta in ({"sigma_bias": 1.0}, {**THETA, "other": 1.0}, {**THETA, "tau_s": 0.0}, {**THETA, "sigma_white": -1.0},
                  {**THETA, "sigma_bias": math.inf}):
        with pytest.raises(BiasProcessError):
            function(theta)
