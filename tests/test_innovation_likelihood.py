"""L0 tests of the innovation (prediction-error) log-likelihood.

Oracle: on a linear-Gaussian model the Kalman filter's innovation log-likelihood equals the log density of
the stacked measurement vector under its exact joint Gaussian law (Schweppe 1965). The joint law is built
here from the model by the covariance recursion, independently of the filter, and evaluated with
``scipy.stats.multivariate_normal``.
"""
from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest
from scipy.stats import multivariate_normal

from lunar_od.ekf import LunarEKFResult, ekf_predict, ekf_update
from lunar_od.filters import LunarUKFResult, UKFPerformanceDiagnostics
from lunar_od.innovation_likelihood import (
    InnovationCovarianceError,
    ekf_innovation_log_likelihood,
    gaussian_innovation_log_density,
    innovation_log_likelihood,
    ukf_innovation_log_likelihood,
)
from tests.test_ekf_smoother import _linear_case

# Relative tolerance of the filter-against-stacked-density comparisons: both are float64 evaluations of
# the same number through different factorizations (sequential 2x2 Cholesky factors against one 24x24
# factor); the stacked covariance has condition number below 1e7 here, so 1e-10 leaves a margin of
# about 1e3 over the expected round-off (cond * eps ~ 1e-9 absolute on a magnitude ~1e2).
REL_TOL = 1e-10


def _stacked_measurement_law(phi, h, r, q, x0, p0, n_steps):
    """Mean and covariance of (z_0, ..., z_{N-1}) for x_0 ~ N(x0, p0), x_k = phi x_{k-1} + w_k."""
    nz = h.shape[0]
    means, cov_blocks = [x0.copy()], {(0, 0): p0.copy()}
    for k in range(1, n_steps):
        means.append(phi @ means[-1])
        for j in range(k):
            cov_blocks[(k, j)] = phi @ cov_blocks[(k - 1, j)]
        cov_blocks[(k, k)] = phi @ cov_blocks[(k - 1, k - 1)] @ phi.T + q
    mean = np.concatenate([h @ m for m in means])
    cov = np.zeros((n_steps * nz, n_steps * nz))
    for k in range(n_steps):
        for j in range(k + 1):
            block = h @ cov_blocks[(k, j)] @ h.T
            cov[k * nz:(k + 1) * nz, j * nz:(j + 1) * nz] = block
            cov[j * nz:(j + 1) * nz, k * nz:(k + 1) * nz] = block.T
        cov[k * nz:(k + 1) * nz, k * nz:(k + 1) * nz] += r
    assert np.linalg.cond(cov) < 1e7  # premise of REL_TOL
    return mean, cov


def _linear_ekf_result(phi, h, r, q, x0, p0, z, nis_gate=None):
    """Run the EKF update on the linear model (exact Kalman filter) and pack a LunarEKFResult."""
    x, p = x0.copy(), p0.copy()
    rows = {key: [] for key in ("x", "p", "xp", "pp", "phi", "nu", "s", "zp", "nis", "acc")}
    for k in range(z.shape[0]):
        step_phi = np.eye(x0.size) if k == 0 else phi
        x_pred, p_pred = ekf_predict(p, step_phi @ x, step_phi, None if k == 0 else q)
        x, p, diag = ekf_update(x_pred, p_pred, z[k], h @ x_pred, h, r, nis_gate=nis_gate)
        for key, value in zip(rows, (x, p, x_pred, p_pred, step_phi, diag.innovation,
                                     diag.innovation_covariance, diag.predicted_measurement,
                                     diag.normalized_innovation_squared, diag.accepted)):
            rows[key].append(value)
    arr = {key: np.asarray(value) for key, value in rows.items()}
    return LunarEKFResult(
        t_update_s=np.arange(z.shape[0], dtype=float), obs_indices=np.arange(z.shape[0]),
        state_estimates=arr["x"], covariances=arr["p"], predicted_states=arr["xp"],
        predicted_covariances=arr["pp"], transition_matrices=arr["phi"], innovations=arr["nu"],
        innovation_covariances=arr["s"], predicted_measurements=arr["zp"],
        normalized_innovation_squared=arr["nis"], accepted_updates=arr["acc"].astype(bool),
        final_state=x, final_covariance=p, elapsed_s=0.0,
    )


@pytest.mark.parametrize(("seed", "q_scale"), [(11, 0.0), (12, 1e-4), (13, 1e-2)])
def test_kalman_innovation_likelihood_equals_stacked_gaussian_density(seed, q_scale):
    phi, h, r, q, x0, p0, z = _linear_case(seed, q_scale=q_scale)
    result = ekf_innovation_log_likelihood(_linear_ekf_result(phi, h, r, q, x0, p0, z))
    mean, cov = _stacked_measurement_law(phi, h, r, q, x0, p0, z.shape[0])
    expected = multivariate_normal(mean=mean, cov=cov).logpdf(z.reshape(-1))
    assert result.log_likelihood == pytest.approx(expected, rel=REL_TOL)
    assert result.n_updates_used == z.shape[0]
    assert result.n_components_used == z.size
    assert result.exact_gaussian


def test_single_density_matches_scipy_for_a_correlated_covariance():
    s = np.array([[4.0, 1.2, 0.3], [1.2, 9.0, -0.8], [0.3, -0.8, 2.5]])
    nu = np.array([1.5, -2.0, 0.7])
    expected = multivariate_normal(mean=np.zeros(3), cov=s).logpdf(nu)
    # 1e-13 relative: one 3x3 Cholesky against scipy's eigendecomposition, both float64 (~10 eps).
    assert gaussian_innovation_log_density(nu, s) == pytest.approx(expected, rel=1e-13, abs=0.0)


def test_partially_accepted_update_uses_the_marginal_of_the_accepted_components():
    nu = np.array([[1.0, -0.5, 2.0], [0.3, 0.1, -0.2]])
    s0 = np.array([[2.0, 0.4, 0.1], [0.4, 3.0, 0.5], [0.1, 0.5, 1.5]])
    s = np.stack([s0, 2.0 * s0])
    mask = np.array([[True, False, True], [False, False, False]])
    result = innovation_log_likelihood(nu, s, mask)
    marginal = multivariate_normal(mean=np.zeros(2), cov=s0[np.ix_([0, 2], [0, 2])]).logpdf(nu[0, [0, 2]])
    assert result.log_likelihood == pytest.approx(marginal, rel=1e-13, abs=0.0)  # same 2x2 evaluation, ~10 eps
    assert result.n_updates_used == 1 and result.n_components_used == 2
    assert np.isnan(result.per_update[1])


def _simulate(phi, h, r, q, x0, p0, n_steps, seed):
    """Measurements drawn from the model itself, so the filter's NIS follows chi-square(2)."""
    rng = np.random.default_rng(seed)
    x = rng.multivariate_normal(x0, p0)
    z = []
    for k in range(n_steps):
        if k:
            x = phi @ x + rng.multivariate_normal(np.zeros(x0.size), q)
        z.append(h @ x + rng.multivariate_normal(np.zeros(h.shape[0]), r))
    return np.asarray(z)


def test_rejected_ekf_updates_are_excluded_from_the_sum():
    phi, h, r, q, x0, p0, _ = _linear_case(14, q_scale=1e-4)
    z = _simulate(phi, h, r, q, x0, p0, 12, seed=14)
    z[5] += 1e4  # gross outlier: NIS ~ 1e7
    # Gate 50 on chi-square(2): exceeded with probability exp(-25) ~ 1e-11 by a consistent update.
    ekf_result = _linear_ekf_result(phi, h, r, q, x0, p0, z, nis_gate=50.0)
    assert not ekf_result.accepted_updates[5] and ekf_result.accepted_updates.sum() == z.shape[0] - 1
    result = ekf_innovation_log_likelihood(ekf_result)
    assert np.isnan(result.per_update[5])
    kept = np.delete(np.arange(z.shape[0]), 5)
    assert result.log_likelihood == math.fsum(result.per_update[kept])  # same compensated sum, bitwise
    assert result.n_updates_used == z.shape[0] - 1


def test_non_positive_definite_or_non_finite_covariance_fails_closed():
    with pytest.raises(InnovationCovarianceError, match="positive definite"):
        gaussian_innovation_log_density([1.0, 1.0], [[1.0, 2.0], [2.0, 1.0]])
    with pytest.raises(InnovationCovarianceError, match="not finite"):
        gaussian_innovation_log_density([np.nan], [[1.0]])
    with pytest.raises(InnovationCovarianceError, match="symmetric"):
        gaussian_innovation_log_density([1.0, 0.0], [[1.0, 0.5], [0.0, 1.0]])
    with pytest.raises(InnovationCovarianceError, match="shape"):
        gaussian_innovation_log_density([1.0, 0.0], [[1.0]])
    with pytest.raises(ValueError, match="expected innovations"):
        innovation_log_likelihood(np.zeros((2, 2)), np.zeros((2, 2)), np.ones((2, 2), dtype=bool))


def _ukf_result(noise_scales, robust_weights):
    n = len(noise_scales)
    s = np.repeat(np.eye(2)[None], n, axis=0)
    zeros = np.zeros((n, 2))
    perf = UKFPerformanceDiagnostics(0.0, 0, 0, 0, 0, 0, 0)
    return LunarUKFResult(
        t_update_s=np.arange(n, dtype=float), obs_indices=np.arange(n), state_estimates=zeros,
        covariances=s, innovations=np.ones((n, 2)), innovation_covariances=s, predicted_measurements=zeros,
        normalized_innovation_squared=np.full(n, 2.0), measurement_noise_scales=np.asarray(noise_scales),
        robust_component_weights=np.asarray(robust_weights), process_noise_scales=np.ones(n),
        accepted_updates=np.ones(n, dtype=bool), accepted_components=np.ones((n, 2), dtype=bool),
        final_state=np.zeros(2), final_covariance=np.eye(2), performance=perf,
    )


def test_ukf_wrapper_flags_data_dependent_covariance_inflation():
    plain = ukf_innovation_log_likelihood(_ukf_result([1.0, 1.0], np.ones((2, 2))))
    assert plain.exact_gaussian
    # each update: -1/2 (2 log 2 pi + 0 + 2)
    assert plain.log_likelihood == pytest.approx(2 * -0.5 * (2 * np.log(2 * np.pi) + 2.0), rel=1e-15, abs=0.0)
    assert not ukf_innovation_log_likelihood(_ukf_result([1.0, 1.7], np.ones((2, 2)))).exact_gaussian
    assert not ukf_innovation_log_likelihood(_ukf_result([1.0, 1.0], [[1.0, 1.0], [0.4, 1.0]])).exact_gaussian


def test_ukf_inflation_on_an_unused_update_keeps_the_sum_exact():
    base = _ukf_result([1.0, 3.0], np.ones((2, 2)))
    mask = np.array([[True, True], [False, False]])
    result = ukf_innovation_log_likelihood(dataclasses.replace(base, accepted_components=mask))
    assert result.exact_gaussian and result.n_updates_used == 1
