"""L0 and L4 tests of ``lunar_od.noise_marginal``.

Scalar local-level model x_t = x_(t-1) + w_t, z_t = x_t + v_t, w ~ N(0, q), v ~ N(0, R), x_0 ~ N(0, P0).
Oracles:

* The marginal posterior moments of x_n: direct numerical integration of the joint density of (z, x_n) over
  x_n and log q. The joint density comes from the stacked covariance min(s, t) q + P0 + R I, without a Kalman
  filter, and the quadrature nodes differ from the grid of the module.
* A constant likelihood: under ``uniform_sqrt`` the variable sqrt(q) is uniform, under ``log_uniform`` log q is.
* E[e' P^-1 e] = n when q is drawn from the prior: conditional on the data the mixture covariance is
  E[e e' | z], so the expectation is trace(I) exactly, also for a mixture that is not Gaussian.
"""
from __future__ import annotations

import math

import numpy as np
import pytest
from scipy.stats import multivariate_normal

from lunar_od.noise_marginal import NoiseMarginalError, marginal_state, noise_posterior

R, P0 = 1.0, 4.0


def _kalman_final(z, q):
    """(log-likelihood, final mean, final variance) for data ``z`` of shape (..., n) and PSD array ``q``."""
    x, p, ll = 0.0, P0, 0.0
    for t in range(z.shape[-1]):
        p = p + q
        s = p + R
        nu = z[..., t] - x
        ll = ll - 0.5 * (np.log(2.0 * math.pi * s) + nu**2 / s)
        x, p = x + p / s * nu, p * R / s
    return ll, x, p


def test_single_solution_is_returned_unchanged():
    x = np.array([1.0, -2.0, 3.0])
    a = np.array([[2.0, 0.3, 0.1], [0.3, 1.0, 0.2], [0.1, 0.2, 0.5]])
    mean, cov = marginal_state([1.0], x[None], a[None])
    assert np.array_equal(mean, x) and np.array_equal(cov, a)


def test_mixture_moments_match_direct_integration_over_state_and_log_q():
    rng = np.random.default_rng(41)
    n = 12
    z = np.cumsum(rng.normal(0.0, math.sqrt(0.3), n)) + math.sqrt(P0) * rng.normal() + rng.normal(0.0, 1.0, n)
    # Both integrals run over log q in [log 1e-22, log 1e8]. The neglected tails are below 1e-10 relative:
    # the density falls like sqrt(q) at the lower end and like q^(1/2 - 12/2) at the upper end.
    lo, hi = math.log(1e-22), math.log(1e8)
    grid = np.exp(np.linspace(lo, hi, 1401))
    ll, x, p = _kalman_final(z[None], grid)
    post = noise_posterior(grid, ll)
    mean, cov = marginal_state(post.weights, x[:, None], p[:, None, None])

    nodes, w = np.polynomial.legendre.leggauss(20)
    edges = np.linspace(lo, hi, 61)
    half = 0.5 * np.diff(edges)
    u = (0.5 * (edges[1:] + edges[:-1])[:, None] + half[:, None] * nodes).ravel()
    wu = (half[:, None] * w).ravel()
    xs = np.linspace(-15.0, 15.0, 3001)  # trapezoid in x: exponentially accurate, density < 1e-30 at the ends
    steps = np.minimum.outer(np.arange(1, n + 1), np.arange(1, n + 1)).astype(float)
    moments = np.zeros(3)
    for uj, wj in zip(u, wu):
        c = np.zeros((n + 1, n + 1))
        c[:n, :n] = steps * math.exp(uj) + P0 + R * np.eye(n)
        c[n, :n] = c[:n, n] = steps[n - 1] * math.exp(uj) + P0
        c[n, n] = n * math.exp(uj) + P0
        gain = np.linalg.solve(c[:n, :n], c[:n, n])
        density = math.exp(multivariate_normal.logpdf(z, np.zeros(n), c[:n, :n]) + 0.5 * uj)
        fx = np.exp(-0.5 * (xs - gain @ z) ** 2 / (c[n, n] - gain @ c[:n, n]))
        fx *= density * wj / math.sqrt(c[n, n] - gain @ c[:n, n])
        moments += [fx.sum(), fx @ xs, fx @ xs**2]
    m1, m2 = moments[1] / moments[0], moments[2] / moments[0]
    # 1e-8 relative (predeclared): above the neglected tails and the quadrature error of both sides
    assert mean[0] == pytest.approx(m1, rel=1e-8)
    assert cov[0, 0] == pytest.approx(m2 - m1**2, rel=1e-8)


@pytest.mark.parametrize("prior", ["uniform_sqrt", "log_uniform"])
def test_credible_interval_of_a_flat_likelihood_has_the_closed_form(prior):
    a, b = 1e-4, 1e2
    post = noise_posterior(np.geomspace(a, b, 4001), np.full(4001, -123.0), prior=prior)
    if prior == "uniform_sqrt":
        exact = [(math.sqrt(a) + f * (math.sqrt(b) - math.sqrt(a))) ** 2 for f in (0.025, 0.975)]
    else:
        exact = [a * (b / a) ** f for f in (0.025, 0.975)]
    # 1e-5: trapezoid and linear interpolation errors are O(h^2) with h = log(b/a) / 4000 = 3.5e-3
    assert post.credible_interval_95 == pytest.approx(exact, rel=1e-5)
    assert np.sum(post.weights) == pytest.approx(1.0, abs=1e-12)  # round-off of 4001 normalised weights


def test_weights_ignore_a_constant_shift_of_the_log_likelihood():
    grid = np.geomspace(1e-3, 1e1, 9)
    ll = -0.5 * (np.log(grid) + 2.0) ** 2
    # integer shift far above exp's range; 1e-10: round-off of 1e5 in float64 (1.5e-11) through exp
    assert noise_posterior(grid, ll - 1e5).weights == pytest.approx(noise_posterior(grid, ll).weights, rel=1e-10, abs=0.0)


@pytest.mark.statistical
def test_mean_nees_equals_the_dimension_when_q_comes_from_the_prior():
    rng = np.random.default_rng(42)
    trials, n = 20000, 10
    lo, hi = 1e-6, 4.0
    q_true = rng.uniform(math.sqrt(lo), math.sqrt(hi), trials) ** 2
    x = math.sqrt(P0) * rng.normal(size=trials)[:, None] + np.cumsum(
        np.sqrt(q_true)[:, None] * rng.normal(size=(trials, n)), axis=1)
    z = x + rng.normal(0.0, math.sqrt(R), (trials, n))
    grid = np.geomspace(lo, hi, 121)
    ll, mean, var = _kalman_final(z[:, None, :], grid)
    nees, nees_point = np.zeros(trials), np.zeros(trials)
    for i in range(trials):
        m, c = marginal_state(noise_posterior(grid, ll[i]).weights, mean[i][:, None], var[:, None, None])
        nees[i] = (m[0] - x[i, -1]) ** 2 / c[0, 0]
        j = int(np.argmax(ll[i]))
        nees_point[i] = (mean[i, j] - x[i, -1]) ** 2 / var[j]
    z99 = 2.5758293035489004  # two-sided 99 % standard normal quantile
    assert abs(nees.mean() - 1.0) < z99 * nees.std(ddof=1) / math.sqrt(trials)
    # power: the same data reject the point estimate that the mixture replaces
    assert nees_point.mean() - 1.0 > z99 * nees_point.std(ddof=1) / math.sqrt(trials)


@pytest.mark.contract_negative
def test_invalid_input_fails_closed():
    ok = np.array([1.0, 2.0, 3.0])
    for grid, ll in (([1.0], [0.0]), ([1.0, 3.0, 2.0], ok), ([0.0, 1.0, 2.0], ok), ([1.0, 2.0, np.inf], ok),
                     (ok, [0.0, np.nan, 0.0]), (ok, [0.0, 1.0])):
        with pytest.raises(NoiseMarginalError):
            noise_posterior(grid, ll)
    with pytest.raises(NoiseMarginalError, match="prior"):
        noise_posterior(ok, ok, prior="jeffreys")
    w, x, p = np.array([0.5, 0.5]), np.zeros((2, 2)), np.array([np.eye(2)] * 2)
    marginal_state(w, x, p)
    indefinite, skew, nan = p.copy(), p.copy(), x.copy()
    indefinite[1, 1, 1] = -1.0
    skew[0, 0, 1] = 0.5
    nan[0, 0] = np.nan
    for args in ((w, x, indefinite), (w, x, skew), (w, nan, p), ([0.5, 0.6], x, p), ([1.5, -0.5], x, p),
                 (w, x[:1], p), (w, x, p[:, :1])):
        with pytest.raises(NoiseMarginalError):
            marginal_state(*args)
