"""L0 tests of ``lunar_od.noise_mle``.

Model: the scalar local-level model x_t = x_(t-1) + w_t, z_t = x_t + v_t, w ~ N(0, q), v ~ N(0, r),
x_0 ~ N(m0, p0). Oracles:

* EM (Shumway & Stoffer 1982, Section 3; Kalman filter + RTS smoother) maximises the same likelihood by a
  different algorithm; its fixed point must equal the L-BFGS-B MLE. The lag-one smoothed covariance is
  P_(t,t-1|n) = P_(t|n) J_(t-1), J_(t-1) = P_(t-1|t-1) / P_(t|t-1): it follows from the RTS backward
  conditional x_(t-1) | x_t, Y_(t-1) ~ N(x_(t-1|t-1) + J_(t-1)(x_t - x_(t|t-1)), .).
* Global scale c of (p0, q, r): the innovations do not depend on c and S_t = c S0_t, so
  l(c) = const - (M log c + T / c) / 2 with T = sum nu^2 / S0: c_hat = T / M exactly and
  d^2 l / d(log c)^2 = -M / 2 at c_hat, so sigma(log c_hat) = sqrt(2 / M).
* The lunar adapter equals a direct ``run_lunar_ukf`` + ``ukf_innovation_log_likelihood`` call bit for bit.
"""
from __future__ import annotations

import dataclasses
import math

import numpy as np
import pytest

from lunar_od.dmc import DMCOptions
from lunar_od.filters import run_lunar_ukf
from lunar_od.innovation_likelihood import innovation_log_likelihood, ukf_innovation_log_likelihood
from lunar_od.noise_mle import (
    NoiseLikelihoodError,
    NoiseParameter,
    _ukf_noise_arguments,
    fit_noise_mle,
    lunar_ukf_log_likelihood,
    profile_likelihood,
)
from tests.test_ekf_smoother import MU_MOON, _add_noise, _arc, _earth, _sun

M0, P0 = 0.0, 10.0
FTOL = 1e-12  # the error bounds of the oracle comparisons below assume this stopping tolerance


def _local_level_data(n, q, r, seed):
    rng = np.random.default_rng(seed)
    x = M0 + math.sqrt(P0) * rng.normal() + np.cumsum(rng.normal(0.0, math.sqrt(q), n))
    return x + rng.normal(0.0, math.sqrt(r), n)


def _kalman(z, q, r, p0=P0):
    """Scalar Kalman filter: (innovations, S, filtered x, filtered P, predicted P)."""
    x, p = M0, p0
    out = np.zeros((5, z.size))
    for t, zt in enumerate(z):
        pp = p + q
        s = pp + r
        nu = zt - x
        k = pp / s
        x, p = x + k * nu, (1.0 - k) * pp
        out[:, t] = nu, s, x, p, pp
    return out


def _local_level_log_likelihood(z, q, r, p0=P0):
    nu, s = _kalman(z, q, r, p0)[:2]
    return innovation_log_likelihood(nu[:, None], s[:, None, None], np.ones((z.size, 1), bool)).log_likelihood


def _em(z, q, r, iterations=20000):
    """Shumway-Stoffer EM for (q, r) with (m0, p0) fixed."""
    n = z.size
    for _ in range(iterations):
        _, _, xf, pf, pp = _kalman(z, q, r)
        xs, ps = xf.copy(), pf.copy()
        for t in range(n - 2, -1, -1):  # RTS backward pass over t = 1..n (array index 0..n-1)
            j = pf[t] / pp[t + 1]
            xs[t] = xf[t] + j * (xs[t + 1] - xf[t])
            ps[t] = pf[t] + j * j * (ps[t + 1] - pp[t + 1])
        j0 = P0 / pp[0]  # smoothed x_0 from the prior
        x0s, p0s = M0 + j0 * (xs[0] - M0), P0 + j0 * j0 * (ps[0] - pp[0])
        xprev, pprev = np.concatenate([[x0s], xs[:-1]]), np.concatenate([[p0s], ps[:-1]])
        jprev = np.concatenate([[j0], pf[:-1] / pp[1:]])
        lag = ps * jprev
        q_new = float(np.mean((xs - xprev) ** 2 + ps + pprev - 2.0 * lag))
        r_new = float(np.mean((z - xs) ** 2 + ps))
        if abs(q_new - q) <= 1e-14 * q and abs(r_new - r) <= 1e-14 * r:
            return q_new, r_new
        q, r = q_new, r_new
    return q, r


Q_R = (NoiseParameter("q", 1.0, 1e-6, 1e3), NoiseParameter("r", 1.0, 1e-6, 1e3))


@pytest.fixture(scope="module")
def local_level():
    z = _local_level_data(400, 0.5, 2.0, seed=31)
    fn = lambda th: _local_level_log_likelihood(z, th["q"], th["r"])  # noqa: E731
    return z, fn, fit_noise_mle(fn, Q_R, ftol=FTOL)


def test_mle_equals_the_em_fixed_point(local_level):
    z, fn, fit = local_level
    q_em, r_em = _em(z, 1.0, 1.0)
    assert fit.converged and not any(fit.at_bound.values())
    # 1e-5 relative: L-BFGS-B stops at ftol 1e-12 on l ~ 1e3, i.e. |du| ~ sqrt(2e-9 / I) ~ 1e-5 for
    # I ~ 30 (observed information in log space); EM is run to 1e-14 relative change.
    assert fit.estimate["q"] == pytest.approx(q_em, rel=1e-5)
    assert fit.estimate["r"] == pytest.approx(r_em, rel=1e-5)
    assert fit.log_likelihood == pytest.approx(fn({"q": q_em, "r": r_em}), abs=1e-8)


def test_global_scale_has_the_closed_form_mle_and_information():
    z = _local_level_data(250, 0.3, 1.5, seed=32)
    nu, s = _kalman(z, 0.3, 1.5)[:2]
    t_sum, m = float(np.sum(nu**2 / s)), z.size
    fn = lambda th: _local_level_log_likelihood(z, th["c"] * 0.3, th["c"] * 1.5, th["c"] * P0)  # noqa: E731
    fit = fit_noise_mle(fn, [NoiseParameter("c", 1.0, 1e-3, 1e3)], ftol=FTOL)
    # 1e-6: optimiser stopping (see above, I = M/2 = 125); 1e-5: O(h^2) FD Hessian truncation with h = 1e-3
    assert fit.estimate["c"] == pytest.approx(t_sum / m, rel=1e-6)
    assert math.sqrt(fit.log_covariance[0, 0]) == pytest.approx(math.sqrt(2.0 / m), rel=1e-5)
    lo, hi = fit.wald_interval_95["c"]
    assert lo == pytest.approx(t_sum / m * math.exp(-1.959963984540054 * math.sqrt(2.0 / m)), rel=1e-5)
    assert hi == pytest.approx(t_sum / m * math.exp(1.959963984540054 * math.sqrt(2.0 / m)), rel=1e-5)


def test_profile_of_the_scale_matches_the_closed_form_interval():
    z = _local_level_data(250, 0.3, 1.5, seed=32)
    nu, s = _kalman(z, 0.3, 1.5)[:2]
    t_sum, m = float(np.sum(nu**2 / s)), z.size
    fn = lambda th: _local_level_log_likelihood(z, th["c"] * 0.3, th["c"] * 1.5, th["c"] * P0)  # noqa: E731
    params = [NoiseParameter("c", 1.0, 1e-3, 1e3)]
    prof = profile_likelihood(fn, params, fit_noise_mle(fn, params, ftol=FTOL), "c", span_log=0.5, points_per_side=100)
    assert prof.label == "identified"
    # exact crossing: (M/2) (log c + c_hat/c) - (M/2)(log c_hat + 1) = 1.9207. Linear interpolation of the
    # near-quadratic drop over a grid step h = 0.005 in log c errs by about h^2 / (8 delta) = 1.3e-5 at the
    # crossing distance delta ~ 0.24; 5e-5 relative covers it with the optimiser error in c_hat.
    c_hat = t_sum / m
    from scipy.optimize import brentq
    g = lambda c: 0.5 * m * (math.log(c / c_hat) + c_hat / c - 1.0) - 1.920729410347062  # noqa: E731
    assert prof.interval_95[0] == pytest.approx(brentq(g, c_hat * 0.5, c_hat), rel=5e-5)
    assert prof.interval_95[1] == pytest.approx(brentq(g, c_hat, c_hat * 2.0), rel=5e-5)


def test_identifiability_labels(local_level):
    z, fn, fit = local_level
    for name in ("q", "r"):
        # +/- 1 in log covers the 95 % crossings (Wald sigma: log q 0.24, log r 0.10, so the crossings sit
        # near 0.5 and 0.2); 2 points per side decide a label; the interval is tested on the scale case
        assert profile_likelihood(fn, Q_R, fit, name, span_log=1.0, points_per_side=2).label == "identified"
    params = (*Q_R, NoiseParameter("ignored", 1.0, 1e-3, 1e3))
    fn3 = lambda th: fn({"q": th["q"], "r": th["r"]})  # noqa: E731
    fit3 = fit_noise_mle(fn3, params)
    assert profile_likelihood(fn3, params, fit3, "ignored", points_per_side=2).label == "flat"
    # q truly 0 on a short record: the profile falls only towards large q (one-sided information)
    z0 = _local_level_data(40, 0.0, 1.0, seed=33)
    fn0 = lambda th: _local_level_log_likelihood(z0, th["q"], th["r"])  # noqa: E731
    params0 = (NoiseParameter("q", 1e-2, 1e-8, 1e2), NoiseParameter("r", 1.0, 1e-3, 1e3))
    fit0 = fit_noise_mle(fn0, params0)
    assert fit0.at_bound["q"]  # q_hat at its lower bound: no Wald interval
    assert fit0.wald_interval_95["q"] is None
    prof = profile_likelihood(fn0, params0, fit0, "q", span_log=25.0, points_per_side=8)
    assert prof.label == "practically_nonidentifiable"
    assert prof.interval_95[0] is None and prof.interval_95[1] is not None


def test_invalid_input_fails_closed():
    with pytest.raises(NoiseLikelihoodError):
        NoiseParameter("q", 1.0, 0.0, 2.0)
    with pytest.raises(NoiseLikelihoodError):
        NoiseParameter("q", 3.0, 1.0, 2.0)
    with pytest.raises(NoiseLikelihoodError, match="unique"):
        fit_noise_mle(lambda th: 0.0, [NoiseParameter("q", 1, 0.1, 2), NoiseParameter("q", 1, 0.1, 2)])
    with pytest.raises(NoiseLikelihoodError, match="not finite"):
        fit_noise_mle(lambda th: float("nan"), [NoiseParameter("q", 1.0, 0.1, 2.0)])
    with pytest.raises(NoiseLikelihoodError, match="unknown"):
        _ukf_noise_arguments({"q_typo": 1.0}, None, {})
    with pytest.raises(NoiseLikelihoodError, match="base DMCOptions"):
        _ukf_noise_arguments({"dmc_tau_s": 600.0}, None, {})
    with pytest.raises(NoiseLikelihoodError, match="ten positional"):
        lunar_ukf_log_likelihood([1, 2, 3])


def test_noise_arguments_map_to_the_filter_inputs():
    _, _, _, geo, _ = _arc("position")
    base_dmc = DMCOptions(sigma_mps2=1e-8, tau_s=900.0)
    theta = {"r_scale": 4.0, "snc_psd_m2_s3": 1e-12, "dmc_sigma_mps2": 3e-9, "dmc_tau_s": 600.0}
    geo2, kw = _ukf_noise_arguments(theta, geo, {"dmc": base_dmc, "rtol": 1e-12})
    for old, new in zip(geo.stations, geo2.stations):
        assert new.sigma_range_m == 2.0 * old.sigma_range_m and new.sigma_angle_rad == 2.0 * old.sigma_angle_rad
    assert kw == {"dmc": DMCOptions(sigma_mps2=3e-9, tau_s=600.0), "rtol": 1e-12, "process_noise": 1e-12,
                  "process_noise_model": "continuous_white_acceleration"}


def test_lunar_adapter_equals_a_direct_filter_run():
    x0, t, _, geo, clean = _arc("position")
    obs = _add_noise(clean, "position", np.random.default_rng(34))
    p0 = np.diag([200.0**2] * 3 + [0.2**2] * 3)
    args = (t, obs, x0, p0, geo, MU_MOON, 0.0, 0.0, _earth, _sun)
    fn = lunar_ukf_log_likelihood(args, {"rtol": 1e-12, "atol": 1e-13})
    theta = {"r_scale": 2.0, "snc_psd_m2_s3": 1e-10}
    stations = tuple(dataclasses.replace(s, sigma_range_m=s.sigma_range_m * math.sqrt(2.0),
                                         sigma_angle_rad=s.sigma_angle_rad * math.sqrt(2.0)) for s in geo.stations)
    direct = run_lunar_ukf(t, obs, x0, p0, dataclasses.replace(geo, stations=stations), MU_MOON, 0.0, 0.0,
                           _earth, _sun, process_noise=1e-10, process_noise_model="continuous_white_acceleration",
                           rtol=1e-12, atol=1e-13)
    assert fn(theta) == ukf_innovation_log_likelihood(direct).log_likelihood
