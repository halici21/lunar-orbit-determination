"""WP4.4 (EST-10...14): SR-UKF robustness acceptance tests of the V&V programme.

The four tests named in ``docs/assurance/vv-program.md`` (F4, WP4.4) plus the EST-10
downdate-failure fallback.  WP4.4a and WP4.4b already closed EST-11/12/13 and the owner
kept the per-step discrete process noise as the default (EST-14, assumptions-and-limits
item 13); the dt-dependent SNC model is the opt-in ``continuous_white_acceleration``.

Oracles
-------
* identity process: the exact input covariance (an identity map changes nothing);
* angle update: the Joseph-form Kalman update, which is exact for a linear-Gaussian
  measurement (Bucy & Joseph 1968; Tapley, Schutz & Born 2004, sec. 4.7.1);
* regularisation: information addition of independent Gaussian priors;
* SNC: the double-integrator transition, under which the discrete white-acceleration
  process noise composes exactly, Q(t1+t2) = Phi(t2) Q(t1) Phi(t2)^T + Q(t2)
  (Tapley, Schutz & Born 2004, sec. 4.9).
"""
from __future__ import annotations

import dataclasses
import logging

import numpy as np
import pytest

import lunar_od.filters as F
from lunar_od.filters import SquareRootUKFState, UKFState, UnscentedTransformConfig
from lunar_od.scenario_config import ScenarioConfig

# Lunar-orbit-sized state (m, m/s) and one 1 microrad^2 angle-bias state (rad).
X7 = np.array([1837.4e3, 30e3, -20e3, -15.0, 1633.0, 4.0, 0.0])
P7 = np.diag([100.0**2] * 3 + [0.1**2] * 3 + [1e-12])
ALPHAS = [1e-3, 0.35, 1.0]  # library default until 2026-12-10, library and scenario default, unscaled UT


def test_library_and_scenario_share_one_default_alpha():
    """A direct filter call and a scenario must not run different sigma-point spreads.

    Until 2026-12-10 the library default was 1e-3 and overconfident
    (docs/validation/f4-ukf-alpha-default-2026-12-10.md).
    """
    scenario_default = {field.name: field.default for field in dataclasses.fields(ScenarioConfig)}["ukf_alpha"]
    assert UnscentedTransformConfig().alpha == scenario_default == 0.35


@pytest.mark.parametrize("alpha", ALPHAS)
def test_ukf_identity_process_preserves_P(alpha):
    """An identity process with no Q must return P unchanged, in both covariance forms."""
    cfg = UnscentedTransformConfig(alpha=alpha)
    sqrt_state = SquareRootUKFState(X7.copy(), np.linalg.cholesky(P7))
    predicted, _, _, _ = F.square_root_ukf_predict(sqrt_state, lambda x: x, config=cfg)
    standard, _, _, _ = F.ukf_predict(UKFState(X7.copy(), P7.copy()), lambda x: x, config=cfg)
    for result in (predicted, standard):
        # 1e-9: the WP4.4 acceptance tolerance, applied unit-free to D^-1 (P - P0) D^-1
        # with D = sqrt(diag P0), so a 1e-12 rad^2 angle variance and a 1e4 m^2
        # position variance are held to the same relative standard.
        np.testing.assert_allclose(_normalized(result.p - P7, P7), 0.0, rtol=0.0, atol=1e-9)
        np.testing.assert_allclose((result.x - X7) / np.sqrt(np.diag(P7)), 0.0, rtol=0.0, atol=1e-9)


def _normalized(delta, reference):
    d = np.sqrt(np.diag(reference))
    return delta / d[:, None] / d[None, :]


def _joseph(p, h, r):
    s = h @ p @ h.T + r
    k = np.linalg.solve(s.T, (p @ h.T).T).T
    i_kh = np.eye(p.shape[0]) - k @ h
    return i_kh @ p @ i_kh.T + k @ r @ k.T


@pytest.mark.parametrize("alpha", ALPHAS)
def test_angle_update_sqrt_vs_joseph(alpha):
    """A linearised az/el-like angle update (1 microrad noise, ~55 microrad prior
    spread) through the square-root update equals the Joseph form."""
    cfg = UnscentedTransformConfig(alpha=alpha)
    rho = 1.8e6                                     # m, range to the spacecraft
    h = np.zeros((2, 6))
    h[0, 1] = 1.0 / rho                             # rad per metre across the line of sight
    h[1, 2] = 1.0 / rho
    r = np.diag([1e-12, 2e-12])                     # rad^2
    x = X7[:6]
    p = P7[:6, :6]
    predicted = SquareRootUKFState(x.copy(), np.linalg.cholesky(p))
    points, wm, wc = F._sigma_points_from_sqrt(predicted.x, predicted.sqrt_p, cfg)
    z = h @ x + np.array([3e-6, -2e-6])
    updated, diag = F.square_root_ukf_update(predicted, points, wm, wc, z, lambda s: h @ s, r, config=cfg)
    assert diag.accepted
    joseph = _joseph(p, h, r)
    # Error budget, not a fitted number: a sigma point stores x + spread, so each
    # deviation keeps only ulp(|x|) / spread of relative precision (spread =
    # sqrt(n + lambda) * sigma); the update then cancels the prior angle variance by
    # c = max(P_prior / P_post) along the measured axes.  Safety factor 10.  At the
    # small alpha = 1e-3 this is ~1e-7, at alpha = 0.35 ~1e-10: the cost of a
    # small alpha in covariance digits (WP4.4 alpha justification).
    n = x.size
    spread = np.sqrt(alpha**2 * n) * np.sqrt(np.diag(p)[1:3])
    cancel = np.max(np.diag(p)[1:3] / np.diag(joseph)[1:3])
    budget = 10.0 * np.max(np.spacing(np.abs(x[1:3])) / spread) * cancel
    np.testing.assert_allclose(_normalized(updated.p - joseph, joseph), 0.0, rtol=0.0, atol=budget)
    # The pre-WP4.4a absolute 1e-12 jitter doubled R: a 40 % miss, far above the budget.
    assert budget < 1e-6


def test_regularized_state_keeps_prior_sigma():
    """A regularisation prior is information added ONCE.

    The regularised state is the global range bias (index 6) and every measurement is
    made uninformative (sigma 1e6 m, 1 rad), so after the whole 64-observation arc its
    variance must equal the information sum of the initial prior and the
    regularisation prior.  Applied after every update (pre-WP4.4b) it would shrink
    towards sigma_r^2 / 64.
    """
    import dataclasses

    from tests.test_srif_acceptance_wp4_1 import MU, X_TRUE, _arc, _earth, _sun

    t, obs, geo = _arc("position")
    geo = dataclasses.replace(geo, stations=tuple(
        dataclasses.replace(st, sigma_range_m=1e6, sigma_angle_rad=1.0) for st in geo.stations))
    x0 = np.concatenate([X_TRUE, np.zeros(3)])              # [r, v, range/az/el bias]
    sigma0, sigma_r = 50.0, 20.0                            # m: range-bias prior, regularisation
    p0 = np.diag([1e4] * 3 + [1.0] * 3 + [sigma0**2, 1e-8, 1e-8])
    result = F.run_lunar_ukf(t, obs, x0, p0, geo, MU, 0.0, 0.0, _earth, _sun,
                             bias_mode="global_full", regularization_std_by_state={6: sigma_r},
                             config=UnscentedTransformConfig(alpha=0.35), rtol=1e-12, atol=1e-13)
    assert obs.shape[0] == 64
    expected = 1.0 / (1.0 / sigma0**2 + 1.0 / sigma_r**2)  # 344.8 m^2 (18.6 m)
    # 1e-6 relative: the 64 measurements add 64 / (1e6 m)^2 = 6.4e-11 m^-2 of range
    # information against 2.9e-3 m^-2 of prior, i.e. 2e-8 relative.
    np.testing.assert_allclose(result.final_covariance[6, 6], expected, rtol=1e-6)


def _cv_process(dt):
    def f(x):
        y = x.copy()
        y[:3] = x[:3] + dt * x[3:6]
        return y
    return f


@pytest.mark.parametrize("steps", [[600.0], [60.0] * 10, [17.0, 200.0, 83.0, 300.0]])
def test_snc_q_independent_of_sampling(steps):
    """With the dt-dependent SNC model (continuous white acceleration) the propagated
    covariance over 600 s does not depend on how the interval is split."""
    psd = np.array([1e-12, 4e-12, 9e-12])                  # m^2/s^3
    p0 = np.diag([100.0**2] * 3 + [0.1**2] * 3)
    oracle = F.discretize_white_acceleration_process_noise(psd, 600.0)
    phi = np.eye(6)
    phi[:3, 3:] = 600.0 * np.eye(3)
    expected = phi @ p0 @ phi.T + oracle
    state = SquareRootUKFState(X7[:6].copy(), np.linalg.cholesky(p0))
    for dt in steps:
        q = F._discretize_process_noise(np.asarray(psd), dt, 6, "continuous_white_acceleration")
        state, _, _, _ = F.square_root_ukf_predict(state, _cv_process(dt), process_noise=q,
                                                   config=UnscentedTransformConfig(alpha=0.35))
    # 1e-9 relative: exact composition; only float64 round-off over <= 10 QR steps.
    np.testing.assert_allclose(state.p, expected, rtol=1e-9, atol=1e-12)


def test_discrete_default_q_depends_on_sampling():
    """The owner-kept default (per-step discrete Q, EST-14) adds Q once per step, so a
    ten-step split adds ten times the noise of one step: the documented limitation."""
    q = np.diag([1.0] * 3 + [1e-4] * 3)
    one = F._discretize_process_noise(q, 600.0, 6, "discrete")
    ten = F._discretize_process_noise(q, 60.0, 6, "discrete")
    np.testing.assert_array_equal(one, ten)                # dt is ignored by design


def test_downdate_failure_refactorizes_instead_of_raising(caplog):
    """EST-10: a negative-weight downdate that fails in the QR/Cholesky form is
    recomputed from the explicit weighted covariance, with a warning, not raised."""
    points = np.array([[0.0, 0.0], [1.0, 0.0], [-1.0, 0.0], [0.0, 1.0], [0.0, -1.0]])
    # sum(wc) = -1, so the explicit axis-0 variance is sum(wc x^2) - m^2 = 1 - 1.5^2 < 0
    # while axis 1 keeps exactly 1 and the cross term is 0.
    wc = np.array([-3.0, 0.5, 0.5, 0.5, 0.5])
    mean = np.array([1.5, 0.0])
    with caplog.at_level(logging.WARNING, logger="lunar_od.filters"):
        root = F._unscented_sqrt_covariance(points, mean, wc, additive_covariance=None,
                                            residual_fn=None, jitter=1e-12)
    assert np.all(np.isfinite(root))
    cov = root @ root.T
    assert np.all(np.linalg.eigvalsh(cov) > 0.0)
    # Axis 1 is untouched by the downdate: its exact variance 1.0 survives (round-off).
    np.testing.assert_allclose(cov[1, 1], 1.0, rtol=1e-12)
    assert any("downdate" in rec.getMessage() for rec in caplog.records)


def test_downdate_fallback_keeps_a_valid_downdate_exact():
    """When the explicit covariance is positive definite the fallback refactorization
    reproduces it to round-off (the floor touches nothing)."""
    rng = np.random.default_rng(10)
    a = rng.standard_normal((3, 3))
    p = a @ a.T + 3.0 * np.eye(3)
    d0 = np.array([0.1, -0.2, 0.05])
    root = F._refactorize_signed_covariance(np.linalg.cholesky(p + np.outer(d0, d0)),
                                            [(d0, -1)], jitter=1e-12)
    np.testing.assert_allclose(root @ root.T, p, rtol=1e-12, atol=1e-14)
