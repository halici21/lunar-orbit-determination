"""QR measurement update of the SR-UKF (``lunar_od.sqrt_update``, EU M7 stage 2).

Oracles:

* the Schur-complement identity of the module docstring (and the exact rational form of its hyperbolic step);
* the exact Kalman update ``P- - P- H^T (H P- H^T + R)^-1 H P-`` of a linear-Gaussian model, in ``Fraction``;
* the EU M7 setting (docs/validation/eu-m7-kalman-conditioning-2026-12-11.md): the covariance recursion of the
  synthetic EU M2 arc (``tests.test_ekf_smoother._arc``, kernel-free) with the third-degree cubature rule, against
  the same recursion in 100-digit decimal arithmetic, as in ``studies/phase17/scripts/eu_m7_kalman_conditioning.py``;
* a nonlinear range / range-rate model, where QR and downdate must agree to the downdate's own error.

The relative variance error ``D(P, P_ref)`` is the largest ``|v^T (P - P_ref) v| / v^T P_ref v`` over all
directions ``v`` (the EU M7 metric).
"""
from __future__ import annotations

from dataclasses import replace
from decimal import Decimal, localcontext
from fractions import Fraction
from functools import lru_cache

import numpy as np
import pytest

import lunar_od.ekf as ekf
from lunar_od.filters import (
    SquareRootUKFState,
    UKFAdaptiveConfig,
    UnscentedTransformConfig,
    _sigma_points_from_sqrt,
    discretize_white_acceleration_process_noise,
    square_root_ukf_predict,
    square_root_ukf_update,
)
from lunar_od.sqrt_update import qr_measurement_update
from tests.test_ekf_smoother import MU_MOON, _arc, _earth, _sun

EPS = float(np.finfo(np.float64).eps)
CKF3 = UnscentedTransformConfig(point_rule="cubature3")
RULES = {
    "unscented 0.35": UnscentedTransformConfig(),
    "unscented 1e-3": UnscentedTransformConfig(alpha=1e-3),
    "cubature3": CKF3,
    "cubature5": UnscentedTransformConfig(point_rule="cubature5"),
}


def _qr(cfg):
    return replace(cfg, covariance_update="qr")


# --- exact arithmetic helpers -----------------------------------------------------------------------------


def _fractions(matrix):
    return [[Fraction(float(v)) for v in row] for row in np.atleast_2d(np.asarray(matrix, dtype=float))]


def _mul(a, b):
    columns = list(zip(*b))
    return [[sum((x * y for x, y in zip(row, col)), Fraction(0)) for col in columns] for row in a]


def _t(a):
    return [list(row) for row in zip(*a)]


def _lower_solve(lower, b):
    """``lower^-1 b`` exactly (forward substitution)."""
    out = []
    for column in zip(*b):
        x = []
        for i in range(len(lower)):
            x.append((column[i] - sum((lower[i][k] * x[k] for k in range(i)), Fraction(0))) / lower[i][i])
        out.append(x)
    return _t(out)


def _exact_kalman(lower, h, r_diag):
    """Exact posterior of the prior ``lower lower^T`` after the components of a diagonal R, one at a time."""
    n = len(lower)
    p = _mul(lower, _t(lower))
    for row, variance in zip(_fractions(h), r_diag):
        ph = [sum((a * b for a, b in zip(line, row)), Fraction(0)) for line in p]
        s = sum((a * b for a, b in zip(row, ph)), Fraction(0)) + Fraction(float(variance))
        p = [[p[i][j] - ph[i] * ph[j] / s for j in range(n)] for i in range(n)]
    return p


def _decimal_cholesky(a):
    n = len(a)
    root = [[Decimal(0)] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            v = a[i][j] - sum((root[i][k] * root[j][k] for k in range(j)), Decimal(0))
            root[i][j] = v.sqrt() if i == j else v / root[j][j]
    return root


def _forward_solve(root, b):
    """``root^-1 b``, returned transposed, so two calls give ``root^-1 B root^-T`` of a symmetric B."""
    out = []
    for column in zip(*b):
        x = []
        for i in range(len(root)):
            x.append((column[i] - sum((root[i][k] * x[k] for k in range(i)), Decimal(0))) / root[i][i])
        out.append(x)
    return out


def _relative_variance_error(p, exact, root):
    """``D(p, exact)`` with ``exact`` and its Cholesky factor ``root`` in Decimal; ``p`` a float matrix."""
    n = len(exact)
    difference = [[Decimal(float(p[i, j])) - exact[i][j] for j in range(n)] for i in range(n)]
    whitened = np.array([[float(v) for v in row] for row in _forward_solve(root, _forward_solve(root, difference))])
    return float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (whitened + whitened.T)))))


def _error_against_fraction(p, exact):
    with localcontext() as ctx:
        ctx.prec = 100
        decimal_exact = [[Decimal(v.numerator) / Decimal(v.denominator) for v in row] for row in exact]
        return _relative_variance_error(p, decimal_exact, _decimal_cholesky(decimal_exact))


# --- 1. the identity ---------------------------------------------------------------------------------------


@pytest.mark.parametrize("s", [Fraction(3, 5), Fraction(5, 13), Fraction(8, 17), Fraction(20, 29)])
def test_symmetric_root_of_the_hyperbolic_step_is_exact(s):
    """``(1 - c)^2 = 1 - s^2`` with ``c = s^2 / (1 + sqrt(1 - s^2))``; Pythagorean ``s`` keep the root rational."""
    root = {Fraction(3, 5): Fraction(4, 5), Fraction(5, 13): Fraction(12, 13), Fraction(8, 17): Fraction(15, 17),
            Fraction(20, 29): Fraction(21, 29)}[s]
    assert root * root == 1 - s * s
    c = s * s / (1 + root)
    assert (1 - c) ** 2 == 1 - s * s


def _moments(lower, dx, dz, wc, r):
    pxx, pxz, pzz = (dx.T * wc) @ dx, (dx.T * wc) @ dz, (dz.T * wc) @ dz
    w = np.linalg.solve(lower, dx.T)
    return pxx, pxz, pzz + r, (w * wc) @ w.T


@pytest.mark.parametrize("rule", list(RULES))
def test_post_array_is_the_schur_complement_of_the_sigma_point_covariance(rule):
    """``B B^T = Pxx - Pxz S^-1 Pzx = P- - K S K^T + L (W - I) L^T``, also for points with ``W != I``."""
    rng = np.random.default_rng(7)
    for _ in range(20):
        n, m = 6, int(rng.integers(1, 4))
        lower = np.linalg.cholesky(np.cov(rng.standard_normal((n, 3 * n))) + 0.5 * np.eye(n))
        points, _, wc = _sigma_points_from_sqrt(np.zeros(n), lower, RULES[rule])
        dx = points * (1.0 + 1e-4 * rng.standard_normal(points.shape))  # W - I of order 1e-4, below tolerance
        h = rng.standard_normal((m, n))
        dz = dx @ h.T + 0.05 * np.sin(dx[:, :m])  # nonlinear measurement
        r = np.diag(rng.uniform(0.5, 2.0, m))
        factor = qr_measurement_update(lower, dx, dz, wc, r)
        pxx, pxz, s, big_w = _moments(lower, dx, dz, wc, r)
        gain = pxz @ np.linalg.inv(s)
        expected = pxx - gain @ s @ gain.T
        assert np.all(np.triu(factor, 1) == 0.0) and np.all(np.diag(factor) >= 0.0)
        # well-conditioned (rho < 1e3, cond(P-) < 1e2): agreement to 1e-12 of the largest entry (round-off)
        atol = 1e-12 * np.abs(expected).max()
        np.testing.assert_allclose(factor @ factor.T, expected, rtol=0.0, atol=atol)
        np.testing.assert_allclose(lower @ (big_w - np.eye(n)) @ lower.T, pxx - lower @ lower.T, rtol=0.0, atol=atol)


# --- 2. linear-Gaussian model against the exact Kalman update ----------------------------------------------


@pytest.mark.parametrize("rule", list(RULES))
def test_linear_gaussian_update_equals_the_rational_kalman_update(rule):
    rng = np.random.default_rng(31)
    cfg = RULES[rule]
    for _ in range(4):
        lower = np.linalg.cholesky(np.diag(rng.uniform(1.0, 10.0, 6)) + 0.3 * np.ones((6, 6)))
        h = rng.standard_normal((2, 6))
        r_diag = rng.uniform(1.0, 4.0, 2)
        points, wm, wc = _sigma_points_from_sqrt(np.zeros(6), lower, cfg)
        exact = _exact_kalman(_fractions(lower), h, r_diag)
        states = {mode: square_root_ukf_update(SquareRootUKFState(np.zeros(6), lower), points, wm, wc, np.zeros(2),
                                               lambda x: h @ x, np.diag(r_diag),
                                               config=replace(cfg, covariance_update=mode))[0]
                  for mode in ("downdate", "qr")}
        # rho = lambda_max(R^-1 S) < 1e3 and cond(P) < 1e2 here: both forms are within 1e-12 of the exact
        # update and of each other (EU M7: the downdate loses about eps rho ~ 2e-13, the QR form less)
        assert _error_against_fraction(states["qr"].p, exact) < 1e-12
        assert _error_against_fraction(states["downdate"].p, exact) < 1e-12
        np.testing.assert_allclose(states["qr"].p, states["downdate"].p, rtol=0.0,
                                   atol=1e-12 * np.abs(states["qr"].p).max())


# --- 3. the EU M7 setting: large prior, small R ------------------------------------------------------------


@lru_cache(maxsize=None)
def _arc_model(kind):
    """``(Phi or None, dt, H, R)`` of every update of the EU M2 arc (as ``eu_m7_kalman_conditioning.arc_model``)."""
    x0, t, _, geo, obs = _arc(kind, duration_s=3601.0)
    captured, original = [], ekf.ekf_update

    def capture(x, p, z, z_pred, h, r, **kwargs):
        captured.append((np.array(h), np.array(r)))
        return original(x, p, z, z_pred, h, r, **kwargs)

    ekf.ekf_update = capture
    try:
        run = ekf.run_lunar_ekf(t, obs, x0, np.diag([1e2] * 3 + [1e-4] * 3), geo, MU_MOON, 0.0, 0.0, _earth, _sun,
                                rtol=1e-12, atol=1e-13)
    finally:
        ekf.ekf_update = original
    dt = np.diff(run.t_update_s, prepend=run.t_update_s[0])
    return tuple((None if d == 0.0 else phi, d, h, r) for d, phi, (h, r) in zip(dt, run.transition_matrices, captured))


def _decimal(matrix):
    return [[Decimal(float(v)) for v in row] for row in np.asarray(matrix)]


def _decimal_reference(steps, p0, q):
    """Exact-input covariance after every update (R diagonal: components applied one by one)."""
    p, out, n = _decimal(p0), [], range(6)
    for phi, dt, h, r in steps:
        if phi is not None:
            f = _decimal(phi)
            p = [[sum(f[i][k] * p[k][j] for k in n) for j in n] for i in n]
            p = [[sum(p[i][k] * f[j][k] for k in n) for j in n] for i in n]
            if q:
                noise = _decimal(discretize_white_acceleration_process_noise(q, dt))
                p = [[p[i][j] + noise[i][j] for j in n] for i in n]
        for row, variance in zip(_decimal(h), np.diag(r)):
            ph = [sum(a * b for a, b in zip(line, row)) for line in p]
            s = sum(a * b for a, b in zip(row, ph)) + Decimal(float(variance))
            p = [[p[i][j] - ph[i] * ph[j] / s for j in n] for i in n]
        out.append(p)
    return out


def _filter_history(steps, p0, q, cfg):
    state = SquareRootUKFState(np.zeros(6), np.linalg.cholesky(p0))
    out = []
    for phi, dt, h, r in steps:
        transition = (lambda x: x.copy()) if phi is None else (lambda x, f=phi: f @ x)
        noise = None if q == 0.0 or dt == 0.0 else discretize_white_acceleration_process_noise(q, dt)
        predicted, points, wm, wc = square_root_ukf_predict(state, transition, process_noise=noise, config=cfg)
        state, _ = square_root_ukf_update(predicted, points, wm, wc, np.zeros(len(r)), lambda x, hh=h: hh @ x, r,
                                          config=cfg)
        out.append(state.p)
    return out


#: EU M7 gate cases (seed 20261215, studies/phase17/results/eu_m7_kalman_conditioning.json) in the H1 range (SR-UKF
#: error in (1e-6, 1)): (case, kind, sigma_r [m], sigma_v [m/s], R factor, q [m^2/s^3]). The first three have the
#: largest QR / downdate ratios of the production QR form over all 212 H1 cases (EU M7 stage 2 report); the last two
#: add a position case with process noise and a project-range case.
#: The downdate error is round-off, and its size depends on the OpenBLAS kernel that the CPU selects: the earlier
#: wide_250 gave 1.07e-6 with SkylakeX but 2.35e-7 with Haswell/Zen, so the precondition below failed on some CI
#: runners. Every case here keeps a downdate error of at least 5 x 1e-6 with each of the kernels SkylakeX (also
#: Cooperlake, SapphireRapids), Haswell (also Zen), Sandybridge, Nehalem and Prescott (OPENBLAS_CORETYPE, measured
#: 2026-12-14): smallest 2.4e-5 (wide_155), 1.2e-3 (wide_189), 6.2e-4 (wide_39), 1.4e-2 (wide_194), 7.95e-6
#: (project_35; the largest that any project H1 case keeps).
M7_CASES = (
    ("wide_155", "range_rate", 17.418008357067855, 0.03848443635968181, 2.8647940044361986e-06, 4.392622570331207e-07),
    ("wide_189", "range_rate", 336385.0736255261, 298.99115250376786, 1.0, 0.0),
    ("wide_39", "range_rate", 184630.15581703422, 102.8752040096726, 1.0, 7.52616867080507e-08),
    ("wide_194", "position", 1218545.5560490913, 2538.854280141719, 0.06614052056919648, 1.7179233498187228e-07),
    ("project_35", "range_rate", 16699.380954627253, 18.030238635198995, 1.0, 3.6618717315321225e-10),
)


@pytest.mark.parametrize("case", M7_CASES, ids=[c[0] for c in M7_CASES])
def test_qr_update_removes_the_downdate_digit_loss_of_eu_m7(case):
    _, kind, sigma_r, sigma_v, r_factor, q = case
    steps = [(phi, dt, h, r * r_factor) for phi, dt, h, r in _arc_model(kind)]
    p0 = np.diag([sigma_r**2] * 3 + [sigma_v**2] * 3)
    with localcontext() as ctx:
        ctx.prec = 100  # the M7 reference precision
        exact = _decimal_reference(steps, p0, q)
        roots = [_decimal_cholesky(p) for p in exact]
        errors = {}
        for mode in ("downdate", "qr"):
            history = _filter_history(steps, p0, q, replace(CKF3, covariance_update=mode))
            errors[mode] = max(_relative_variance_error(p, e, root) for p, e, root in zip(history, exact, roots))
    assert errors["downdate"] > 1e-6  # the case is in the M7 H1 range: the downdate lost digits
    # M7 H1 criterion (predeclared): QR error at most 0.01 x the downdate error
    assert errors["qr"] <= 0.01 * errors["downdate"], errors


# --- 4. nonlinear range / range-rate: QR and downdate agree to the downdate's own error ---------------------

STATION_M = np.array([3.0e8, 2.0e8, 1.0e7])
STATION_VELOCITY_MPS = np.array([10.0, -20.0, 5.0])
LUNAR_STATE = np.array([1.2e6, -1.1e6, 0.9e6, 900.0, 1000.0, -400.0])


def _range_and_rate(x):
    d = x[:3] - STATION_M
    rho = np.linalg.norm(d)
    return np.array([rho, d @ (x[3:6] - STATION_VELOCITY_MPS) / rho])


ADAPTIVE = {
    "plain": UKFAdaptiveConfig(),
    "adaptive R": UKFAdaptiveConfig(adaptive_measurement_noise=True),
    "student-t": UKFAdaptiveConfig(robust_measurement_update=True),
    "huber": UKFAdaptiveConfig(robust_measurement_update=True, robust_loss="huber"),
    "component gate": UKFAdaptiveConfig(component_nis_gate=9.0, component_gate_mode="marginal"),
}


@pytest.mark.parametrize("adaptive", list(ADAPTIVE))
@pytest.mark.parametrize("rule", list(RULES))
def test_nonlinear_range_rate_qr_agrees_with_downdate_to_its_error_bound(rule, adaptive):
    rng = np.random.default_rng([list(RULES).index(rule), list(ADAPTIVE).index(adaptive)])
    cfg, partial_seen = RULES[rule], False
    for sigma_r in (1.0, 1e2, 1e4, 1e5):
        lower = np.linalg.cholesky(np.diag([sigma_r**2] * 3 + [(1e-3 * sigma_r) ** 2] * 3))
        points, wm, wc = _sigma_points_from_sqrt(LUNAR_STATE, lower, cfg)
        r = np.diag([1.0, 1e-6])  # 1 m range, 1 mm/s range rate
        # innovation: about 1 sigma in range, a 6-sigma outlier in range rate (robust weights, gate)
        z = _range_and_rate(LUNAR_STATE) + np.array([rng.normal(), 6.0 * np.sqrt(1e-6 + 2e-6 * sigma_r**2)])
        out = {mode: square_root_ukf_update(SquareRootUKFState(LUNAR_STATE, lower), points, wm, wc, z,
                                            _range_and_rate, r, adaptive_config=ADAPTIVE[adaptive],
                                            config=replace(cfg, covariance_update=mode))
               for mode in ("downdate", "qr")}
        (down, diag), (qr, _) = out["downdate"], out["qr"]
        np.testing.assert_array_equal(qr.x, down.x)  # the state update keeps the filter's gain
        if not diag.accepted:
            np.testing.assert_array_equal(qr.sqrt_p, down.sqrt_p)
            continue
        partial_seen |= not np.all(diag.accepted_components)
        active = np.flatnonzero(diag.accepted_components)
        s = diag.innovation_covariance[np.ix_(active, active)]
        rho = float(np.max(np.linalg.eigvals(np.linalg.solve(r[np.ix_(active, active)], s)).real))
        whitened = np.linalg.solve(lower, (points - LUNAR_STATE).T)
        moment = float(np.linalg.norm((whitened * wc) @ whitened.T - np.eye(6), 2))
        qr_root = np.linalg.cholesky(qr.p)
        m = np.linalg.solve(qr_root, np.linalg.solve(qr_root, down.p - qr.p).T)
        difference = float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (m + m.T)))))
        # downdate error bound: (eps + ||W - I||) rho -- eps rho from the subtraction (EU M7), ||W - I|| rho from
        # the round-off of the stored sigma points; factor 10 covers the largest measured error/estimate ratio of
        # the downdate, 8.3 (EU M7 report) and the eps sqrt(rho) error of the QR form
        assert difference <= 10.0 * (EPS + moment) * rho + 1e-14, (sigma_r, difference, moment, rho)
    if adaptive == "component gate":
        assert partial_seen  # the gate accepted only a part of a measurement at least once
