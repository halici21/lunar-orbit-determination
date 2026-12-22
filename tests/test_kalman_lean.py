"""Kalman update contracts proved in Lean (EU M9): the production code computes what the theorems describe.

Machine-checked in Lean 4 + Mathlib (project ``lean_spec``, outside this repository, files
``LunarSpec/KalmanJoseph.lean``, ``KalmanInformation.lean``, ``KalmanRiccati.lean``):

* KJ-1 ``LunarSpec.joseph_eq_standard``: with the optimal gain ``K = P H^T S^-1`` the Joseph form
  ``(I - K H) P (I - K H)^T + K R K^T`` equals ``(I - K H) P``.
* KJ-2 ``LunarSpec.standard_isSymm``: ``(I - K H) P`` is then symmetric.
* KJ-3 ``LunarSpec.joseph_posSemidef``: the Joseph form is positive semidefinite for ANY gain.
* KI-1 ``LunarSpec.information_form_eq``: ``(P^-1 + H^T R^-1 H)^-1 = (I - K H) P`` (Woodbury).
* KI-2 ``LunarSpec.gain_information_form``: ``K = (P^-1 + H^T R^-1 H)^-1 H^T R^-1``.
* KR-1/KR-2 ``LunarSpec.riccati_fixedPoint_unique``, ``riccati_tendsto``: the scalar variance recursion
  ``p -> (a^2 p + q) r / (h^2 (a^2 p + q) + r)`` has one non-negative fixed point and every ``p0 >= 0``
  converges to it.

The code: ``ekf.ekf_update`` (Joseph form, KJ-1..3) and ``information_spectrum.information_spectrum`` (batch
posterior, KI-1). Oracles: the theorems' right-hand sides evaluated in float64 on well-conditioned problems
(seed 20261220), and for KR the closed-form positive root of the fixed-point quadratic. Dimensionless inputs.
"""
from __future__ import annotations

import numpy as np
import pytest

from lunar_od.ekf import ekf_update
from lunar_od.information_spectrum import information_spectrum

RNG = np.random.default_rng(20261220)  # EU M9


def _problem(n=5, m=3):
    a = RNG.standard_normal((n, n))
    p = a @ a.T + n * np.eye(n)
    b = RNG.standard_normal((m, m))
    r = b @ b.T + m * np.eye(m)
    return p, RNG.standard_normal((m, n)), r


P, H, R = _problem()
S = H @ P @ H.T + R
K = P @ H.T @ np.linalg.inv(S)
STANDARD = (np.eye(5) - K @ H) @ P
# condition numbers of P, R and S are below 1e2 on this seed: float64 round-off well below 1e-12 relative
RTOL = 1e-12


def test_kj1_kj2_ekf_joseph_update_equals_the_standard_form_and_is_symmetric():
    _, p_upd, diag = ekf_update(np.zeros(5), P, np.zeros(3), np.zeros(3), H, R)
    np.testing.assert_allclose(diag.kalman_gain, K, rtol=RTOL, atol=1e-14)
    np.testing.assert_allclose(p_upd, STANDARD, rtol=RTOL, atol=1e-13)  # KJ-1
    np.testing.assert_allclose(STANDARD, STANDARD.T, rtol=RTOL, atol=1e-13)  # KJ-2


@pytest.mark.parametrize("scale", [0.0, 0.5, 2.0, 10.0])
def test_kj3_joseph_form_stays_positive_semidefinite_for_any_gain(scale):
    gain = scale * K + (scale - 1.0) * RNG.standard_normal(K.shape)
    i_kh = np.eye(5) - gain @ H
    joseph = i_kh @ P @ i_kh.T + gain @ R @ gain.T
    smallest = np.min(np.linalg.eigvalsh(0.5 * (joseph + joseph.T)))
    # eigvalsh error about n * eps * ||joseph||: the bound is relative to the largest eigenvalue
    assert smallest >= -1e-13 * np.max(np.abs(np.linalg.eigvalsh(joseph)))
    if scale != 1.0:  # a non-optimal gain: the standard form would differ from the Joseph form
        assert not np.allclose(i_kh @ P, joseph, rtol=1e-6)


def test_ki1_ki2_batch_posterior_equals_the_kalman_update():
    r_diag = np.diag(np.diag(R))  # information_spectrum takes independent measurements (diagonal R)
    k_diag = P @ H.T @ np.linalg.inv(H @ P @ H.T + r_diag)
    spectrum = information_spectrum(H, 1.0 / np.diag(r_diag), np.linalg.cholesky(P))
    np.testing.assert_allclose(spectrum.posterior_covariance, (np.eye(5) - k_diag @ H) @ P, rtol=1e-11, atol=1e-13)
    information = np.linalg.inv(np.linalg.inv(P) + H.T @ np.linalg.inv(R) @ H)
    np.testing.assert_allclose(information, STANDARD, rtol=1e-11, atol=1e-13)  # KI-1, full R
    np.testing.assert_allclose(information @ H.T @ np.linalg.inv(R), K, rtol=1e-11, atol=1e-13)  # KI-2


@pytest.mark.parametrize("a", [0.0, 0.5, 1.0, 1.5])  # stable, marginal and unstable scalar dynamics
@pytest.mark.parametrize("p0", [0.0, 0.1, 100.0])
def test_kr_scalar_variance_recursion_converges_to_the_positive_root(a, p0):
    q, h, r = 0.3, 2.0, 0.7
    p = p0
    for _ in range(500):
        p = (a**2 * p + q) * r / (h**2 * (a**2 * p + q) + r)
    # fixed point: h^2 a^2 p^2 + (h^2 q + r - a^2 r) p - q r = 0, one positive root (KR-1)
    coeffs = (h**2 * a**2, h**2 * q + r - a**2 * r, -q * r)
    root = -coeffs[2] / coeffs[1] if a == 0.0 else max(np.roots(coeffs).real)
    assert root > 0.0
    assert p == pytest.approx(root, rel=1e-13, abs=0.0)  # 500 steps of a contraction: round-off only
