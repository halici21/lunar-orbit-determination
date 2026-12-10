"""Eigenvalue-floor contracts proved in Lean: what the R1M floor does to a variance.

Four production helpers invert a symmetric positive-definite matrix ``N`` through
``eigh`` with clipped eigenvalues::

    N = U diag(lam) U^T,   f = max(lam_max * 1e-14, eps),
    C = U diag(1 / max(lam_i, f)) U^T

Phase 17-R1M found that a reported sigma_K was this floor, not the data. Linear
algebra says exactly what the floor does, for any orthonormal ``U``:

* FL-1: every diagonal entry of ``C`` is at most ``1 / f``.
* FL-2: with ``lam_j < f``, ``C_kk + U_kj**2 (1/lam_j - 1/f) <= [N^-1]_kk``: the
  floor always understates, by at least a known amount. The bound is an equality
  when ``lam_j`` is the only eigenvalue below the floor.
* FL-3: for ``N = diag(1, s**2 d)`` with the K entry below the floor the reported
  physical K variance is ``s**2 / f``; the true one is ``1 / d`` for every scale s.
* FL-4: therefore the reported sigma_K is not invariant to the K scale.

These are machine-checked in Lean 4 + Mathlib (project ``lean_spec``, outside this
repository): ``LunarSpec.flooredCov_diag_le``, ``flooredCov_underestimates``,
``floored_phys_var_eq``, ``true_phys_var_eq`` and ``floored_not_scale_invariant``.
These tests check that the production code computes what the theorems describe.
``test_k_srp_square_root_covariance.py`` already pins the helper bitwise to its
formula and shows that sigma_K drifts with the scale; here the size of the error
is compared with an exact value.

For ``_safe_information_from_covariance`` (the batch ``prior_covariance`` path) ``N``
is a covariance and the understated quantity is the prior INFORMATION: there the
floor loosens a prior, it does not tighten it.

Oracle: ``U`` is a 4x4 Hadamard matrix over 2 (entries +-1/2) and the eigenvalues
are powers of two, so ``N`` is exact in float64 and its inverse is computed by
rational Gauss-Jordan elimination (no eigendecomposition). Dimensionless inputs.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import numpy.typing as npt
import pytest

from lunar_od import estimators, scenarios
from lunar_od.estimators import _square_root_covariance_from_design
from tests.test_k_variance_projection_bridge import N_STATE, _design, _exact_residual_sq, _scale
from tests.test_square_root_covariance_lean_contracts import _exact_inverse

EPS = float(np.finfo(float).eps)

FLOORED_INVERSES = [
    pytest.param(estimators._safe_covariance_from_information, id="estimators-cov"),
    pytest.param(estimators._safe_information_from_covariance, id="estimators-info"),
    pytest.param(scenarios._safe_covariance_from_information, id="scenarios-cov"),
    pytest.param(scenarios._safe_information_from_covariance, id="scenarios-info"),
]

# Rows of U, times 2. U is symmetric and orthonormal, and U_kj**2 = 1/4.
HADAMARD = np.array([[1, 1, 1, 1], [1, -1, 1, -1], [1, 1, -1, -1], [1, -1, -1, 1]])

# The floored inverse is dominated by 1/f, and f and U carry a relative float64
# error of a few eps; 1e-12 keeps a factor of about 1000 margin.
RTOL = 1e-12


def _floor(lam_max: float) -> float:
    """The documented floor: relative 1e-14, absolute eps."""
    return max(lam_max * 1e-14, EPS)


def _matrix(exponents: list[int]) -> tuple[npt.NDArray[np.float64], list[list[Fraction]]]:
    """N = U diag(2**e) U^T in float64 and in rationals; the two are identical."""
    ev = [Fraction(2) ** e for e in exponents]
    exact = [[sum((int(HADAMARD[i, r]) * int(HADAMARD[j, r]) * ev[r] for r in range(4)),
                  Fraction(0)) / 4 for j in range(4)] for i in range(4)]
    n = np.array([[float(x) for x in row] for row in exact])
    assert all(Fraction(float(n[i, j])) == exact[i][j] for i in range(4) for j in range(4))
    return n, exact


# amplitude exponent 0 and 20: relative floor; -10: lam_max * 1e-14 < eps, absolute floor
@pytest.mark.parametrize("amplitude", [0, 20, -10])
@pytest.mark.parametrize("weak", [[-2, -50], [-48, -50]], ids=["one-below", "two-below"])
@pytest.mark.parametrize("floored_inverse", FLOORED_INVERSES)
def test_floor_caps_and_understates_every_variance(floored_inverse, weak, amplitude):
    """FL-1 and FL-2 against the exact inverse."""
    exponents = [amplitude + e for e in [0, -1, *weak]]
    n, exact = _matrix(exponents)
    f = _floor(2.0 ** amplitude)
    lam_j = 2.0 ** exponents[-1]
    assert lam_j < f
    got = np.diag(floored_inverse(n))
    true = np.array([float(row[k]) for k, row in enumerate(_exact_inverse(exact))])

    assert np.all(got <= (1.0 / f) * (1.0 + RTOL))                           # FL-1
    lower_bound_on_true = got + 0.25 * (1.0 / lam_j - 1.0 / f)
    assert np.all(lower_bound_on_true <= true * (1.0 + RTOL))                # FL-2
    if weak[0] == -2:
        # Only one eigenvalue is floored: FL-2 is an equality, so this also pins
        # the floor constant and the factor 1/4 = U_kj**2.
        np.testing.assert_allclose(lower_bound_on_true, true, rtol=RTOL, atol=0.0)
        np.testing.assert_allclose(got - 0.25 * sum(2.0 ** -e for e in exponents[:3]),
                                   0.25 / f, rtol=RTOL, atol=0.0)


@pytest.mark.parametrize("floored_inverse", FLOORED_INVERSES)
def test_inverse_is_exact_when_no_eigenvalue_is_below_the_floor(floored_inverse):
    """Control: the understatement comes from the floor, not from eigh."""
    n, exact = _matrix([0, -1, -2, -10])
    true = np.array([[float(x) for x in row] for row in _exact_inverse(exact)])
    # eigh error eps * lam_max relative to lam_min = 2**-10: about 2e-13
    np.testing.assert_allclose(floored_inverse(n), true, rtol=0.0, atol=1e-11 * true[0, 0])


@pytest.mark.parametrize("floored_inverse", FLOORED_INVERSES)
def test_reported_k_variance_is_the_floor_times_the_squared_scale(floored_inverse):
    """FL-3 and FL-4: s**2 / f from the floor, 1 / d from the square-root path."""
    root_d = 2.0 ** -33                          # d = 2**-66 = 1.4e-20, exact
    design = np.diag([1.0, root_d])
    reported = []
    for s in (1.0, 2.0, 4.0):
        info = np.diag([1.0, s**2 * root_d**2])
        reported.append(s**2 * float(floored_inverse(info)[1, 1]))
        assert reported[-1] == pytest.approx(s**2 / _floor(1.0), rel=RTOL)
        cov, _ = _square_root_covariance_from_design(
            design, np.ones(2), None, np.diag([1.0, s]))
        assert float(cov[1, 1]) == pytest.approx(2.0**66, rel=RTOL)
    assert reported[1] / reported[0] == pytest.approx(4.0, rel=RTOL)
    assert reported[2] / reported[0] == pytest.approx(16.0, rel=RTOL)


@pytest.mark.parametrize("weak", [1e-8, 1e-9])
def test_floored_sigma_k_understates_a_weak_k_design_by_the_predicted_amount(weak):
    """FL-1/FL-2 on a 6-state + K design in physical units (the R1M situation).

    U_Kj and lam_j come from the SVD of the whitened scaled design, the true
    variance from the exact projection residual.
    """
    h_full, w = _design(weak)
    scale = _scale(N_STATE + 1)
    a = np.sqrt(w)[:, None] * (h_full @ scale)
    _, sv, vt = np.linalg.svd(a, full_matrices=False)
    f = _floor(float(sv[0] ** 2))
    assert sv[-1] ** 2 < f < sv[-2] ** 2
    s_k = float(scale[-1, -1])
    floored = s_k**2 * float(
        estimators._safe_covariance_from_information(a.T @ a)[-1, -1])
    true = 1.0 / float(_exact_residual_sq(h_full[:, :N_STATE], h_full[:, N_STATE], w))

    assert floored <= s_k**2 / f * (1.0 + RTOL)
    predicted_gap = (s_k * float(vt[-1, -1])) ** 2 * (1.0 / float(sv[-1] ** 2) - 1.0 / f)
    # lam_j from the SVD: relative error about 2 * eps * sv[0] / sv[-1] <= 1e-6
    assert floored + predicted_gap == pytest.approx(true, rel=1e-5)
    assert np.sqrt(true / floored) > 3.0         # sigma_K too small by more than 3x
