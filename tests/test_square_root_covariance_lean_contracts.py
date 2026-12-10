"""Square-root covariance contracts proved in Lean: SRIF = BLS, scale, priors.

`_square_root_covariance_from_design` builds ``A = [W^(1/2) H S ; L^T]`` with
``L L^T = S^T P0^-1 S``, factors ``A = Q R`` and reports the covariance
``S R^-1 R^-T S^T`` and the square-root information ``R S^-1``. Linear algebra
says what these must equal, independent of the QR path:

* SR-1/SR-4: covariance = ``(H^T W H + P0^-1)^-1``, the batch least-squares
  (BLS) covariance of the same data and prior; with no prior information it is
  the data-only ``(H^T W H)^-1`` (HARDEN-D28).
* SC-2: the physical covariance does not depend on the bookkeeping scale ``S``
  (HARDEN-D26 / R1COV; the R1M defect made sigma_K proportional to the K scale).
* KP-2/KP-3: a prior on K alone, of information ``p``, gives
  ``sigma_K**2 = 1 / (|| (I - P_S) h ||_W**2 + p)`` (HARDEN-D29) and never
  raises sigma_K for ``p >= 0``.

These are machine-checked in Lean 4 + Mathlib (project ``lean_spec``, outside
this repository): ``LunarSpec.srif_cov_eq_bls``, ``LunarSpec.srif_with_prior``,
``LunarSpec.srif_data_only``, ``LunarSpec.production_cov_scale_free``,
``LunarSpec.production_var_scale_free``, ``LunarSpec.sigmaK_sq_with_kPrior`` and
``LunarSpec.sigmaK_sq_with_kPrior_le``. These tests check that the production
code computes what the theorems describe.

Oracles: EXACT rational arithmetic (``fractions.Fraction``). The covariance
oracle inverts the normal matrix by Gauss-Jordan elimination in rationals; the
K-prior oracle is the projection residual by Gram-Schmidt in the W inner
product (``test_k_variance_projection_bridge.py``). Neither uses a QR
factorization, so both are independent of the production path. Every float64
input is a dyadic rational, so the oracles have zero arithmetic error.

The sqrt-information mapping ``R S^-1`` is valid for a DIAGONAL scale only
(the production code divides columns); every scale used here is diagonal.

Units: synthetic design in physical units as in the bridge test; the scaled
design ``H S`` is unit order.
"""
from __future__ import annotations

from fractions import Fraction

import numpy as np
import numpy.typing as npt
import pytest

from lunar_od.estimators import _square_root_covariance_from_design
from tests.test_k_variance_projection_bridge import (
    N_STATE,
    RTOL_SIGMA,
    _design,
    _exact_residual_sq,
    _scale,
)

N_PARAM = N_STATE + 1
K = N_PARAM - 1

# Weakest scaled singular value of the design. Whitened scaled-design condition
# number: 974 (measured, seed 23).
WEAK = 1e-3

# Normalised entry error |C_ij - E_ij| / sqrt(E_ii E_jj) for full matrices.
# Bound: covariance from a backward-stable QR carries a relative error of order
# eps * cond(A)**2 = 2.2e-16 * 974**2 ~ 2e-10 in the weakest direction; 1e-8
# keeps a factor 50 margin (measured worst case 1.3e-13). The same bound covers R^T R (error eps * cond).
RTOL_MATRIX = 1e-8


def _exact_inverse(m: list[list[Fraction]]) -> list[list[Fraction]]:
    """Exact inverse by Gauss-Jordan elimination with nonzero pivot search."""
    n = len(m)
    a = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(m)]
    for col in range(n):
        piv = next(r for r in range(col, n) if a[r][col] != 0)
        a[col], a[piv] = a[piv], a[col]
        inv_p = 1 / a[col][col]
        a[col] = [x * inv_p for x in a[col]]
        for r in range(n):
            if r != col and a[r][col] != 0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[col])]
    return [row[n:] for row in a]


def _exact_information(
    h_full: npt.NDArray[np.float64],
    w_diag: npt.NDArray[np.float64],
    prior_inv: npt.NDArray[np.float64] | None,
) -> list[list[Fraction]]:
    """N = H^T W H + P0^-1 exactly."""
    hf = [[Fraction(float(x)) for x in row] for row in h_full]
    wf = [Fraction(float(x)) for x in w_diag]
    n = h_full.shape[1]
    info = [[sum((wf[r] * hf[r][i] * hf[r][j] for r in range(len(wf))), Fraction(0))
             for j in range(n)] for i in range(n)]
    if prior_inv is not None:
        info = [[info[i][j] + Fraction(float(prior_inv[i, j])) for j in range(n)]
                for i in range(n)]
    return info


def _normalised_error(
    got: npt.NDArray[np.float64], exact: list[list[Fraction]]
) -> float:
    n = len(exact)
    return max(
        abs(float(Fraction(float(got[i, j])) - exact[i][j]))
        / float(np.sqrt(float(exact[i][i]) * float(exact[j][j])))
        for i in range(n) for j in range(n)
    )


def _dense_prior(seed: int = 41) -> npt.NDArray[np.float64]:
    """Full-rank correlated prior information, unit order in scaled coordinates."""
    rng = np.random.default_rng(seed)
    m = rng.standard_normal((N_PARAM, N_PARAM))
    scaled = 0.25 * (m @ m.T) / N_PARAM + 0.05 * np.eye(N_PARAM)
    s_inv = np.diag(1.0 / np.diag(_scale(N_PARAM)))
    return s_inv @ scaled @ s_inv


# ======================================================================
# SR-1 / SR-4: SRIF covariance = exact BLS inverse (with and without prior)
# ======================================================================
@pytest.mark.parametrize("prior", ["none", "zeros", "dense"])
def test_srif_covariance_equals_exact_bls_inverse(prior):
    h_full, w = _design(WEAK)
    prior_inv = {"none": None, "zeros": np.zeros((N_PARAM, N_PARAM)),
                 "dense": _dense_prior()}[prior]
    cov, _ = _square_root_covariance_from_design(h_full, w, prior_inv, _scale(N_PARAM))
    exact = _exact_inverse(_exact_information(h_full, w, prior_inv))
    assert _normalised_error(cov, exact) <= RTOL_MATRIX


@pytest.mark.parametrize("prior", ["none", "dense"])
def test_sqrt_information_reproduces_exact_information(prior):
    """R_phys^T R_phys = H^T W H + P0^-1 (Lean: transpose_mul_self_of_qr)."""
    h_full, w = _design(WEAK)
    prior_inv = None if prior == "none" else _dense_prior()
    _, r_phys = _square_root_covariance_from_design(h_full, w, prior_inv, _scale(N_PARAM))
    assert np.allclose(np.triu(r_phys), r_phys, rtol=0.0, atol=0.0)
    exact = _exact_information(h_full, w, prior_inv)
    assert _normalised_error(r_phys.T @ r_phys, exact) <= RTOL_MATRIX


def test_data_only_prior_none_and_zero_prior_are_identical():
    """HARDEN-D28: zero prior information adds no rows, so the result is bitwise data-only."""
    h_full, w = _design(WEAK)
    none = _square_root_covariance_from_design(h_full, w, None, _scale(N_PARAM))
    zeros = _square_root_covariance_from_design(
        h_full, w, np.zeros((N_PARAM, N_PARAM)), _scale(N_PARAM))
    assert np.array_equal(none[0], zeros[0])
    assert np.array_equal(none[1], zeros[1])


# ======================================================================
# SC-2: the physical covariance does not depend on the scale matrix
# ======================================================================
SCALE_FACTORS = [
    (1.0, 1.0),     # the equilibrating scale
    (0.1, 1.0),     # state scales 10x smaller
    (10.0, 1.0),    # state scales 10x larger
    (1.0, 0.1),     # K scale 10x smaller
    (1.0, 10.0),    # K scale 10x larger
]


@pytest.mark.parametrize("prior", ["none", "dense"])
def test_physical_covariance_does_not_depend_on_scale(prior):
    """Diagonal scales spanning 100x in state and in K all give the exact covariance.

    The R1M defect (eigenvalue floor) made sigma_K proportional to the K scale:
    it would show a 100x spread here.
    """
    h_full, w = _design(WEAK)
    prior_inv = None if prior == "none" else _dense_prior()
    exact = _exact_inverse(_exact_information(h_full, w, prior_inv))
    base = np.diag(_scale(N_PARAM)).copy()
    sigma_k = []
    for f_state, f_k in SCALE_FACTORS:
        diag = base.copy()
        diag[:N_STATE] *= f_state
        diag[K] *= f_k
        cov, _ = _square_root_covariance_from_design(h_full, w, prior_inv, np.diag(diag))
        assert _normalised_error(cov, exact) <= RTOL_MATRIX
        sigma_k.append(float(np.sqrt(cov[K, K])))
    assert max(sigma_k) / min(sigma_k) - 1.0 <= RTOL_SIGMA


# ======================================================================
# KP-2 / KP-3: a K-only prior adds its information to the residual
# ======================================================================
def test_k_only_prior_adds_its_information_to_the_projection_residual():
    """sigma_K**2 = 1 / (||(I - P_S) h||_W**2 + p) for p = 0, 0.1, 1, 10 x the residual."""
    h_full, w = _design(1e-4)
    residual_sq = _exact_residual_sq(h_full[:, :N_STATE], h_full[:, K], w)
    sigmas = []
    for factor in (0, Fraction(1, 10), 1, 10):
        p = float(factor * residual_sq)
        prior_inv = np.zeros((N_PARAM, N_PARAM))
        prior_inv[K, K] = p
        cov, _ = _square_root_covariance_from_design(h_full, w, prior_inv, _scale(N_PARAM))
        sigma = float(np.sqrt(cov[K, K]))
        expected = float(np.sqrt(1.0 / float(residual_sq + Fraction(p))))
        assert sigma == pytest.approx(expected, rel=RTOL_SIGMA)
        sigmas.append(sigma)
    # KP-3: more prior information never raises sigma_K.
    assert all(a > b for a, b in zip(sigmas, sigmas[1:]))
