"""Square-root measurement update of the SR-UKF by one QR factorisation (EU M7 stage 2).

The default SR-UKF update (``filters.square_root_ukf_update`` with ``covariance_update="downdate"``) removes
``K S K^T`` from the prior factor by ``m`` rank-one Cholesky downdates (Van der Merwe & Wan 2001, key
``vandermerwe2001``). A downdate subtracts nearly equal numbers in every direction that the update shrinks by a
large factor ``rho`` (``rho`` = largest eigenvalue of ``R^-1 S``), so it loses about ``eps rho`` of relative variance
(EU M7, docs/validation/eu-m7-kalman-conditioning-2026-12-11.md). This module forms the posterior factor without that
subtraction. All quantities are in the units of the state and the measurement (SI in this project); the update is
unit-free.

Notation. ``P- = L L^T`` with ``L`` the lower-triangular prior factor (n x n). The sigma-point deviations are
``dx_i`` (state) and ``dz_i`` (the ``m`` accepted measurement components), with covariance weights ``wc_i``, which
may be negative (unscented centre weight, fifth-degree cubature axis points). ``R`` is the measurement covariance that
the filter put in ``S`` (after any adaptive or robust scaling, accepted block). Then ``Pxx = sum wc_i dx_i dx_i^T``,
``Pxz = sum wc_i dx_i dz_i^T``, ``Pzz = sum wc_i dz_i dz_i^T``, ``S = Pzz + R`` and ``K = Pxz S^-1``.

Sigma-point array. The joint matrix ``J = [[S, Pzx], [Pxz, Pxx]]`` is ``J = G+ G+^T - G- G-^T`` with the pre-array
columns ``G+ = [[R^1/2, sqrt(wc_i) dz_i], [0, sqrt(wc_i) dx_i]]`` (``wc_i > 0``) and
``G- = [[sqrt(-wc_i) dz_i], [sqrt(-wc_i) dx_i]]`` (``wc_i < 0``). With any factor ``M`` of ``J`` (``M M^T = J``),
one QR factorisation ``M^T = Q U`` gives the lower-triangular post-array ``U^T = [[S^1/2, 0], [Kb, B]]``; from
``J = U^T U``, ``Kb = Pxz S^-T/2`` and ``B B^T = Pxx - Pxz S^-1 Pzx``, the Schur complement of ``S`` (array form of
the square-root Kalman update, Park & Kailath 1995, key ``park1995``, with the sigma-point columns in place of
``H L`` and ``L``; sigma-point square-root filters triangularise such columns, e.g. Arasaratnam & Haykin 2009, key
``arasaratnam2009``, whose exact array is UNVERIFIED here). ``M = U+ (I - V diag(c) V^T)`` with
``U+`` from a QR of ``G+^T``, ``U+^-1 G- = V diag(s) Y^T`` (thin SVD) and ``c = s^2 / (1 + sqrt(1 - s^2))``: the
symmetric square root of ``I - (U+^-1 G-)(U+^-1 G-)^T``, which subtracts no nearly equal numbers.

Identity. ``Pxx = L W L^T`` with ``W = sum wc_i w_i w_i^T`` and ``w_i = L^-1 dx_i``, so::

    B B^T = P- - K S K^T + L (W - I) L^T.

``W = I`` is the second-moment condition of the point rule; it holds exactly for sigma points generated from ``L``
(unscented, third- and fifth-degree cubature), so then ``B B^T = P- - K S K^T``, the downdate result, with the same
``S`` and the same gain. In float64 ``W - I`` is the round-off of the stored sigma points (about ``ulp(|x|)`` against
the spread). The array assigns it to the prior, where in the linear case it changes the posterior by at most
``||W - I||`` relative (information form: ``(P+)^-1 = (P-)^-1 + H^T R^-1 H``), not to the measurement matrix, where
the posterior is sensitive with a factor of about ``sqrt(rho)``. A statistically linearised array
``[[F, A^T], [0, L]]`` with ``A = L^-1 Pxz`` does the latter: on the 212 EU M7 H1 cases its error reached 2.3e-2 of
the downdate error, against 1.2e-4 for this form (docs/validation/eu-m7-stage2-srukf-qr-2026-12-12.md).

Fail-closed refusals (:class:`SquareRootUpdateError`, no fallback value): non-finite input; a prior factor that is
not lower triangular with a non-zero diagonal; an ``R`` that is not positive definite; ``||W - I||_2`` above
:data:`SIGMA_POINT_MOMENT_TOLERANCE` (the points do not represent ``P-``); and ``max s >= 1``, i.e. ``J`` not
positive definite, which negative weights can cause. Passing the moment check makes ``W`` positive definite, so the
positive-weight columns have rank ``n`` and ``U+`` is non-singular. Limit: a large negative weight (unscented
``alpha`` = 1e-3 gives ``wc0`` near -1e6) cancels against the positive columns, as in the filter's own ``S^1/2``;
``J`` then loses about ``eps |wc0| |dz_0|^2 / lambda_min(R)`` of relative accuracy.
"""
from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.linalg import solve_triangular

from lunar_od.exceptions import LunarODError

__all__ = ["SIGMA_POINT_MOMENT_TOLERANCE", "SquareRootUpdateError", "qr_measurement_update"]

#: Largest accepted ``||W - I||_2``. Points generated from ``L`` give only the round-off of ``x + spread``: measured
#: 1e-16 to 6e-11 for a 6-state lunar case (|r| = 1.9e6 m, prior 1 m to 100 km, ``alpha`` = 0.35, cubature3/5),
#: 4e-13 to 6e-8 at ``alpha`` = 1e-3, and 1.4e-6 for fifth-degree cubature on a correlated 10 m / 1e-2 m/s prior
#: (EU M7 stage 2 report). Points of another covariance give ``||W - I||`` of order one; 1e-3 refuses those and keeps
#: a 1e3 margin over the largest round-off seen. Within it the prior that the array updates differs from ``P-`` by at
#: most that relative amount.
SIGMA_POINT_MOMENT_TOLERANCE = 1e-3


class SquareRootUpdateError(LunarODError, np.linalg.LinAlgError):
    """The QR measurement update cannot give ``P- - K S K^T`` for these inputs; no factor is returned."""


def _checked_inputs(
    sqrt_p: ArrayLike, dx: ArrayLike, dz: ArrayLike, wc: ArrayLike, r: ArrayLike
) -> tuple[NDArray[np.float64], ...]:
    lower = np.asarray(sqrt_p, dtype=float)
    dx_all = np.asarray(dx, dtype=float)
    dz_all = np.asarray(dz, dtype=float)
    weights = np.asarray(wc, dtype=float).reshape(-1)
    noise = np.asarray(r, dtype=float)
    n, m, points = lower.shape[0], noise.shape[0], weights.size
    if lower.shape != (n, n) or n == 0:
        raise ValueError("sqrt_p must be a non-empty square matrix.")
    if dx_all.shape != (points, n) or dz_all.shape != (points, m) or noise.shape != (m, m) or m == 0:
        raise ValueError("state_deviations (N x n), measurement_deviations (N x m), weights (N) and "
                         "measurement_noise (m x m) do not agree.")
    if not all(np.all(np.isfinite(a)) for a in (lower, dx_all, dz_all, weights, noise)):
        raise SquareRootUpdateError("QR measurement update input is not finite.")
    if np.any(np.triu(lower, 1) != 0.0) or np.any(np.diag(lower) == 0.0):
        raise SquareRootUpdateError("sqrt_p must be lower triangular with a non-zero diagonal.")
    return lower, dx_all, dz_all, weights, noise


def _check_moment(lower: NDArray[np.float64], dx_all: NDArray[np.float64], wc: NDArray[np.float64]) -> None:
    whitened = solve_triangular(lower, dx_all.T, lower=True)  # n x N, columns w_i
    moment_error = float(np.linalg.norm((whitened * wc) @ whitened.T - np.eye(lower.shape[0]), 2))
    if not moment_error <= SIGMA_POINT_MOMENT_TOLERANCE:
        raise SquareRootUpdateError(
            f"the sigma points do not reproduce sqrt_p: ||W - I||_2 = {moment_error:.3e} > "
            f"{SIGMA_POINT_MOMENT_TOLERANCE:.0e}; the QR update would not equal P- - K S K^T.")


def _joint_factor(
    noise: NDArray[np.float64], dx_all: NDArray[np.float64], dz_all: NDArray[np.float64], wc: NDArray[np.float64]
) -> NDArray[np.float64]:
    """A factor ``M`` ((m + n) square) of ``J = [[S, Pzx], [Pxz, Pxx]]`` (module docstring)."""
    m, n = noise.shape[0], dx_all.shape[1]
    try:
        noise_root = np.linalg.cholesky(0.5 * (noise + noise.T))
    except np.linalg.LinAlgError:
        raise SquareRootUpdateError("measurement_noise must be positive definite for the QR update.") from None
    columns = np.hstack([dz_all, dx_all]).T  # (m + n) x N, columns [dz_i; dx_i]
    positive = np.hstack([np.vstack([noise_root, np.zeros((n, m))]),
                          columns[:, wc > 0.0] * np.sqrt(wc[wc > 0.0])])
    root = np.linalg.qr(positive.T, mode="r").T  # lower triangular, root root^T = G+ G+^T
    negative = columns[:, wc < 0.0] * np.sqrt(-wc[wc < 0.0])
    if negative.shape[1] == 0:
        return root
    v, s, _ = np.linalg.svd(solve_triangular(root, negative, lower=True), full_matrices=False)
    if not np.all(np.isfinite(s)) or s[0] >= 1.0:
        raise SquareRootUpdateError(
            f"the sigma-point joint covariance [[S, Pzx], [Pxz, Pxx]] is not positive definite (largest "
            f"negative-weight ratio {s[0]:.3e} >= 1): the negative weights outweigh the positive ones and R.")
    shrink = s**2 / (1.0 + np.sqrt((1.0 - s) * (1.0 + s)))
    return root - (root @ v) * shrink @ v.T


def qr_measurement_update(
    sqrt_p: ArrayLike,
    state_deviations: ArrayLike,
    measurement_deviations: ArrayLike,
    weights: ArrayLike,
    measurement_noise: ArrayLike,
) -> NDArray[np.float64]:
    """Lower-triangular factor ``B`` of ``P+ = Pxx - Pxz S^-1 Pzx`` by one QR of the sigma-point array.

    ``sqrt_p``: prior factor ``L`` (n x n, lower triangular); the sigma points must reproduce ``L L^T``
    (:data:`SIGMA_POINT_MOMENT_TOLERANCE`). ``state_deviations``: ``dx_i`` (N x n). ``measurement_deviations``:
    ``dz_i`` of the accepted components (N x m). ``weights``: covariance weights ``wc_i`` (N).
    ``measurement_noise``: the ``R`` of those components that the filter put in ``S`` (m x m). The diagonal of ``B``
    is non-negative. Raises :class:`SquareRootUpdateError` on the refusals listed in the module docstring.
    """
    lower, dx_all, dz_all, wc, noise = _checked_inputs(sqrt_p, state_deviations, measurement_deviations,
                                                       weights, measurement_noise)
    _check_moment(lower, dx_all, wc)
    m = noise.shape[0]
    post_array = np.linalg.qr(_joint_factor(noise, dx_all, dz_all, wc).T, mode="r").T
    factor = post_array[m:, m:]
    factor = factor * np.where(np.diag(factor) < 0.0, -1.0, 1.0)
    if not np.all(np.isfinite(factor)):
        raise SquareRootUpdateError("QR measurement update result is not finite.")
    return factor
