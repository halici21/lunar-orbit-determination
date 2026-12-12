"""WP4.12 core: the handover rule, the gates and the verdict.

Predeclaration: ``studies/phase17/configs/wp4_12_ieks_start_predeclaration.json``.
Pure linear algebra and statistics. No SPICE, no file access, no production change.
The nonlinearity index adapts the curvature idea of Bates and Watts (1980), "Relative Curvature
Measures of Nonlinearity", JRSS B 42(1), key ``bates1980``; the form used here is this study's own.
"""
from __future__ import annotations

from collections.abc import Callable, Iterator, Mapping
from typing import Any

import numpy as np
from numpy.typing import NDArray
from scipy import stats

from wp4_10_handoff_core import scaled_cholesky

__all__ = ["cost_limit", "future_nonlinearity", "principal_directions", "rms_ratio", "verdict", "window_sizes"]

FloatArray = NDArray[np.float64]
COST_TAIL = 1e-6        # false alarm of the fit test per window; predeclared


def window_sizes(t_s: FloatArray, step_s: float, left_min: int) -> Iterator[int]:
    """Number of observations in each window, in time order of growth.

    ``t_s`` is sorted. The window grows by ``step_s`` from the first observation. A step without
    new observations is skipped. The growth stops when fewer than ``left_min`` observations remain.
    """
    previous, step = 0, 1
    while previous < t_s.size:
        count = int(np.searchsorted(t_s, t_s[0] + step * step_s, side="right"))
        if t_s.size - count < left_min:
            return
        if count > previous:
            yield count
            previous = count
        step += 1


def cost_limit(measurements: int) -> float:
    """Largest accepted MAP cost (chi-square units) of a window with that many scalar measurements."""
    return float(stats.chi2.isf(COST_TAIL, measurements))


def principal_directions(covariance: FloatArray) -> FloatArray:
    """Columns d_i with sum d_i d_i' = P: one-sigma axes of the correlation matrix, in state units."""
    sigma = np.sqrt(np.diag(covariance))
    values, vectors = np.linalg.eigh(covariance / np.outer(sigma, sigma))
    return np.asarray(sigma[:, None] * vectors * np.sqrt(np.maximum(values, 0.0)))


def future_nonlinearity(
    predicted: Callable[[FloatArray], FloatArray], design: FloatArray, covariance: FloatArray
) -> float:
    """Bias, in posterior sigmas, that second-order measurement terms leave in a linear update.

    ``predicted(d)`` gives the whitened predicted measurements for the state offset ``d``,
    ``design`` its derivative at zero and ``covariance`` the state covariance. For each principal
    one-sigma direction the second-order term s is projected with Q1, the measurement rows of the
    thin Q factor of [H; P^(-1/2)]; |Q1' s| is the resulting shift in posterior sigmas.
    The value does not depend on the units or on a linear change of the state coordinates of H and P.
    """
    root = scaled_cholesky(covariance)
    q, _ = np.linalg.qr(np.vstack([design @ root, np.eye(root.shape[0])]))      # [H; P^-1/2] times the root of P
    q1, centre = q[: design.shape[0]], predicted(np.zeros(root.shape[0]))
    return max(float(np.linalg.norm(q1.T @ (0.5 * (predicted(d) + predicted(-d)) - centre)))
               for d in principal_directions(covariance).T)


def rms_ratio(position: FloatArray, reference: FloatArray, *, seed: int, resamples: int = 10000) -> dict[str, float]:
    """RMS position error over that of the reference, with the 97.5 % upper bound of a paired bootstrap."""
    squares = np.column_stack([position, reference]) ** 2
    draws = np.random.default_rng(seed).integers(0, len(squares), (resamples, len(squares)))
    means = squares[draws].mean(axis=1)
    return {"ratio": float(np.sqrt(squares[:, 0].mean() / squares[:, 1].mean())),
            "upper_97.5": float(np.quantile(np.sqrt(means[:, 0] / means[:, 1]), 0.975))}


def verdict(passes: Mapping[str, bool], setup_valid: bool) -> str:
    """Predeclared verdict from the two candidates; an invalid setup decides first."""
    if not setup_valid:
        return "INVALID_SETUP"
    ekf, srukf = passes["WARM_EKF"], passes["WARM_SRUKF"]
    if ekf and srukf:
        return "QUALIFIED_BOTH"
    return "QUALIFIED_EKF" if ekf else "QUALIFIED_SRUKF" if srukf else "NOT_QUALIFIED"
