"""Filter solution averaged over the posterior of one process-noise parameter.

``lunar_od.noise_mle`` gives a point estimate of a process-noise spectral density ``q``. A filter that uses
it as if it were exact is overconfident on the arcs where ``q_hat`` is far too small
(docs/validation/eu-m2-noise-mle-2026-12-10.md). This module averages over ``q`` instead. The filter runs
once per value ``q_j`` of a fixed grid; run ``j`` gives the innovation log-likelihood ``l_j``, the state
``x_j`` and the covariance ``P_j``.

* Posterior weights in ``u = log q``: ``w_j`` proportional to ``exp(l_j) p(u_j) d_j``, with ``d_j`` the
  trapezoidal width of grid point ``j``. The prior ``p(u)`` is ``sqrt(q)`` for ``"uniform_sqrt"``, the uniform
  prior on the standard deviation ``sqrt(q)`` that Gelman (2006, Bayesian Analysis 1(3), 515-534; key
  ``gelman2006``) recommends for variance parameters, and 1 for ``"log_uniform"``. ``"uniform_sqrt"`` needs no
  tuned lower limit: its mass vanishes as ``q -> 0``, where the likelihood becomes flat.
* Mixture moments (law of total covariance): ``x = sum w_j x_j``,
  ``P = sum w_j [P_j + (x_j - x)(x_j - x)^T]``. This is the static multiple-model estimator of Magill (1965,
  IEEE Trans. Automatic Control 10(4), 434-439; key ``magill1965``).

Nothing is converted: ``q`` keeps the unit of the caller's grid (m^2/s^3 for the SNC spectral density) and the
states and covariances keep theirs (SI). The posterior is conditional on every other noise parameter.
"""
from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.exceptions import LunarODError

__all__ = ["NoiseMarginalError", "NoisePosterior", "NoisePrior", "marginal_state", "noise_posterior"]

NoisePrior = Literal["uniform_sqrt", "log_uniform"]
_PRIOR_EXPONENT: dict[str, float] = {"uniform_sqrt": 0.5, "log_uniform": 0.0}  # p(u) = exp(exponent * u)


class NoiseMarginalError(LunarODError, ValueError):
    """The grid, the likelihoods or the filter solutions cannot be averaged."""


@dataclass(frozen=True)
class NoisePosterior:
    """Posterior of ``q`` on ``grid`` (the caller's unit); ``weights`` sum to 1."""

    grid: NDArray[np.float64]
    weights: NDArray[np.float64]
    credible_interval_95: tuple[float, float]


def _checked_grid(grid: ArrayLike, log_likelihood: ArrayLike) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    q = np.array(grid, dtype=float)
    ll = np.array(log_likelihood, dtype=float)
    if q.ndim != 1 or q.size < 2 or ll.shape != q.shape:
        raise NoiseMarginalError("grid and log_likelihood must be 1-D, of equal length, with at least 2 points.")
    if not (np.all(np.isfinite(q)) and np.all(q > 0.0) and np.all(np.diff(q) > 0.0)):
        raise NoiseMarginalError("grid must be finite, positive and strictly increasing.")
    if not np.all(np.isfinite(ll)):
        raise NoiseMarginalError("log_likelihood must be finite at every grid point.")
    return q, ll


def noise_posterior(grid: ArrayLike, log_likelihood: ArrayLike, *, prior: NoisePrior = "uniform_sqrt") -> NoisePosterior:
    """Posterior weights of ``q`` on ``grid`` and the equal-tailed 95 % credible interval.

    ``log_likelihood[j]`` is the exact innovation log-likelihood at ``grid[j]``. The grid must cover the
    posterior: check that the first and last weights are negligible. The interval inverts the trapezoidal
    cumulative posterior of ``log q`` with linear interpolation, so it cannot leave the grid.
    """
    if prior not in _PRIOR_EXPONENT:
        raise NoiseMarginalError(f"prior must be one of {tuple(_PRIOR_EXPONENT)}.")
    q, ll = _checked_grid(grid, log_likelihood)
    u = np.log(q)
    log_density = ll + _PRIOR_EXPONENT[prior] * u
    density = np.exp(log_density - np.max(log_density))
    du = np.diff(u)
    width = 0.5 * (np.concatenate([du, [0.0]]) + np.concatenate([[0.0], du]))
    cumulative = np.concatenate([[0.0], np.cumsum(0.5 * du * (density[1:] + density[:-1]))])
    lower, upper = np.interp([0.025, 0.975], cumulative / cumulative[-1], u)
    weights = density * width
    return NoisePosterior(q, weights / np.sum(weights), (math.exp(lower), math.exp(upper)))


def marginal_state(
    weights: ArrayLike, states: ArrayLike, covariances: ArrayLike
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Mean and covariance of the mixture ``sum w_j N(states[j], covariances[j])``.

    Shapes ``(m,)``, ``(m, n)`` and ``(m, n, n)``. The weights must be non-negative and sum to 1; every
    covariance must be symmetric positive definite.
    """
    w, x, p = (np.array(a, dtype=float) for a in (weights, states, covariances))
    if w.ndim != 1 or x.ndim != 2 or x.shape[0] != w.size or p.shape != (w.size, x.shape[1], x.shape[1]):
        raise NoiseMarginalError("need shapes (m,), (m, n) and (m, n, n).")
    if not all(np.all(np.isfinite(a)) for a in (w, x, p)):
        raise NoiseMarginalError("weights, states and covariances must be finite.")
    # 1e-12: round-off of a sum of up to about 1e3 normalised float64 weights
    if np.any(w < 0.0) or abs(float(np.sum(w)) - 1.0) > 1e-12:
        raise NoiseMarginalError("weights must be non-negative and sum to 1.")
    # 1e-9 relative to the largest entry: above the asymmetry of a filter covariance, below any real error
    if np.any(np.abs(p - np.swapaxes(p, 1, 2)) > 1e-9 * np.max(np.abs(p), axis=(1, 2), keepdims=True)):
        raise NoiseMarginalError("covariances must be symmetric.")
    try:
        np.linalg.cholesky(p)
    except np.linalg.LinAlgError as exc:
        raise NoiseMarginalError("every covariance must be positive definite.") from exc
    mean = w @ x
    deviation = x - mean
    covariance = np.einsum("j,jab->ab", w, p) + np.einsum("j,ja,jb->ab", w, deviation, deviation)
    return mean, 0.5 * (covariance + covariance.T)
