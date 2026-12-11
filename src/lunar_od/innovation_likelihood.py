"""Gaussian log-likelihood of a sequential filter from its stored innovations (prediction-error decomposition).

For a state-space model with Gaussian noise the joint density of the measurements factors into one-step
predictive densities, so with innovation ``nu_k = z_k - z_pred_k`` and innovation covariance ``S_k``

    log p(z_1, ..., z_N) = sum_k log N(nu_k; 0, S_k)
                         = -1/2 sum_k (m_k log(2 pi) + log det S_k + nu_k^T S_k^-1 nu_k)

(Schweppe 1965, Section III; reference key ``schweppe1965``). For a linear-Gaussian model and the exact
Kalman filter the sum is the exact log-likelihood. For the EKF and the UKF it is the filter's
quasi-likelihood: ``nu_k`` and ``S_k`` are the filter's Gaussian approximations.

This module only reads stored histories; it changes no filter. Rules applied to a stored history:

* An update whose components were all rejected by a gate contributes nothing: the filter did not use it.
* An update with some components rejected contributes the marginal density of the accepted components,
  ``N(nu_a; 0, S_aa)``: that is the predictive density of what the filter used.
* The UKF stores ``S_k`` after its data-dependent inflation (adaptive measurement-noise scale, robust
  Student-t/Huber weights). An inflated ``S_k`` depends on ``nu_k`` itself, so the sum is then not a
  Gaussian log-likelihood; ``exact_gaussian`` reports whether any used update was inflated.

Units: the density of ``z`` in the units of the measurement vector (m, m/s or rad); log-likelihoods are
dimensionless only up to that choice, so compare them between runs that use the same measurement units.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.ekf import LunarEKFResult
from lunar_od.exceptions import LunarODError
from lunar_od.filters import LunarUKFResult

__all__ = [
    "InnovationCovarianceError",
    "InnovationLikelihood",
    "ekf_innovation_log_likelihood",
    "gaussian_innovation_log_density",
    "innovation_log_likelihood",
    "ukf_innovation_log_likelihood",
]

_LOG_TWO_PI = math.log(2.0 * math.pi)


class InnovationCovarianceError(LunarODError, ValueError):
    """An innovation covariance is not symmetric positive definite, or an innovation is not finite."""


@dataclass(frozen=True)
class InnovationLikelihood:
    """Log-likelihood of a filter run and how it was formed.

    ``per_update`` has one entry per stored update; an update that contributed nothing holds NaN.
    """

    log_likelihood: float
    per_update: NDArray[np.float64]
    n_updates_used: int
    n_components_used: int
    exact_gaussian: bool

    def __post_init__(self) -> None:
        if self.n_updates_used < 0 or self.n_components_used < self.n_updates_used:
            raise ValueError("component count must be at least the update count, and both non-negative.")


def gaussian_innovation_log_density(innovation: ArrayLike, covariance: ArrayLike) -> float:
    """Return ``log N(nu; 0, S)`` through the Cholesky factor of ``S`` (no explicit inverse).

    Raises :class:`InnovationCovarianceError` when ``S`` is not symmetric positive definite in the
    Cholesky sense or an entry is not finite: no jitter is added and no value is substituted.
    """
    nu = np.asarray(innovation, dtype=float).reshape(-1)
    s = np.asarray(covariance, dtype=float)
    if s.shape != (nu.size, nu.size):
        raise InnovationCovarianceError(f"covariance shape {s.shape} does not match innovation size {nu.size}.")
    if not (np.all(np.isfinite(nu)) and np.all(np.isfinite(s))):
        raise InnovationCovarianceError("innovation or innovation covariance is not finite.")
    # Symmetry to 1e-12 of the largest entry: the filters symmetrize S, so a larger asymmetry is a
    # wrong input, not round-off.
    if not np.allclose(s, s.T, rtol=0.0, atol=1e-12 * max(float(np.max(np.abs(s))), 1e-300)):
        raise InnovationCovarianceError("innovation covariance is not symmetric.")
    try:
        lower = np.linalg.cholesky(s)
    except np.linalg.LinAlgError as exc:
        raise InnovationCovarianceError("innovation covariance is not positive definite.") from exc
    whitened = np.linalg.solve(lower, nu)
    log_det = 2.0 * float(np.sum(np.log(np.diag(lower))))
    return -0.5 * (nu.size * _LOG_TWO_PI + log_det + float(whitened @ whitened))


def innovation_log_likelihood(
    innovations: ArrayLike,
    innovation_covariances: ArrayLike,
    accepted_components: ArrayLike,
    *,
    inflated_updates: ArrayLike | None = None,
) -> InnovationLikelihood:
    """Sum the predictive log densities of the accepted innovation components.

    ``innovations`` is ``(N, m)``, ``innovation_covariances`` ``(N, m, m)`` and ``accepted_components``
    ``(N, m)`` booleans. ``inflated_updates`` (``(N,)`` booleans) marks updates whose covariance was
    inflated from the data; a used inflated update makes ``exact_gaussian`` false.
    """
    nu = np.asarray(innovations, dtype=float)
    s = np.asarray(innovation_covariances, dtype=float)
    mask = np.asarray(accepted_components, dtype=bool)
    if nu.ndim != 2 or s.shape != (*nu.shape, nu.shape[1]) or mask.shape != nu.shape:
        raise ValueError("expected innovations (N, m), covariances (N, m, m) and accepted mask (N, m).")
    inflated = np.zeros(nu.shape[0], dtype=bool) if inflated_updates is None else np.asarray(inflated_updates, dtype=bool)
    if inflated.shape != (nu.shape[0],):
        raise ValueError("inflated_updates must have one entry per update.")
    per_update = np.full(nu.shape[0], np.nan)
    n_components = 0
    for k in range(nu.shape[0]):
        active = np.flatnonzero(mask[k])
        if active.size == 0:
            continue
        per_update[k] = gaussian_innovation_log_density(nu[k, active], s[k][np.ix_(active, active)])
        n_components += int(active.size)
    used = ~np.isnan(per_update)
    return InnovationLikelihood(
        log_likelihood=float(math.fsum(per_update[used])),
        per_update=per_update,
        n_updates_used=int(np.count_nonzero(used)),
        n_components_used=n_components,
        exact_gaussian=not bool(np.any(inflated & used)),
    )


def ekf_innovation_log_likelihood(result: LunarEKFResult) -> InnovationLikelihood:
    """Innovation log-likelihood of an EKF run; the EKF accepts or rejects whole updates."""
    accepted = np.asarray(result.accepted_updates, dtype=bool)
    mask = np.repeat(accepted[:, None], result.innovations.shape[1], axis=1)
    return innovation_log_likelihood(result.innovations, result.innovation_covariances, mask)


def ukf_innovation_log_likelihood(result: LunarUKFResult) -> InnovationLikelihood:
    """Innovation log-likelihood of a UKF run, flagging updates whose ``S`` was inflated from the data.

    An update counts as inflated when its stored measurement-noise scale differs from 1 or a robust
    component weight differs from 1 (both are exactly 1.0 when the adaptive and robust options are off).
    """
    scales = np.asarray(result.measurement_noise_scales, dtype=float)
    weights = np.asarray(result.robust_component_weights, dtype=float)
    inflated = (scales != 1.0) | np.any(weights != 1.0, axis=1)
    return innovation_log_likelihood(
        result.innovations,
        result.innovation_covariances,
        result.accepted_components,
        inflated_updates=inflated,
    )
