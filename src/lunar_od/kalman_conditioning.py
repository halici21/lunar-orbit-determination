"""How many digits of its covariance a finished Kalman filter run has lost to round-off.

The monitor reads the stored history of a run; it changes nothing in the filters. With ``P-`` the predicted
covariance, ``S`` the innovation covariance, ``R`` the measurement noise and ``eps = 2^-52``:

* ``prediction_loss = eps max_i P-_ii (P-^-1)_ii``. A direction whose variance is ``1/nu`` of the diagonal is
  stored with a relative error of about ``eps nu``; no later step recovers it. The idea is that of ADR-0486 of
  Stats-Lab (github.com/ayberkdt/Stats-Lab); no code is copied.
* ``update_loss = eps rho`` with ``rho`` the largest eigenvalue of ``R^-1 S``. From
  ``(P+)^-1 = (P-)^-1 + H^T R^-1 H`` the eigenvalues of ``P- (P+)^-1 = I + P- H^T R^-1 H`` other than 1 are those of
  ``I + R^-1 H P- H^T = R^-1 S``, so ``rho`` is the largest factor by which the update reduces the variance of any
  direction. A form that subtracts ``K S K^T`` from ``P-`` loses about ``eps rho``.

The loss estimate of a run is the running maximum over its steps of the term that governs its covariance form:

* ``"joseph"`` (``ekf.ekf_update``): ``prediction_loss``; infinite from the first step with ``eps rho >= 1``, where
  ``S`` no longer holds ``R``. What an update loses shows in the next ``P-``, so the last update of a run is not
  covered; ``prediction_loss`` of its updated covariance gives that part;
* ``"downdate"`` (the Cholesky downdates of ``filters.square_root_ukf_update``): ``update_loss``.

An estimate is a relative variance error, dimensionless, and an order of magnitude, not a bound. Study EU M7 is a
FAIL: no loss was missed in 500 cases, but the infinite-loss rule of the ``"joseph"`` form raised 2 false alarms
(docs/validation/eu-m7-kalman-conditioning-2026-12-11.md). It covers round-off in the covariance only: not model
error, linearisation error or a wrong ``Q`` or ``R``.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.ekf import LunarEKFResult
from lunar_od.exceptions import LunarODError
from lunar_od.filters import (
    LunarUKFResult,
    _position_measurement_covariance,
    _range_rate_measurement_covariance,
)

__all__ = ["DEGRADED_TOLERANCE", "ConditioningError", "KalmanConditioning", "ekf_conditioning",
           "kalman_conditioning", "prediction_loss", "ukf_conditioning", "update_loss"]

_EPS = float(np.finfo(np.float64).eps)

#: A step is degraded above this loss estimate (relative variance error). Predeclared for EU M7
#: (studies/phase17/configs/eu_m7_kalman_conditioning_predeclaration.json).
DEGRADED_TOLERANCE = 1e-4


class ConditioningError(LunarODError, ValueError):
    """The history is malformed, or the run does not store what the monitor needs."""


@dataclass(frozen=True)
class KalmanConditioning:
    """Loss estimates of one run, one entry per update.

    ``prediction_loss`` is None for the ``"downdate"`` form, which does not use it. ``loss_estimate`` is the
    running maximum described in the module docstring and ``degraded_steps`` the updates where it exceeds
    ``tolerance``.
    """

    form: Literal["joseph", "downdate"]
    prediction_loss: NDArray[np.float64] | None
    update_loss: NDArray[np.float64]
    loss_estimate: NDArray[np.float64]
    tolerance: float

    @property
    def degraded_steps(self) -> tuple[int, ...]:
        return tuple(int(k) for k in np.flatnonzero(self.loss_estimate > self.tolerance))


def _square_history(values, name, shape=None):
    array = np.asarray(values, dtype=float)
    if array.ndim != 3 or array.shape[1] != array.shape[2] or array.shape[0] == 0:
        raise ConditioningError(f"{name} must be N x n x n with N > 0.")
    if shape is not None and array.shape != shape:
        raise ConditioningError(f"{name} has shape {array.shape}, expected {shape}.")
    if not np.all(np.isfinite(array)):
        raise ConditioningError(f"{name} contains values that are not finite.")
    return array


def prediction_loss(predicted_covariances: ArrayLike) -> NDArray[np.float64]:
    """``eps max_i P-_ii (P-^-1)_ii`` per step; infinite where ``P-`` is not numerically positive definite."""
    out = []
    for p in _square_history(predicted_covariances, "predicted_covariances"):
        variance = np.diag(p)
        if np.any(variance <= 0.0):
            out.append(np.inf)
            continue
        sigma = np.sqrt(variance)
        try:
            root = np.linalg.inv(np.linalg.cholesky(p / np.outer(sigma, sigma)))
            out.append(_EPS * float(np.max(np.sum(root**2, axis=0))))
        except np.linalg.LinAlgError:
            out.append(np.inf)
    return np.asarray(out)


def update_loss(innovation_covariances: ArrayLike, measurement_noise: ArrayLike) -> NDArray[np.float64]:
    """``eps`` times the largest eigenvalue of ``R^-1 S`` per step."""
    s = _square_history(innovation_covariances, "innovation_covariances")
    r = _square_history(measurement_noise, "measurement_noise", s.shape)
    try:
        root = np.linalg.inv(np.linalg.cholesky(r))
    except np.linalg.LinAlgError:
        raise ConditioningError("measurement_noise must be positive definite.") from None
    whitened = root @ s @ np.swapaxes(root, 1, 2)
    return _EPS * np.linalg.eigvalsh(0.5 * (whitened + np.swapaxes(whitened, 1, 2)))[:, -1]


def kalman_conditioning(
    innovation_covariances: ArrayLike,
    measurement_noise: ArrayLike,
    predicted_covariances: ArrayLike | None = None,
    *,
    accepted: ArrayLike | None = None,
    tolerance: float = DEGRADED_TOLERANCE,
) -> KalmanConditioning:
    """Loss estimates of one run from its stored history, for any model.

    With ``predicted_covariances`` the run is judged as a Joseph-form filter, without them as a square-root
    filter that updates by Cholesky downdates. A step with ``accepted`` False changed no covariance, so its
    ``update_loss`` is that of ``rho = 1``.
    """
    if not tolerance > 0.0:
        raise ConditioningError("tolerance must be positive.")
    update = update_loss(innovation_covariances, measurement_noise)
    if accepted is not None:
        used = np.asarray(accepted, dtype=bool)
        if used.shape != update.shape:
            raise ConditioningError("accepted needs one entry per update.")
        update = np.where(used, update, _EPS)
    if predicted_covariances is None:
        return KalmanConditioning("downdate", None, update, np.maximum.accumulate(update), float(tolerance))
    prediction = prediction_loss(predicted_covariances)
    if prediction.shape != update.shape:
        raise ConditioningError("predicted_covariances and innovation_covariances need one matrix per update.")
    step = np.where(update >= 1.0, np.inf, prediction)
    return KalmanConditioning("joseph", prediction, update, np.maximum.accumulate(step), float(tolerance))


def _measurement_noise(result, obs_data, pass_geo, measurement_type):
    """The ``R`` that the filter used for each update."""
    kind = (measurement_type or pass_geo.measurement_type).lower()
    builders = {"position": _position_measurement_covariance, "range_rate": _range_rate_measurement_covariance}
    if kind not in builders:
        raise ConditioningError("measurement_type must be 'position' or 'range_rate'.")
    obs = np.asarray(obs_data, dtype=float)
    return np.array([builders[kind](obs[i], pass_geo) for i in result.obs_indices])


def ekf_conditioning(
    result: LunarEKFResult,
    obs_data: ArrayLike,
    pass_geo,
    *,
    measurement_type: str | None = None,
    tolerance: float = DEGRADED_TOLERANCE,
) -> KalmanConditioning:
    """Loss estimates of a finished ``run_lunar_ekf`` run; pass its observations and geometry again."""
    noise = _measurement_noise(result, obs_data, pass_geo, measurement_type)
    return kalman_conditioning(result.innovation_covariances, noise, result.predicted_covariances,
                               accepted=result.accepted_updates, tolerance=tolerance)


def ukf_conditioning(
    result: LunarUKFResult,
    obs_data: ArrayLike,
    pass_geo,
    *,
    measurement_type: str | None = None,
    tolerance: float = DEGRADED_TOLERANCE,
) -> KalmanConditioning:
    """Loss estimates of a finished ``run_lunar_ukf`` run with ``covariance_form="square_root"`` (the default).

    :class:`ConditioningError` is raised when adaptive or robust scaling changed ``R``, or when a component gate
    used only a part of a measurement: the run does not store the ``R`` that was effective then. The result does
    not say which covariance form it used; ``covariance_form="standard"`` is outside this function.
    """
    if np.any(result.measurement_noise_scales != 1.0) or np.any(result.robust_component_weights != 1.0):
        raise ConditioningError("adaptive or robust measurement noise changed R; the effective R is not stored.")
    if np.any(result.accepted_updates & ~np.all(result.accepted_components, axis=1)):
        raise ConditioningError("a component gate used a part of a measurement; its effective R is not stored.")
    noise = _measurement_noise(result, obs_data, pass_geo, measurement_type)
    return kalman_conditioning(result.innovation_covariances, noise, accepted=result.accepted_updates,
                               tolerance=tolerance)
