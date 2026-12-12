"""How many digits of its covariance a finished Kalman filter run has lost to round-off.

The monitor reads the stored history of a run; it changes nothing in the filters. With ``P-`` the predicted
covariance, ``P+`` the updated one, ``S`` the innovation covariance, ``R`` the measurement noise and
``eps = 2^-52``:

* ``prediction_loss = eps max_i P_ii (P^-1)_ii`` of a stored covariance ``P``. A direction whose variance is ``1/nu``
  of the diagonal is stored with a relative error of about ``eps nu``; no later step recovers it. The idea is that of
  ADR-0486 of Stats-Lab (github.com/ayberkdt/Stats-Lab); no code is copied.
* ``update_loss = eps rho`` with ``rho`` the largest eigenvalue of ``R^-1 S``. From
  ``(P+)^-1 = (P-)^-1 + H^T R^-1 H`` the eigenvalues of ``P- (P+)^-1 = I + P- H^T R^-1 H`` other than 1 are those of
  ``I + R^-1 H P- H^T = R^-1 S``, so ``rho`` is the largest factor by which the update reduces the variance of any
  direction. A form that subtracts ``K S K^T`` from ``P-`` loses about ``eps rho``.

The loss estimate of a run is the running maximum over its steps of the term that governs its covariance form:

* ``"joseph"`` (``ekf.ekf_update``): the larger ``prediction_loss`` of ``P-`` and ``P+``. ``eps rho >= 1`` means that
  ``S`` no longer holds ``R``; what that costs shows in ``P+``, so it needs no rule of its own (EU M7 had one, which
  raised false alarms);
* ``"downdate"`` (the Cholesky downdates of ``filters.square_root_ukf_update``): ``update_loss``;
* ``"qr"`` (``covariance_update="qr"``, one orthogonal triangularisation, ``sqrt_update.qr_measurement_update``):
  the larger of ``prediction_loss`` of ``P+`` and ``sqrt(eps update_loss) = eps sqrt(rho)``. The array form never
  subtracts ``K S K^T``, so it does not lose ``eps rho``; a factor carries the square root of the covariance's
  condition (Kaminski, Bryson & Schmidt 1971, key ``kaminski1971``). ``P-`` is not used: its loss does not reach
  ``P+`` (docs/validation/eu-m7-qr-conditioning-2026-12-13.md).

An estimate is a relative variance error, dimensionless, and an order of magnitude, not a bound
(docs/validation/eu-m7b-kalman-conditioning-2026-12-11.md). It covers round-off in the covariance only: not model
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
    UnscentedTransformConfig,
    _position_measurement_covariance,
    _range_rate_measurement_covariance,
)

__all__ = ["DEGRADED_TOLERANCE", "ConditioningError", "KalmanConditioning", "ekf_conditioning",
           "kalman_conditioning", "prediction_loss", "ukf_conditioning", "update_loss"]

_EPS = float(np.finfo(np.float64).eps)

#: A step is degraded above this loss estimate (relative variance error). Predeclared for EU M7 and EU M7b
#: (studies/phase17/configs/eu_m7b_kalman_conditioning_predeclaration.json).
DEGRADED_TOLERANCE = 1e-4


class ConditioningError(LunarODError, ValueError):
    """The history is malformed, or the run does not store what the monitor needs."""


@dataclass(frozen=True)
class KalmanConditioning:
    """Loss estimates of one run, one entry per update.

    ``predicted_loss`` and ``updated_loss`` are the ``prediction_loss`` of ``P-`` and ``P+``; a form that does not use
    one holds None (``"downdate"`` neither, ``"qr"`` ``P-``). ``loss_estimate`` is the running maximum described in
    the module docstring and ``degraded_steps`` the updates where it exceeds ``tolerance``.
    """

    form: Literal["joseph", "downdate", "qr"]
    predicted_loss: NDArray[np.float64] | None
    updated_loss: NDArray[np.float64] | None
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


def prediction_loss(covariances: ArrayLike) -> NDArray[np.float64]:
    """``eps max_i P_ii (P^-1)_ii`` per step; infinite where ``P`` is not numerically positive definite."""
    out = []
    for p in _square_history(covariances, "covariances"):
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
    updated_covariances: ArrayLike | None = None,
    *,
    accepted: ArrayLike | None = None,
    covariance_update: Literal["downdate", "qr"] = "downdate",
    tolerance: float = DEGRADED_TOLERANCE,
) -> KalmanConditioning:
    """Loss estimates of one run from its stored history, for any model.

    With ``predicted_covariances`` and ``updated_covariances`` the run is judged as a Joseph-form filter, without
    both as a square-root filter. ``covariance_update`` names the square-root update as in
    ``filters.UnscentedTransformConfig``: ``"downdate"`` takes neither covariance, ``"qr"`` takes
    ``updated_covariances`` only. A step with ``accepted`` False changed no covariance, so its ``update_loss`` is
    that of ``rho = 1``.
    """
    if not tolerance > 0.0:
        raise ConditioningError("tolerance must be positive.")
    if covariance_update not in ("downdate", "qr"):
        raise ConditioningError("covariance_update must be 'downdate' or 'qr'.")
    update = update_loss(innovation_covariances, measurement_noise)
    if accepted is not None:
        used = np.asarray(accepted, dtype=bool)
        if used.shape != update.shape:
            raise ConditioningError("accepted needs one entry per update.")
        update = np.where(used, update, _EPS)
    if covariance_update == "qr":
        return _qr_conditioning(update, predicted_covariances, updated_covariances, float(tolerance))
    if (predicted_covariances is None) != (updated_covariances is None):
        raise ConditioningError("the Joseph form needs both predicted_covariances and updated_covariances.")
    if predicted_covariances is None:
        return KalmanConditioning("downdate", None, None, update, np.maximum.accumulate(update), float(tolerance))
    predicted, updated = prediction_loss(predicted_covariances), prediction_loss(updated_covariances)
    if predicted.shape != update.shape or updated.shape != update.shape:
        raise ConditioningError("every history needs one matrix per update.")
    estimate = np.maximum.accumulate(np.maximum(predicted, updated))
    return KalmanConditioning("joseph", predicted, updated, update, estimate, float(tolerance))


def _qr_conditioning(update, predicted_covariances, updated_covariances, tolerance):
    """The ``"qr"`` form: ``P+`` and ``eps sqrt(rho)``; see the module docstring."""
    if predicted_covariances is not None or updated_covariances is None:
        raise ConditioningError("covariance_update='qr' takes updated_covariances and no predicted_covariances.")
    updated = prediction_loss(updated_covariances)
    if updated.shape != update.shape:
        raise ConditioningError("every history needs one matrix per update.")
    estimate = np.maximum.accumulate(np.maximum(updated, np.sqrt(_EPS * update)))
    return KalmanConditioning("qr", None, updated, update, estimate, tolerance)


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
    return kalman_conditioning(result.innovation_covariances, noise, result.predicted_covariances, result.covariances,
                               accepted=result.accepted_updates, tolerance=tolerance)


def ukf_conditioning(
    result: LunarUKFResult,
    obs_data: ArrayLike,
    pass_geo,
    *,
    config: UnscentedTransformConfig | None = None,
    measurement_type: str | None = None,
    tolerance: float = DEGRADED_TOLERANCE,
) -> KalmanConditioning:
    """Loss estimates of a finished ``run_lunar_ukf`` run with ``covariance_form="square_root"`` (the default).

    Pass the ``config`` of the run again: the result does not say which update it used, and its
    ``covariance_update`` selects the ``"downdate"`` or ``"qr"`` estimate. :class:`ConditioningError` is raised
    when adaptive or robust scaling changed ``R``, or when a component gate used only a part of a measurement: the
    run does not store the ``R`` that was effective then. ``covariance_form="standard"`` is outside this function.
    """
    if np.any(result.measurement_noise_scales != 1.0) or np.any(result.robust_component_weights != 1.0):
        raise ConditioningError("adaptive or robust measurement noise changed R; the effective R is not stored.")
    if np.any(result.accepted_updates & ~np.all(result.accepted_components, axis=1)):
        raise ConditioningError("a component gate used a part of a measurement; its effective R is not stored.")
    noise = _measurement_noise(result, obs_data, pass_geo, measurement_type)
    update_form = (config or UnscentedTransformConfig()).covariance_update
    updated = result.covariances if update_form == "qr" else None
    return kalman_conditioning(result.innovation_covariances, noise, None, updated, accepted=result.accepted_updates,
                               covariance_update=update_form, tolerance=tolerance)
