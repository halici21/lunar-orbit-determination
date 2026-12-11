"""Rauch-Tung-Striebel smoother for a finished sigma-point (UKF or cubature) filter run.

The filters in ``lunar_od.filters`` store the filtered states and covariances only. This module redraws the
sigma points of every filtered epoch with the filter's own point rule, propagates them once more and runs the
backward pass of Sarkka (2008, IEEE Trans. Automatic Control 53(3), 845-849, DOI 10.1109/TAC.2008.919531; key
``sarkka2008``). The filter itself is not changed.

With ``X_i`` drawn from ``(x_k, P_k)``, ``Y_i = f(X_i)``, weights ``wm``, ``wc``, process noise ``Q`` and
covariance inflation ``c`` (1 unless the filter used it)::

    m  = sum wm_i Y_i            dX_i = X_i - x_k            dY_i = Y_i - m
    Pm = c (sum wc_i dY_i dY_i^T + Q)                        C = sum wc_i dX_i dY_i^T
    D  = C Pm^-1                                             xs_k = x_k + D (xs_{k+1} - m)
    Ps_k = sum wc_i (dX_i - D dY_i)(dX_i - D dY_i)^T + D (Pm - sum wc_i dY_i dY_i^T + Ps_{k+1}) D^T

The last line equals the textbook ``P_k + D (Ps_{k+1} - Pm) D^T`` but does not subtract the covariances of two
epochs, so it stays positive semidefinite when all weights are non-negative. The degree-5 cubature rule has
negative weights for more than 4 states; a smoothed covariance that is not positive definite raises
:class:`SmootherError`.

Units are those of the filter run (SI); times are the TDB seconds of the run's ``t_update_s``. The smoother
assumes the models of the filter: it cannot see an error in the force model, ``Q`` or ``R``. For a new solution
``ekf.run_lunar_iterated_smoother`` stays the recommended smoother: in no test of the EU M6 study was it
significantly worse, and it was up to 0.19 m better at the first epoch
(docs/validation/eu-m6-sigma-point-smoother-2026-12-11.md).
"""
from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.dynamics import propagate_state
from lunar_od.exceptions import LunarODError
from lunar_od.filters import (
    LunarUKFResult,
    UKFAdaptiveConfig,
    UnscentedTransformConfig,
    _coerce_process_noise,
    _discretize_process_noise,
    _measurement_context,
    _measurement_residual,
    _resolve_ukf_bias_config,
    _scaled_process_noise,
    _symmetrize,
    sigma_points,
    unscented_mean_and_covariance,
)
from lunar_od.propagation_contract import resolve_profile

__all__ = ["SigmaPointSmootherResult", "SmootherError", "sigma_point_rts_smooth", "smooth_lunar_ukf"]

Transition = Callable[[NDArray[np.float64]], ArrayLike]

#: Largest accepted difference between a stored and a recomputed predicted measurement (in innovation sigma) and
#: innovation covariance (relative). Same options reproduce the filter to 5e-9 (cubature5) and 1e-15 (other
#: rules); a 1 % error of q on a 6 min arc gives 4e-6 or more (tests/test_sigma_point_smoother.py).
MISMATCH_LIMIT = 1e-6

_UKF_OPTIONS = frozenset({
    "measurement_type", "bias_mode", "process_noise", "process_noise_model", "covariance_form", "adaptive_config",
    "config", "rtol", "atol", "j2_moon", "srp", "propagation_profile"})
_REFUSED_OPTIONS = ("solve_for_k_srp", "dmc", "frozen_state_indices", "regularization_std_by_state",
                    "fast_sigma_propagator", "use_stm_linearization")


class SmootherError(LunarODError, ValueError):
    """The filter run cannot be smoothed, or the given options are not those of the run."""


@dataclass(frozen=True)
class SigmaPointSmootherResult:
    """Smoothed history at the filter's update epochs.

    Row ``k`` of ``predicted_states`` and ``predicted_covariances`` describes the step from update ``k - 1`` to
    update ``k``; row 0 is not computed and holds NaN. ``gains[k]`` is ``D`` of the step from ``k`` to ``k + 1``;
    the last row is zero. The last smoothed row equals the last filtered row.
    """

    state_estimates: NDArray[np.float64]
    covariances: NDArray[np.float64]
    predicted_states: NDArray[np.float64]
    predicted_covariances: NDArray[np.float64]
    gains: NDArray[np.float64]


def _predict(x, p, transition, q, config, inflation):
    """The filter's prediction: ``(dX, dY, wc, m, sum wc dY dY^T, Pm)`` in the notation of the module docstring."""
    points, wm, wc = sigma_points(x, p, config)
    propagated = np.asarray([transition(point) for point in points], dtype=float)
    mean, spread = unscented_mean_and_covariance(propagated, wm, wc)
    predicted = inflation * (spread if q is None else spread + np.asarray(q, dtype=float))
    return points - x, propagated - mean, wc, mean, spread, predicted


def _backward_step(x, p, xs_next, ps_next, transition, q, config, inflation):
    """One backward step; returns ``(xs, Ps, m, Pm, D)`` in the notation of the module docstring."""
    d_x, d_y, wc, mean, spread, predicted = _predict(x, p, transition, q, config, inflation)
    cross = (d_x.T * wc) @ d_y
    gain = np.linalg.solve(predicted, cross.T).T
    rest = d_x - d_y @ gain.T
    smoothed = (rest.T * wc) @ rest + gain @ (predicted - spread + ps_next) @ gain.T
    return x + gain @ (xs_next - mean), _symmetrize(smoothed), mean, predicted, gain


def _require_positive_definite(covariance, k):
    sigma = np.sqrt(np.clip(np.diag(covariance), 0.0, None))
    try:
        if not np.all(np.isfinite(covariance)) or np.any(sigma == 0.0):
            raise np.linalg.LinAlgError
        np.linalg.cholesky(covariance / np.outer(sigma, sigma))
    except np.linalg.LinAlgError:
        raise SmootherError(f"the smoothed covariance of update {k} is not positive definite.") from None


def sigma_point_rts_smooth(
    filtered_states: ArrayLike,
    filtered_covariances: ArrayLike,
    transitions: Sequence[Transition | None],
    process_noise: Sequence[ArrayLike | None],
    *,
    config: UnscentedTransformConfig | None = None,
    covariance_inflation: float = 1.0,
) -> SigmaPointSmootherResult:
    """Backward pass over a filtered history, for any model.

    ``transitions[k]`` maps a state of update ``k - 1`` to the epoch of update ``k`` and ``process_noise[k]`` is
    the discrete process noise of that step (row 0 is not used). ``transitions[k] is None`` marks two updates at
    one epoch; they share one smoothed solution. ``config`` must be the filter's point rule.
    """
    x = np.asarray(filtered_states, dtype=float)
    p = np.asarray(filtered_covariances, dtype=float)
    if x.ndim != 2 or x.shape[0] == 0 or p.shape != (*x.shape, x.shape[1]):
        raise SmootherError("filtered_states must be N x n with N > 0, and filtered_covariances N x n x n.")
    if len(transitions) != x.shape[0] or len(process_noise) != x.shape[0]:
        raise SmootherError("transitions and process_noise need one entry per filtered state.")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(p))):
        raise SmootherError("the filtered history contains values that are not finite.")
    cfg = config or UnscentedTransformConfig()
    xs, ps, gains = x.copy(), p.copy(), np.zeros_like(p)
    xp, pp = np.full_like(x, np.nan), np.full_like(p, np.nan)
    for k in range(x.shape[0] - 2, -1, -1):
        if transitions[k + 1] is None:
            xs[k], ps[k], xp[k + 1], pp[k + 1], gains[k] = xs[k + 1], ps[k + 1], x[k], p[k], np.eye(x.shape[1])
            continue
        xs[k], ps[k], xp[k + 1], pp[k + 1], gains[k] = _backward_step(
            x[k], p[k], xs[k + 1], ps[k + 1], transitions[k + 1], process_noise[k + 1], cfg, covariance_inflation)
        _require_positive_definite(ps[k], k)
    return SigmaPointSmootherResult(xs, ps, xp, pp, gains)


def _check_options(options):
    unknown = set(options) - _UKF_OPTIONS - set(_REFUSED_OPTIONS)
    if unknown:
        raise TypeError(f"unknown run_lunar_ukf options: {sorted(unknown)}")
    for name in _REFUSED_OPTIONS:
        value = options.get(name)
        unset = value is None or value is False or (hasattr(value, "__len__") and len(value) == 0)
        if not unset:
            raise SmootherError(f"smooth_lunar_ukf does not support a run with {name}.")


def _transitions(times, dynamics, options):
    """The filter's propagation of one sigma point for each interval of ``times``; bias states are constants."""
    tol = {"rtol": options.get("rtol", 1e-11), "atol": options.get("atol", 1e-12)}
    srp = options.get("srp")
    profile = resolve_profile(srp, options.get("propagation_profile"))
    extra = {} if profile is None else profile.propagator_kwargs()

    def step(t0, t1):
        def propagate(x):
            end = propagate_state([t0, t1], x[:6], *dynamics, j2_moon=options.get("j2_moon", 0.0), srp=srp,
                                  **tol, **extra)[-1]
            return np.concatenate([end, x[6:]])
        return propagate

    return [None if t1 == t0 else step(t0, t1) for t0, t1 in zip(times[:-1], times[1:])]


def _process_noise(times, result, options):
    nx = result.state_estimates.shape[1]
    model = options.get("process_noise_model", "discrete")
    q = _coerce_process_noise(options.get("process_noise"), nx, model)
    return [None if h == 0.0 else _scaled_process_noise(_discretize_process_noise(q, h, nx, model), scale)
            for h, scale in zip(np.abs(np.diff(times)), result.process_noise_scales)]


def _reproduction_error(result, k, predicted_state, predicted_covariance, obs, pass_geo, dynamics, options, config):
    """Largest difference between stored and recomputed innovation statistics of update ``k``."""
    kind = (options.get("measurement_type") or pass_geo.measurement_type).lower()
    nx = result.state_estimates.shape[1]
    bias = _resolve_ukf_bias_config(kind, nx, len(pass_geo.stations), options.get("bias_mode"))
    srp = options.get("srp")
    _, r, measure, _, _ = _measurement_context(
        kind, obs[result.obs_indices[k]], pass_geo, *dynamics, options.get("rtol", 1e-11),
        options.get("atol", 1e-12), bias, j2_moon=options.get("j2_moon", 0.0), srp=srp,
        propagation_profile=resolve_profile(srp, options.get("propagation_profile")))
    points, wm, wc = sigma_points(predicted_state, predicted_covariance, config)
    residual = _measurement_residual(kind)
    z, s = unscented_mean_and_covariance([measure(x) for x in points], wm, wc, additive_covariance=r,
                                         residual_fn=residual)
    stored = result.innovation_covariances[k]
    sigma = np.sqrt(np.diag(stored))
    error = float(np.max(np.abs(residual(z, result.predicted_measurements[k])) / sigma))
    if result.measurement_noise_scales[k] != 1.0 or np.any(result.robust_component_weights[k] != 1.0):
        return error  # the stored S belongs to the rescaled R of an adaptive or robust update
    return max(error, float(np.max(np.abs(s - stored) / np.outer(sigma, sigma))))


def _check_reproduction(result, predictions, *model):
    """Raise when the given options do not reproduce the innovations of the updates in ``predictions``."""
    for k, (state, covariance) in predictions.items():
        error = _reproduction_error(result, k, state, covariance, *model)
        if not error <= MISMATCH_LIMIT:
            raise SmootherError(f"the options do not reproduce the filter run: update {k} differs by {error:.3g} "
                                f"(limit {MISMATCH_LIMIT:g}).")


def smooth_lunar_ukf(
    result: LunarUKFResult,
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x0_mci: ArrayLike,
    p0: ArrayLike,
    pass_geo,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    **ukf_options,
) -> SigmaPointSmootherResult:
    """Smooth a finished ``run_lunar_ukf`` run.

    Pass the arguments and options of the filter call again. The innovations of the first update and of the last
    time step are recomputed and compared with the stored ones. The first has the largest covariance and shows a
    different start or point rule; the last has the smallest covariance and shows a different process noise or
    force model. :class:`SmootherError` is raised when one differs, and for options that this smoother does not
    support (K_SRP solve-for, DMC, frozen or regularised states, a caller's propagator, STM linearisation).
    """
    _check_options(ukf_options)
    if result.state_estimates.shape[0] == 0:
        raise SmootherError("the filter run contains no update.")
    inflation = (ukf_options.get("adaptive_config") or UKFAdaptiveConfig()).covariance_inflation
    config = ukf_options.get("config") or UnscentedTransformConfig()
    dynamics = (mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2, get_earth_pos, get_sun_pos)
    times = np.concatenate([np.asarray(t_pass_s, dtype=float).reshape(-1)[:1], result.t_update_s])
    transitions = _transitions(times, dynamics, ukf_options)
    noise = _process_noise(times, result, ukf_options)
    smoothed = sigma_point_rts_smooth(result.state_estimates, result.covariances, transitions, noise,
                                      config=config, covariance_inflation=inflation)
    start = np.asarray(x0_mci, dtype=float).reshape(-1), np.asarray(p0, dtype=float)
    predictions = {0: start}
    if transitions[0] is not None:
        _, _, _, mean, _, predicted = _predict(*start, transitions[0], noise[0], config, inflation)
        predictions[0] = mean, predicted
    advances = np.flatnonzero(np.diff(result.t_update_s)) + 1
    if advances.size:
        k = int(advances[-1])
        predictions[k] = smoothed.predicted_states[k], smoothed.predicted_covariances[k]
    _check_reproduction(result, predictions, np.asarray(obs_data, dtype=float), pass_geo, dynamics, ukf_options, config)
    return smoothed
