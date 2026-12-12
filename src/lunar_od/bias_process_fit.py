"""Sigma and correlation time of a measurement bias, estimated from the post-fit residuals of a batch solution.

Noise model per series (one station, one measurement component): ``e(t) = b(t) + w(t)``. ``b`` is an
Ornstein-Uhlenbeck (first-order Gauss-Markov) process with stationary sigma ``sigma_bias`` and correlation
``exp(-dt / tau_s)``; ``w`` is white with sigma ``sigma_white``. The parameters are common to the series of one call;
the series are independent. Residuals are divided by the station sigma first, so the two sigmas are dimensionless
multiples of it; ``tau_s`` and the times are in seconds, in any uniform time scale.

The orbit fit absorbs a part of the bias, so the residuals look less correlated than the noise was. With the partials
``X`` of the measurements with respect to the estimated state (linearised about the solution), the restricted
likelihood (REML; Patterson & Thompson 1971, key ``patterson1971``; Harville 1974, key ``harville1974``)

    l = -1/2 [(n - p) log 2 pi + log|V| + log|X^T V^-1 X| - log|X^T X| + r^T P r],
    P = V^-1 - V^-1 X (X^T V^-1 X)^-1 X^T V^-1,

is the same for ``r`` and ``r + X beta``. The residuals of a fit with any weights can therefore be used as they are.
``V^-1/2`` is applied by one scalar Kalman filter per series, O(n). The idea to fit the process by its Kalman
likelihood on irregular times is that of ADR-0290 of Stats-Lab (github.com/ayberkdt/Stats-Lab); no code is copied.

* ``bias_process_log_likelihood``: the objective, for ``noise_mle.fit_noise_mle`` and ``noise_mle.profile_likelihood``
  (likelihood-ratio intervals; prefer them to the Wald interval, which is too short on short arcs).
* ``fit_bias_process``: fits the pure bias and the bias plus white noise and tests for the white part. Only the pure
  bias is what ``measurement_correlation_time_s`` of the batch estimators can represent; ``correlation_time_s`` of the
  result is None otherwise.
* ``gls_step``: one generalised-least-squares step from the solution, which gives the state correction and the
  covariance for either noise model without a change in an estimator.

Any other correlated residual, for example from a force-model error, is read as a bias. A ``tau_s`` near or above the
arc length is not identified. Study: docs/validation/eu-m3-bias-process-2026-12-11.md.
"""
from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od.exceptions import LunarODError
from lunar_od.noise_mle import LogLikelihoodFunction, NoiseMLEResult, NoiseParameter, fit_noise_mle
from lunar_od.noise_models import _gauss_markov_links

__all__ = ["BIAS_PROCESS_PARAMETERS", "WHITE_PART_LIMIT", "BiasProcessError", "BiasProcessFit",
           "bias_process_log_likelihood", "fit_bias_process", "gls_step"]

#: Start values and bounds of the fits: sigmas in station sigmas, tau in seconds. Predeclared for EU M3
#: (studies/phase17/configs/eu_m3_bias_process_predeclaration.json).
BIAS_PROCESS_PARAMETERS = (NoiseParameter("sigma_bias", 1.0, 1e-2, 1e2), NoiseParameter("tau_s", 300.0, 3.0, 1e5, "s"),
                           NoiseParameter("sigma_white", 0.5, 1e-3, 1e2))
#: A white part is present above this value of 2 (l_bias+white - l_bias): the 5 % limit of a likelihood-ratio test of
#: one parameter on its bound, chi2_1(0.90) (Self & Liang 1987, key ``self1987``).
WHITE_PART_LIMIT = 2.71


class BiasProcessError(LunarODError, ValueError):
    """The residual series, the partials or the parameters are not usable."""


@dataclass(frozen=True)
class BiasProcessFit:
    """Both fits and the test between them; ``white_part_statistic`` is ``2 (l_bias+white - l_bias)``."""

    bias: NoiseMLEResult
    bias_and_white: NoiseMLEResult
    white_part_statistic: float

    @property
    def white_part_present(self) -> bool:
        return self.white_part_statistic > WHITE_PART_LIMIT

    @property
    def correlation_time_s(self) -> float | None:
        """Value for ``measurement_correlation_time_s``, to use with station sigmas times ``sigma_bias`` of ``bias``.

        None when a white part is present: that setting cannot represent it. Use ``gls_step`` then.
        """
        return None if self.white_part_present else self.bias.estimate["tau_s"]


@dataclass(frozen=True)
class _Series:
    """Checked input: link ``previous[i]`` to the last sample of the same series (-1: none) and the time since then."""

    residuals: NDArray[np.float64]
    partials: NDArray[np.float64]  # orthonormal columns
    to_state: NDArray[np.float64]  # state correction = to_state @ (coefficients of ``partials``)
    previous: NDArray[np.int_]
    dt_s: NDArray[np.float64]


def _series(times_s: ArrayLike, residuals: ArrayLike, partials: ArrayLike | None, groups: ArrayLike | None) -> _Series:
    t, r = np.asarray(times_s, dtype=float), np.asarray(residuals, dtype=float)
    x = np.zeros((r.size, 0)) if partials is None else np.asarray(partials, dtype=float)
    if r.ndim != 1 or t.shape != r.shape or x.ndim != 2 or x.shape[0] != r.size or x.shape[1] >= r.size:
        raise BiasProcessError("need n times, n residuals and an (n, p) matrix of partials with p < n.")
    if not (np.all(np.isfinite(r)) and np.all(np.isfinite(x))):
        raise BiasProcessError("residuals and partials must be finite.")
    try:
        _, previous = _gauss_markov_links(t, groups, 1.0)
    except ValueError as exc:
        raise BiasProcessError(str(exc)) from exc
    scale = np.linalg.norm(x, axis=0)
    if x.shape[1] and (np.any(scale == 0.0) or np.linalg.matrix_rank(x / scale) < x.shape[1]):
        raise BiasProcessError("the partials do not have full column rank: the state is not observable.")
    q, triangle = np.linalg.qr(x / scale)
    to_state = np.linalg.inv(triangle) / scale[:, None]
    return _Series(r, q, to_state, previous, np.where(previous >= 0, t - t[previous], 0.0))


def _noise_parameters(theta: Mapping[str, float]) -> tuple[float, float, float]:
    if not {"sigma_bias", "tau_s"} <= set(theta) <= {"sigma_bias", "tau_s", "sigma_white"}:
        raise BiasProcessError("theta needs sigma_bias and tau_s; sigma_white is optional.")
    sigma_bias, tau, sigma_white = theta["sigma_bias"], theta["tau_s"], theta.get("sigma_white", 0.0)
    if not all(map(math.isfinite, (sigma_bias, tau, sigma_white))) or min(sigma_bias, tau) <= 0.0 or sigma_white < 0.0:
        raise BiasProcessError("sigma_bias and tau_s must be positive and sigma_white not negative.")
    return sigma_bias, tau, sigma_white


def _whiten(series: _Series, theta: Mapping[str, float]) -> tuple[NDArray[np.float64], float]:
    """``V^-1/2 [X, r]`` and ``log|V|`` from one scalar Kalman filter per series (state: the bias)."""
    sigma_bias, tau, sigma_white = _noise_parameters(theta)
    values = np.column_stack([series.partials, series.residuals])
    out, mean, variance = np.empty_like(values), np.empty_like(values), np.empty(len(values))
    log_determinant = 0.0
    for i, (j, dt) in enumerate(zip(series.previous.tolist(), series.dt_s.tolist())):
        if j < 0:
            predicted, p = 0.0, sigma_bias**2
        else:
            rho = math.exp(-dt / tau)
            predicted, p = rho * mean[j], rho**2 * variance[j] - sigma_bias**2 * math.expm1(-2.0 * dt / tau)
        s = p + sigma_white**2
        innovation = values[i] - predicted
        out[i] = innovation / math.sqrt(s)
        mean[i] = predicted + (p / s) * innovation
        variance[i] = p * (sigma_white**2 / s)
        log_determinant += math.log(s)
    return out, log_determinant


def bias_process_log_likelihood(
    times_s: ArrayLike, residuals: ArrayLike, partials: ArrayLike | None = None, groups: ArrayLike | None = None
) -> LogLikelihoodFunction:
    """``theta -> l(theta)``, the restricted log-likelihood of the module docstring.

    ``times_s`` (non-decreasing) and ``residuals`` have one entry per measured value, ``partials`` one row; residuals
    and partials are divided by the station sigma. ``groups`` names the series of each value (default: one series).
    Without ``partials`` this is the ordinary likelihood of a zero-mean series. ``theta`` has the keys ``sigma_bias``,
    ``tau_s`` and optionally ``sigma_white`` (default 0).
    """
    series = _series(times_s, residuals, partials, groups)
    n, p = series.partials.shape

    def evaluate(theta: Mapping[str, float]) -> float:
        whitened, log_determinant = _whiten(series, theta)
        triangle = np.linalg.qr(whitened, mode="r")  # last diagonal element squared = r^T P r
        log_information = 2.0 * float(np.sum(np.log(np.abs(np.diag(triangle)[:p]))))
        quadratic = float(triangle[p, p]) ** 2
        return -0.5 * ((n - p) * math.log(2.0 * math.pi) + log_determinant + log_information + quadratic)

    return evaluate


def fit_bias_process(
    times_s: ArrayLike, residuals: ArrayLike, partials: ArrayLike | None = None, groups: ArrayLike | None = None
) -> BiasProcessFit:
    """Fit the pure bias and the bias plus white noise; arguments as ``bias_process_log_likelihood``."""
    function = bias_process_log_likelihood(times_s, residuals, partials, groups)
    bias = fit_noise_mle(function, BIAS_PROCESS_PARAMETERS[:2])
    both = fit_noise_mle(function, BIAS_PROCESS_PARAMETERS)
    return BiasProcessFit(bias, both, 2.0 * (both.log_likelihood - bias.log_likelihood))


def gls_step(
    times_s: ArrayLike, residuals: ArrayLike, partials: ArrayLike, groups: ArrayLike | None, theta: Mapping[str, float]
) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Correction of the estimated state and its covariance for the noise ``theta``: one step, ``(p,)`` and ``(p, p)``.

    ``dx = (X^T V^-1 X)^-1 X^T V^-1 r`` (Tapley, Schutz & Born 2004, Section 4.3; key ``tapley2004sod``). Add
    ``dx`` to the solution at which residuals and partials were computed; units are those of the state. No prior is
    applied. The covariance does not include the uncertainty of ``theta``.
    """
    series = _series(times_s, residuals, partials, groups)
    whitened, _ = _whiten(series, theta)
    q, triangle = np.linalg.qr(whitened[:, :-1])
    inverse = series.to_state @ np.linalg.inv(triangle)
    return inverse @ (q.T @ whitened[:, -1]), inverse @ inverse.T
