"""Degrees of freedom and scale of heavy-tailed measurement noise, estimated from the innovations of a UKF run.

Model per innovation component (one update, one measurement component): ``e = p + s * sigma * t_nu``. ``p`` is the
Gaussian prediction error with variance ``S_ii - R_ii``, ``sigma = sqrt(R_ii)`` is the station sigma and ``t_nu`` is
a Student-t variable with ``nu`` degrees of freedom and unit scale. ``s`` (dimensionless) and ``nu`` are common to all
components of one call; the components are treated as independent. ``S`` must be the innovation covariance before
any inflation from the data: ``robust_ukf_components`` recovers it from a robust run.

A t variable is a Gaussian whose variance is divided by ``x / a``, ``x ~ Gamma(a, 1)``, ``a = nu / 2`` (Lange, Little
& Taylor 1989, Section 2; key ``lange1989``). The density of ``e`` is therefore the one-dimensional integral

    f(e) = int N(e; 0, S_ii - R_ii + s^2 R_ii a / x) Gamma(x; a, 1) dx,

computed with the trapezoidal rule in ``u = log x``. The integrand is smooth and decays double-exponentially for
large ``u`` and exponentially for small ``u``, so the rule converges exponentially (Trefethen & Weideman 2014,
Section 5; key ``trefethen2014``). A t distribution fitted to ``e / sqrt(S_ii)`` instead reads the Gaussian
prediction error as noise and gives ``nu`` too large (EU M4 pilot: 3.36 for 3, 5.66 for 5, 9.06 for 8).

* ``convolved_log_likelihood``: the log-likelihood for given ``s`` and ``nu``.
* ``fit_student_t_dof``: the maximum-likelihood ``s`` and ``nu`` (``noise_mle.fit_noise_mle``), likelihood-ratio
  intervals and the test for heavy tails against the Gaussian limit ``nu = DOF_UPPER``.
* ``likelihood_ratio_statistic``: ``2 (l_max - l_profile(value))`` for one parameter.

The ``robust_student_t_dof`` of ``filters.UKFAdaptiveConfig`` is not changed by this module; the estimate is a
report. The idea to estimate ``nu`` from filter innovations follows ADR-0202 of Stats-Lab (github.com/ayberkdt/
Stats-Lab); no code is copied. Study: docs/validation/eu-m4-student-t-dof-2026-12-12.md.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.optimize import brentq
from scipy.special import gammaln

from lunar_od.exceptions import LunarODError
from lunar_od.filters import LunarUKFResult
from lunar_od.noise_mle import LogLikelihoodFunction, NoiseParameter, check_convergence, fit_noise_mle

__all__ = ["DOF_UPPER", "HEAVY_TAIL_LIMIT", "STUDENT_T_PARAMETERS", "LR_LIMIT_95", "StudentTComponents",
           "StudentTDofError", "StudentTDofFit", "convolved_log_likelihood", "fit_student_t_dof",
           "likelihood_ratio_statistic", "robust_ukf_components"]

#: Start values and bounds of ``s`` and ``nu``; ``nu = 1000`` is the Gaussian limit. Predeclared for EU M4
#: (studies/phase17/configs/eu_m4_student_t_dof_predeclaration.json).
STUDENT_T_PARAMETERS = (NoiseParameter("s", 1.0, 0.05, 20.0), NoiseParameter("nu", 6.0, 0.5, 1000.0))
DOF_UPPER = 1000.0
#: Heavy tails are present above this value of 2 (l_max - l(nu = DOF_UPPER)): the 1 % limit of a likelihood-ratio
#: test of one parameter on its bound, chi2_1(0.98) = 5.4119 (Self & Liang 1987, key ``self1987``; scipy.stats.chi2).
HEAVY_TAIL_LIMIT = 5.411894431054336
#: chi2_1(0.95) (scipy.stats.chi2.ppf): a value lies in the 95 % likelihood-ratio interval when its statistic is
#: at most this.
LR_LIMIT_95 = 3.841458820694124
# Trapezoid step in u = log x, relative to min(1, 2.5 sd(u)). 0.12 keeps the rule within 1e-12 of
# scipy.stats.t.logpdf for nu 0.5 to 1000 and within 1.1e-12 of an adaptive quadrature with prediction error, both
# for a sum of three log densities with a 40 sigma value (tests/test_student_t_dof.py).
_STEP_U = 0.12
_MIN_NODES = 81
# Robust weights are clipped at robust_min_component_weight >= 1e-12; recovering S before inflation subtracts
# R (1/w - 1) from S. A relative mismatch of the stored scale above 1e-9 (float64 round-off of 1/w times the
# few operations in filters._relative_covariance_scale is about 1e-15) means the adaptive R scale was also on.
_SCALE_RTOL = 1e-9


class StudentTDofError(LunarODError, ValueError):
    """The innovations, the variances or the filter run are not usable."""


@dataclass(frozen=True)
class StudentTComponents:
    """Flattened innovation components: squared residual over ``R_ii`` (``y2``) and ``(S_ii - R_ii) / R_ii`` (``g``)."""

    y2: NDArray[np.float64]
    g: NDArray[np.float64]

    def __post_init__(self) -> None:
        y2 = np.asarray(self.y2, dtype=float)
        g = np.asarray(self.g, dtype=float)
        if y2.ndim != 1 or y2.shape != g.shape or y2.size == 0:
            raise StudentTDofError("y2 and g must be non-empty 1-D arrays of the same length.")
        if not (np.all(np.isfinite(y2)) and np.all(np.isfinite(g))) or np.any(y2 < 0.0) or np.any(g < 0.0):
            raise StudentTDofError("y2 and g must be finite and non-negative.")

    @classmethod
    def from_residuals(cls, residuals: ArrayLike, prediction_variances: ArrayLike,
                       noise_variances: ArrayLike) -> StudentTComponents:
        """Build from residuals, prediction variances ``S_ii - R_ii`` and noise variances ``R_ii`` (same units)."""
        e = np.asarray(residuals, dtype=float).ravel()
        p = np.asarray(prediction_variances, dtype=float).ravel()
        r = np.asarray(noise_variances, dtype=float).ravel()
        if not (e.shape == p.shape == r.shape) or not np.all(np.isfinite(r)) or np.any(r <= 0.0):
            raise StudentTDofError("residuals and variances must have the same size; noise variances positive.")
        return cls(e * e / r, p / r)


@dataclass(frozen=True)
class StudentTDofFit:
    """Maximum-likelihood ``s`` and ``nu``, 95 % likelihood-ratio intervals and the heavy-tail test.

    An interval end is None when the profile does not cross the limit inside the parameter bounds.
    ``converged`` is the test of ``noise_mle.check_convergence`` (False at a bound). When ``nu`` is on its upper
    bound, ``gaussian_limit_converged`` tells whether ``s`` is converged with ``nu = DOF_UPPER``.
    """

    scale: float
    dof: float
    log_likelihood: float
    gaussian_log_likelihood: float
    gaussian_scale: float
    tail_statistic: float
    heavy_tails: bool
    converged: bool
    dof_at_upper_bound: bool
    gaussian_limit_converged: bool
    scale_interval: tuple[float | None, float | None] | None
    dof_interval: tuple[float | None, float | None] | None


def _nodes(a: float, y2_max_over_s2nu: float) -> NDArray[np.float64]:
    """Trapezoid nodes in u = log x for x ~ Gamma(a, 1); the lower end reaches far enough for the largest value."""
    sd = 1.0 / math.sqrt(a)
    lo = math.log(a) - min(9.0 * sd + 18.0 / a, 60.0) - math.log1p(y2_max_over_s2nu)
    hi = math.log(a) + math.log1p(9.0 * sd + 20.0 / a)
    count = max(_MIN_NODES, int((hi - lo) / (_STEP_U * min(1.0, 2.5 * sd))) + 1)
    return np.linspace(lo, hi, count)


def convolved_log_likelihood(components: StudentTComponents, scale: float, dof: float) -> float:
    """Log-likelihood of ``e = p + scale * sigma * t_dof`` (module docstring), in units of the station sigma.

    The Jacobian of the division by ``sigma`` is left out; it does not depend on ``scale`` or ``dof``.
    """
    if not (math.isfinite(scale) and math.isfinite(dof)) or scale <= 0.0 or dof <= 0.0:
        raise StudentTDofError("scale and dof must be finite and positive.")
    a = 0.5 * dof
    u = _nodes(a, float(np.max(components.y2)) / (scale * scale * dof))
    log_weight = a * u - np.exp(u) - gammaln(a) + math.log(u[1] - u[0])
    variance = components.g[:, None] + scale * scale * a * np.exp(-u)[None, :]
    log_term = log_weight - 0.5 * (np.log(2.0 * math.pi * variance) + components.y2[:, None] / variance)
    peak = log_term.max(axis=1)
    return float(np.sum(peak + np.log(np.exp(log_term - peak[:, None]).sum(axis=1))))


def _objective(components: StudentTComponents) -> LogLikelihoodFunction:
    return lambda theta: convolved_log_likelihood(components, theta["s"], theta["nu"])


def _fixed(components: StudentTComponents, name: str, value: float) -> tuple[LogLikelihoodFunction, NoiseParameter]:
    """Objective with ``name`` fixed at ``value`` and the remaining free parameter."""
    other = next(p for p in STUDENT_T_PARAMETERS if p.name != name)
    function = _objective(components)
    return (lambda theta: function({**theta, name: value})), other


def _profile(components: StudentTComponents, name: str, value: float) -> float:
    function, other = _fixed(components, name, value)
    return fit_noise_mle(function, [other]).log_likelihood


def likelihood_ratio_statistic(components: StudentTComponents, fit: StudentTDofFit, name: str, value: float) -> float:
    """``2 (l_max - l_profile(value))`` for ``name`` in ``("s", "nu")``; the value lies in the 95 % interval when
    this is at most ``LR_LIMIT_95``. ``value`` above ``DOF_UPPER`` for ``nu`` is evaluated at ``DOF_UPPER``."""
    if name not in ("s", "nu"):
        raise StudentTDofError("name must be 's' or 'nu'.")
    value = min(value, DOF_UPPER) if name == "nu" else value
    return 2.0 * (fit.log_likelihood - _profile(components, name, value))


def _interval(components: StudentTComponents, name: str, estimate: float,
              l_max: float) -> tuple[float | None, float | None]:
    """95 % likelihood-ratio interval by root finding on the profile, in log(theta)."""
    parameter = next(p for p in STUDENT_T_PARAMETERS if p.name == name)
    drop = lambda u: 2.0 * (l_max - _profile(components, name, math.exp(u))) - LR_LIMIT_95  # noqa: E731
    ends: list[float | None] = []
    for bound in (math.log(parameter.lower), math.log(parameter.upper)):
        centre = math.log(estimate)
        if abs(bound - centre) < 1e-12 or drop(bound) <= 0.0:
            ends.append(None)
        else:
            ends.append(math.exp(brentq(drop, centre, bound, xtol=1e-6)))
    return ends[0], ends[1]


def fit_student_t_dof(components: StudentTComponents, *, intervals: bool = True) -> StudentTDofFit:
    """Fit ``s`` and ``nu``; test for heavy tails against ``nu = DOF_UPPER`` (limit ``HEAVY_TAIL_LIMIT``)."""
    function = _objective(components)
    fit = fit_noise_mle(function, STUDENT_T_PARAMETERS)
    gaussian_function, scale_parameter = _fixed(components, "nu", DOF_UPPER)
    gaussian = fit_noise_mle(gaussian_function, [scale_parameter])
    l_max = max(fit.log_likelihood, gaussian.log_likelihood)
    scale, dof = fit.estimate["s"], fit.estimate["nu"]
    if gaussian.log_likelihood > fit.log_likelihood:  # the joint search stopped below the Gaussian limit
        scale, dof = gaussian.estimate["s"], DOF_UPPER
    at_upper = dof >= DOF_UPPER * (1.0 - 1e-9)
    limit_ok = at_upper and check_convergence(gaussian_function, [scale_parameter], {"s": scale}).converged
    tail = max(0.0, 2.0 * (l_max - gaussian.log_likelihood))
    return StudentTDofFit(
        scale=scale, dof=dof, log_likelihood=l_max, gaussian_log_likelihood=gaussian.log_likelihood,
        gaussian_scale=gaussian.estimate["s"], tail_statistic=tail, heavy_tails=tail > HEAVY_TAIL_LIMIT,
        converged=bool(fit.converged and not at_upper), dof_at_upper_bound=at_upper,
        gaussian_limit_converged=limit_ok,
        scale_interval=_interval(components, "s", scale, l_max) if intervals else None,
        dof_interval=_interval(components, "nu", dof, l_max) if intervals else None)


def robust_ukf_components(result: LunarUKFResult, measurement_covariances: ArrayLike) -> StudentTComponents:
    """Components of a robust (or plain) UKF run, with ``S`` recovered from before the robust inflation.

    ``measurement_covariances`` (n_updates, m, m) are the nominal ``R`` of each update; they must be diagonal.
    Refused: updates with rejected components (gating), an adaptive measurement-noise scale, non-finite input.
    """
    r = np.asarray(measurement_covariances, dtype=float)
    innovations = np.asarray(result.innovations, dtype=float)
    s_cov = np.asarray(result.innovation_covariances, dtype=float)
    weights = np.asarray(result.robust_component_weights, dtype=float)
    if r.shape != s_cov.shape or innovations.shape != r.shape[:2]:
        raise StudentTDofError("measurement_covariances must have shape (n_updates, m, m) of the run.")
    if not all(np.all(np.isfinite(v)) for v in (r, innovations, s_cov, weights)):
        raise StudentTDofError("the run or the measurement covariances are not finite.")
    r_diag = np.einsum("kii->ki", r)
    if np.any(np.abs(r - r_diag[:, :, None] * np.eye(r.shape[1])) > 0.0) or np.any(r_diag <= 0.0):
        raise StudentTDofError("measurement covariances must be diagonal with positive variances.")
    if not np.all(np.asarray(result.accepted_components, dtype=bool)):
        raise StudentTDofError("the run rejected measurement components (gating); the model does not hold.")
    expected_scale = np.maximum(1.0, np.max(1.0 / weights, axis=1))
    if not np.allclose(result.measurement_noise_scales, expected_scale, rtol=_SCALE_RTOL, atol=0.0):
        raise StudentTDofError("the run used an adaptive measurement-noise scale; S cannot be recovered.")
    prior_s = np.einsum("kii->ki", s_cov) - r_diag * (1.0 / weights - 1.0)
    prediction = prior_s - r_diag
    if np.any(prediction < -_SCALE_RTOL * prior_s):  # S_ii below R_ii: the R given is not the R of the run
        raise StudentTDofError("S - R is negative; the measurement covariances do not belong to this run.")
    return StudentTComponents.from_residuals(innovations, np.maximum(prediction, 0.0), r_diag)
