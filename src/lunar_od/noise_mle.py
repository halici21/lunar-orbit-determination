"""Maximum-likelihood estimation of filter noise parameters, with observed-information and profile uncertainty.

The objective is the innovation (prediction-error) log-likelihood of ``lunar_od.innovation_likelihood``
(Schweppe 1965, key ``schweppe1965``): every candidate parameter vector re-runs the filter and sums
``log N(nu_k; 0, S_k)``. Parameters are positive (variances, spectral densities, correlation times) and are
optimised in ``u = log(theta)``, which removes the positivity constraint and makes the curvature closer to
quadratic.

* ``fit_noise_mle``: L-BFGS-B on ``-l(u)`` with central-difference gradients (absolute step in ``u``); then the
  observed information ``I = -d^2 l / du^2`` by central differences, ``cov(u) = I^-1`` and two-sided 95 % Wald
  intervals ``exp(u +/- 1.96 sigma_u)``. A parameter on a bound gets no Wald interval: the Wald
  approximation needs an interior maximum.
* ``check_convergence``: a point is converged when it is interior, ``I`` is positive definite and the remaining
  Newton step ``I^-1 grad l`` is at most 0.02 sigma in every parameter. ``fit_noise_mle`` reports this test, not
  the optimiser's flag: near the optimum the gain that is left can be below the round-off of the likelihood
  while the last gain was above ``ftol``, and L-BFGS-B then ends "ABNORMAL" at the optimum (EU M2b,
  docs/validation/eu-m2b-noise-marginal-2026-12-10.md).
* ``profile_likelihood``: ``l_p(theta_i) = max over the other parameters``, scanned on a log grid. The
  likelihood-ratio interval is ``{theta_i : l_hat - l_p <= chi2_1(0.95)/2 = 1.9207}``. Labels follow Raue
  et al. (2009, Section 2.3; key ``raue2009``): ``identified`` (the profile exceeds the threshold on both
  sides), ``practically_nonidentifiable`` (on one side or neither, but the profile is not flat) and
  ``flat`` (the largest drop over the scan is below ``flat_tolerance``: the data carry no information on the
  parameter; Raue's structural non-identifiability seen on a finite scan). The approach follows Stats-Lab
  ADR-0172 (algorithm adapted, no code copied; docs/adr/0001).

The EM algorithm of Shumway & Stoffer (1982, key ``shumway1982``) maximises the same likelihood for a linear
Gaussian model and is the independent oracle in ``tests/test_noise_mle.py``.

``lunar_ukf_log_likelihood`` builds the objective for ``filters.run_lunar_ukf``. Parameter names and units:

* ``r_scale`` (dimensionless): multiplies every measurement variance, so each station sigma is multiplied
  by ``sqrt(r_scale)``;
* ``snc_psd_m2_s3`` (m^2/s^3): scalar continuous white-acceleration PSD (state noise compensation,
  ``process_noise_model="continuous_white_acceleration"``);
* ``dmc_sigma_mps2`` (m/s^2) and ``dmc_tau_s`` (s): steady-state sigma and correlation time of the
  Gauss-Markov empirical acceleration; they replace the fields of the ``dmc`` options passed in.

Only exact Gaussian likelihoods are accepted: a UKF run whose innovation covariance was inflated from the data
(adaptive R or Q scale, robust weights) is refused, because the maximiser of a quasi-likelihood is not the
MLE.
"""
from __future__ import annotations

import dataclasses
import math
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass
from typing import Any, Literal

import numpy as np
from numpy.typing import NDArray
from scipy.optimize import minimize

from lunar_od.exceptions import LunarODError
from lunar_od.filters import run_lunar_ukf
from lunar_od.innovation_likelihood import ukf_innovation_log_likelihood

__all__ = [
    "LUNAR_UKF_NOISE_PARAMETERS",
    "PROFILE_DROP_95",
    "ConvergenceCheck",
    "NoiseLikelihoodError",
    "NoiseMLEResult",
    "NoiseParameter",
    "ProfileLikelihood",
    "check_convergence",
    "fit_noise_mle",
    "lunar_ukf_log_likelihood",
    "profile_likelihood",
]

# Relative stopping tolerance of L-BFGS-B. It must lie above the round-off of the likelihood, or the optimiser
# spends its evaluations on noise: for a 61-epoch lunar arc |l| is 3.4e3 and its round-off 3e-8 to 1.6e-7 (EU M2,
# docs/validation/eu-m2-noise-mle-2026-12-10.md), so 1e-9 (3.4e-6 absolute) is 20 to 110 times above it. The
# stopping error is about sqrt(2 * 3.4e-6) = 0.003 sigma.
_FTOL = 1e-9
# Central-difference step in log(theta). Gradient round-off 1.6e-7 / (2 * 1e-3) = 8e-5 and truncation
# step^2 / 6 * (third derivative, about 260 for r_scale) = 4e-5 move the Newton step by less than 1e-4 sigma.
_STEP = 1e-3
# Largest remaining Newton step of a converged fit, in standard errors of the estimate: the EU M2b G1 limit
# (studies/phase17/configs/eu_m2c_convergence_test_predeclaration.json).
_NEWTON_LIMIT_SIGMA = 0.02
PROFILE_DROP_95 = 1.920729410347062  # chi2_1(0.95) / 2 = 3.841458820694124 / 2 (scipy.stats.chi2.ppf)
_WALD_Z_95 = 1.959963984540054  # two-sided 95 % standard normal quantile (scipy.stats.norm.ppf(0.975))
LUNAR_UKF_NOISE_PARAMETERS = ("r_scale", "snc_psd_m2_s3", "dmc_sigma_mps2", "dmc_tau_s")

LogLikelihoodFunction = Callable[[Mapping[str, float]], float]
IdentifiabilityLabel = Literal["identified", "practically_nonidentifiable", "flat"]


class NoiseLikelihoodError(LunarODError, ValueError):
    """The likelihood could not be evaluated, or the parameter specification is invalid."""


@dataclass(frozen=True)
class NoiseParameter:
    """A positive noise parameter: start value and bounds in natural units (``unit``)."""

    name: str
    initial: float
    lower: float
    upper: float
    unit: str = ""

    def __post_init__(self) -> None:
        values = (self.initial, self.lower, self.upper)
        if not all(math.isfinite(v) for v in values) or not 0.0 < self.lower <= self.initial <= self.upper:
            raise NoiseLikelihoodError(f"{self.name}: need finite 0 < lower <= initial <= upper.")


@dataclass(frozen=True)
class ConvergenceCheck:
    """Convergence of one point; ``newton_step_sigma`` is ``I^-1 grad l`` in units of sigma, per parameter.

    The distance is relative to sigma. ``converged`` therefore does not say that a parameter is identified: on a
    nearly flat likelihood sigma is very large and the test passes. Use ``profile_likelihood`` for that question.

    ``log_covariance`` and ``newton_step_sigma`` are None when the observed information is not positive definite.
    """

    converged: bool
    reason: str
    at_bound: dict[str, bool]
    log_covariance: NDArray[np.float64] | None
    newton_step_sigma: dict[str, float] | None


@dataclass(frozen=True)
class NoiseMLEResult:
    """MLE in natural units; ``log_covariance`` is the inverse observed information in ``u = log(theta)``.

    ``converged`` and ``newton_step_sigma`` come from the test of ``check_convergence``; ``message`` is its
    reason followed by the optimiser's own message.
    """

    names: tuple[str, ...]
    estimate: dict[str, float]
    log_likelihood: float
    log_covariance: NDArray[np.float64] | None
    wald_interval_95: dict[str, tuple[float, float] | None]
    at_bound: dict[str, bool]
    newton_step_sigma: dict[str, float] | None
    converged: bool
    message: str
    evaluations: int


@dataclass(frozen=True)
class ProfileLikelihood:
    """Profile of one parameter: grid (natural units), profile log-likelihood, label, LR interval."""

    name: str
    grid: NDArray[np.float64]
    log_likelihood: NDArray[np.float64]
    label: IdentifiabilityLabel
    interval_95: tuple[float | None, float | None]


class _Objective:
    """``-l(u)`` with an evaluation counter; a non-finite likelihood fails closed."""

    def __init__(self, function: LogLikelihoodFunction, names: Sequence[str], fixed: Mapping[str, float]):
        self.function, self.names, self.fixed, self.count = function, tuple(names), dict(fixed), 0

    def log_likelihood(self, u: NDArray[np.float64]) -> float:
        theta = dict(self.fixed)
        theta.update({n: float(math.exp(v)) for n, v in zip(self.names, u)})
        self.count += 1
        value = float(self.function(theta))
        if not math.isfinite(value):
            raise NoiseLikelihoodError(f"log-likelihood is not finite at {theta}.")
        return value

    def __call__(self, u: NDArray[np.float64]) -> float:
        return -self.log_likelihood(u)


def _gradient(objective: _Objective, u: NDArray[np.float64], step: float) -> NDArray[np.float64]:
    """Central-difference gradient of ``-l`` in log space. The step is absolute: ``u`` is 0 at ``theta = 1``."""
    return np.array([(objective(u + e) - objective(u - e)) / (2.0 * step) for e in np.eye(u.size) * step])


def _maximise(objective: _Objective, u0: NDArray[np.float64], bounds: list[tuple[float, float]], ftol: float):
    return minimize(objective, u0, method="L-BFGS-B", jac=lambda u: _gradient(objective, u, _STEP), bounds=bounds,
                    options={"ftol": ftol, "gtol": 1e-8, "maxiter": 500})


def _observed_information(objective: _Objective, u: NDArray[np.float64], step: float) -> NDArray[np.float64]:
    """Central-difference Hessian of ``-l`` in log space (error O(step^2))."""
    n, f0 = u.size, objective(u)
    h = np.zeros((n, n))
    e = np.eye(n) * step
    for i in range(n):
        h[i, i] = (objective(u + e[i]) - 2.0 * f0 + objective(u - e[i])) / step**2
        for j in range(i):
            h[i, j] = h[j, i] = (objective(u + e[i] + e[j]) - objective(u + e[i] - e[j])
                                 - objective(u - e[i] + e[j]) + objective(u - e[i] - e[j])) / (4.0 * step**2)
    return h


def _checked_names(parameters: Sequence[NoiseParameter]) -> tuple[str, ...]:
    if not parameters or len({p.name for p in parameters}) != len(parameters):
        raise NoiseLikelihoodError("parameters must be a non-empty sequence with unique names.")
    return tuple(p.name for p in parameters)


def _check(objective: _Objective, parameters: Sequence[NoiseParameter], u: NDArray[np.float64],
           step: float) -> ConvergenceCheck:
    at_bound = {p.name: bool(min(v - math.log(p.lower), math.log(p.upper) - v) < step) for p, v in zip(parameters, u)}
    info = _observed_information(objective, u, step)
    covariance, newton, converged = None, None, False
    eigenvalues = np.linalg.eigvalsh(info)
    # Numerically positive definite: the rank tolerance of numpy.linalg.matrix_rank. With a bare "> 0" the
    # round-off of eigvalsh can pass a singular matrix (a parameter that the likelihood ignores).
    if eigenvalues[0] > eigenvalues[-1] * u.size * np.finfo(float).eps:
        covariance = np.linalg.inv(info)
        steps = -covariance @ _gradient(objective, u, step) / np.sqrt(np.diag(covariance))
        newton = {p.name: float(v) for p, v in zip(parameters, steps)}
    if any(at_bound.values()):
        reason = f"not converged: estimate on a bound ({', '.join(n for n, b in at_bound.items() if b)})"
    elif newton is None:
        reason = "not converged: the observed information is not positive definite"
    else:
        largest = max(abs(v) for v in newton.values())
        converged = largest <= _NEWTON_LIMIT_SIGMA
        reason = f"{'' if converged else 'not '}converged: remaining Newton step {largest:.1e} sigma"
    return ConvergenceCheck(converged, reason, at_bound, covariance, newton)


def check_convergence(
    log_likelihood: LogLikelihoodFunction,
    parameters: Sequence[NoiseParameter],
    theta: Mapping[str, float],
) -> ConvergenceCheck:
    """Test whether ``theta`` (natural units) is an interior maximum of ``log_likelihood``, to within 0.02 sigma.

    The finite-difference points may lie up to 1e-3 outside the bounds in ``log(theta)``.
    """
    names = _checked_names(parameters)
    if set(theta) != set(names) or not all(math.isfinite(v) and v > 0.0 for v in theta.values()):
        raise NoiseLikelihoodError("theta must give one finite positive value for every parameter.")
    return _check(_Objective(log_likelihood, names, {}), parameters, np.log([theta[n] for n in names]), _STEP)


def fit_noise_mle(
    log_likelihood: LogLikelihoodFunction,
    parameters: Sequence[NoiseParameter],
    *,
    hessian_step: float = _STEP,
    ftol: float = _FTOL,
) -> NoiseMLEResult:
    """Maximise ``log_likelihood(theta)`` over positive ``theta``; return the MLE and its Wald uncertainty.

    ``hessian_step`` is the central-difference step in ``log(theta)`` of the observed information and of the
    convergence test; the default 1e-3 (0.1 % in theta) keeps the O(step^2) truncation near 1e-7 relative for
    smooth likelihoods. Finite-difference points may lie up to one step outside the bounds, so
    ``log_likelihood`` must accept any positive ``theta``. ``ftol`` is the relative stopping tolerance on the
    log-likelihood; keep it above the likelihood's round-off.
    """
    names = _checked_names(parameters)
    bounds = [(math.log(p.lower), math.log(p.upper)) for p in parameters]
    objective = _Objective(log_likelihood, names, {})
    opt = _maximise(objective, np.log([p.initial for p in parameters]), bounds, ftol)
    u = np.asarray(opt.x, dtype=float)
    check = _check(objective, parameters, u, hessian_step)
    wald: dict[str, tuple[float, float] | None] = {}
    for i, n in enumerate(names):
        if check.log_covariance is None or check.at_bound[n]:
            wald[n] = None
        else:
            half = _WALD_Z_95 * math.sqrt(check.log_covariance[i, i])
            with np.errstate(over="ignore"):  # a parameter with almost no information: the interval ends at inf
                wald[n] = (float(np.exp(u[i] - half)), float(np.exp(u[i] + half)))
    return NoiseMLEResult(
        names=names, estimate={n: float(math.exp(v)) for n, v in zip(names, u)},
        log_likelihood=-float(opt.fun), log_covariance=check.log_covariance, wald_interval_95=wald,
        at_bound=check.at_bound, newton_step_sigma=check.newton_step_sigma, converged=check.converged,
        message=f"{check.reason}; optimiser: {opt.message}", evaluations=objective.count)


def _crossing(u: NDArray[np.float64], drop: NDArray[np.float64], centre: int, side: int) -> float | None:
    """First grid crossing of the 95 % drop moving away from ``centre`` (log-linear interpolation)."""
    stop = drop.size if side > 0 else -1
    for k in range(centre + side, stop, side):
        if drop[k] >= PROFILE_DROP_95:
            prev = k - side
            frac = (PROFILE_DROP_95 - drop[prev]) / (drop[k] - drop[prev])
            return float(math.exp(u[prev] + frac * (u[k] - u[prev])))
    return None


def profile_likelihood(
    log_likelihood: LogLikelihoodFunction,
    parameters: Sequence[NoiseParameter],
    fit: NoiseMLEResult,
    name: str,
    *,
    span_log: float = 3.0,
    points_per_side: int = 12,
    flat_tolerance: float = 1e-3,
    ftol: float = _FTOL,
) -> ProfileLikelihood:
    """Profile ``name`` over ``exp(u_hat +/- span_log)`` (clipped to its bounds), re-maximising the others.

    ``flat_tolerance`` is in log-likelihood units; 1e-3 is 0.05 % of the 1.92 threshold. ``ftol``: see
    ``fit_noise_mle``.
    """
    spec = {p.name: p for p in parameters}
    if name not in spec or tuple(spec) != fit.names or points_per_side < 2 or span_log <= 0.0:
        raise NoiseLikelihoodError("name must be a fitted parameter; points_per_side >= 2, span_log > 0.")
    u_hat = math.log(fit.estimate[name])
    lo = max(math.log(spec[name].lower), u_hat - span_log)
    hi = min(math.log(spec[name].upper), u_hat + span_log)
    u = np.unique(np.concatenate([np.linspace(lo, u_hat, points_per_side + 1),
                                  np.linspace(u_hat, hi, points_per_side + 1)]))
    others = [p for p in parameters if p.name != name]
    values = np.array([_profile_point(log_likelihood, others, fit, name, float(math.exp(v)), ftol) for v in u])
    drop = fit.log_likelihood - values
    centre = int(np.argmin(np.abs(u - u_hat)))
    lower, upper = _crossing(u, drop, centre, -1), _crossing(u, drop, centre, +1)
    if float(np.max(drop)) < flat_tolerance:
        label: IdentifiabilityLabel = "flat"
    elif lower is not None and upper is not None:
        label = "identified"
    else:
        label = "practically_nonidentifiable"
    return ProfileLikelihood(name, np.exp(u), values, label, (lower, upper))


def _profile_point(function, others, fit, name, value, ftol) -> float:
    if not others:
        return float(_Objective(function, (), {name: value}).log_likelihood(np.zeros(0)))
    objective = _Objective(function, [p.name for p in others], {name: value})
    start = np.log([fit.estimate[p.name] for p in others])
    bounds = [(math.log(p.lower), math.log(p.upper)) for p in others]
    return -float(_maximise(objective, start, bounds, ftol).fun)


def _ukf_noise_arguments(theta: Mapping[str, float], pass_geo: Any, ukf_kwargs: Mapping[str, Any]):
    """Return ``(pass_geo, kwargs)`` for ``run_lunar_ukf`` with the noise parameters ``theta`` applied."""
    unknown = set(theta) - set(LUNAR_UKF_NOISE_PARAMETERS)
    if unknown:
        raise NoiseLikelihoodError(f"unknown noise parameters {sorted(unknown)}; known: {LUNAR_UKF_NOISE_PARAMETERS}.")
    kwargs = dict(ukf_kwargs)
    if "r_scale" in theta:
        k = math.sqrt(theta["r_scale"])
        stations = tuple(dataclasses.replace(
            s, sigma_range_m=s.sigma_range_m * k, sigma_angle_rad=s.sigma_angle_rad * k,
            sigma_range_rate_mps=None if s.sigma_range_rate_mps is None else s.sigma_range_rate_mps * k)
            for s in pass_geo.stations)
        pass_geo = dataclasses.replace(pass_geo, stations=stations)
    if "snc_psd_m2_s3" in theta:
        kwargs["process_noise"] = float(theta["snc_psd_m2_s3"])
        kwargs["process_noise_model"] = "continuous_white_acceleration"
    dmc_fields = {f: theta[n] for n, f in (("dmc_sigma_mps2", "sigma_mps2"), ("dmc_tau_s", "tau_s")) if n in theta}
    if dmc_fields:
        if kwargs.get("dmc") is None:
            raise NoiseLikelihoodError("dmc_* parameters need base DMCOptions in ukf_kwargs['dmc'].")
        kwargs["dmc"] = dataclasses.replace(kwargs["dmc"], **dmc_fields)
    return pass_geo, kwargs


def lunar_ukf_log_likelihood(
    run_args: Sequence[Any],
    ukf_kwargs: Mapping[str, Any] | None = None,
) -> LogLikelihoodFunction:
    """Objective for ``fit_noise_mle``: ``theta -> exact innovation log-likelihood of run_lunar_ukf``.

    ``run_args`` are the ten positional arguments of ``run_lunar_ukf`` (``t_pass_s`` ... ``get_sun_pos``);
    ``ukf_kwargs`` are its keyword arguments. ``theta`` keys are ``LUNAR_UKF_NOISE_PARAMETERS``.
    """
    if len(run_args) != 10:
        raise NoiseLikelihoodError("run_args must be the ten positional arguments of run_lunar_ukf.")
    base = dict(ukf_kwargs or {})

    def evaluate(theta: Mapping[str, float]) -> float:
        pass_geo, kwargs = _ukf_noise_arguments(theta, run_args[4], base)
        args = list(run_args)
        args[4] = pass_geo
        result = ukf_innovation_log_likelihood(run_lunar_ukf(*args, **kwargs))
        if not result.exact_gaussian:
            raise NoiseLikelihoodError("UKF innovation covariance was inflated from the data (adaptive or "
                                       "robust); the noise MLE needs an exact Gaussian likelihood.")
        return result.log_likelihood

    return evaluate
