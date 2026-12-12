"""Sequential filtering helpers for Lunar OD experiments."""

from __future__ import annotations

import logging
from collections.abc import Callable, Mapping, Sequence
from dataclasses import dataclass, replace
from math import frexp
from time import perf_counter
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike

from lunar_od.cubature_rules import CUBATURE_RULE_NAMES, cubature_points
from lunar_od.sqrt_update import qr_measurement_update
from lunar_od.tail_probability import chi2_quantile_from_sigma

from .dmc import DMC_SIZE, DMCOptions, dmc_process_noise, propagate_dmc_state
from .dynamics import PropagationProfile, dynamics_jacobian_a_matrix, f3body_moon, propagate_augmented_state, propagate_state
from .propagation_contract import resolve_profile, numerical_metadata

_IDENTITY_6_COL: np.ndarray = np.eye(6).reshape(-1, order="F")
_LOGGER = logging.getLogger(__name__)
# _cholupdate_lower uses the factor as it is while its largest entry lies in [2^-500, 2^500]: the squares (at most
# 2^1000, sums of two below 2^1002) stay below the float64 maximum 2^1024 and above the smallest normal 2^-1022, so
# entries down to 2^-11 of the largest still have normal squares. Outside it the entries are rescaled (EU M8 D1-D3).
_CHOLUPDATE_MAX_ABS = 2.0**500
_CHOLUPDATE_MIN_ABS = 2.0**-500
from .geometry import ecef2razel_sez, wrap_to_pi
from .history_domain import normalize_supported_epoch, require_supported_epoch
from .measurements import PassGeometry, _range_rate_companion_observable, normalize_companion_geometry
from .radiometrics import (
    RangeRatePhysicsConfig,
    _clock_corrected_receive_time,
    _interp_state,
    instantaneous_geometric_range_rate,
    range_rate_physics_config,
    two_way_counted_doppler_observable,
)


@dataclass(frozen=True)
class UnscentedTransformConfig:
    """Tuning parameters for sigma-point generation (scaled unscented transform).

    ``alpha`` sets the sigma-point spread sqrt(n + lambda) = alpha sqrt(n + kappa);
    ``beta = 2`` is optimal for a Gaussian prior; ``kappa = 0`` (Julier 2002; Wan &
    van der Merwe 2000, sec. 3, which recommend 1e-4 <= alpha <= 1).

    The default ``alpha = 0.35`` (spread 0.86 sigma for n = 6) is the scenario default
    (``ScenarioConfig.ukf_alpha``).  It replaced ``1e-3`` on 2026-12-10: over 500 paired
    trials of a 1 h lunar arc the final-epoch ANEES (6 dof, 99 % interval [5.61, 6.41])
    was 6.19 at 0.35 and 8.84 at 1e-3, so the old default was overconfident
    (``docs/validation/f4-ukf-alpha-default-2026-12-10.md``; one problem, no dynamics
    mismatch).  A small alpha also costs covariance digits: at 1e-3, Wm0 = Wc0 ~ -1e6 and
    a stored sigma point x + spread keeps only ulp(|x|) / spread of relative precision in
    its deviation, about 1e-11 for 100 m on 30 km against 4e-14 at 0.35
    (``tests/test_ukf_robustness_wp4_4.py``).

    ``point_rule`` selects the point set: ``"unscented"`` (default, the scaled unscented
    transform above) or a cubature rule of ``lunar_od.cubature_rules`` (``"cubature3"``,
    ``"cubature5"``), which ignores ``alpha``, ``beta`` and ``kappa``.  ``jitter`` applies
    to every rule.

    ``covariance_update`` selects how ``square_root_ukf_update`` forms the posterior
    factor: ``"downdate"`` (default) by rank-one Cholesky downdates of ``K S^1/2``,
    which lose about ``eps rho`` of relative variance (``rho`` = largest eigenvalue of
    ``R^-1 S``; EU M7, docs/validation/eu-m7-kalman-conditioning-2026-12-11.md), or
    ``"qr"`` (opt-in) by one QR factorisation of the sigma-point array
    ``[[R^1/2, Z], [0, X]]`` (``lunar_od.sqrt_update.qr_measurement_update``), which
    subtracts no nearly equal numbers and fails closed instead of re-factoring.
    ``ukf_update`` (standard form) accepts only ``"downdate"``.
    """

    alpha: float = 0.35
    beta: float = 2.0
    kappa: float = 0.0
    jitter: float = 1e-12
    point_rule: str = "unscented"
    covariance_update: Literal["downdate", "qr"] = "downdate"

    def __post_init__(self) -> None:
        if self.alpha <= 0.0:
            raise ValueError("alpha must be positive.")
        if self.beta < 0.0:
            raise ValueError("beta must be non-negative.")
        if self.jitter <= 0.0:
            raise ValueError("jitter must be positive.")
        if self.point_rule != "unscented" and self.point_rule not in CUBATURE_RULE_NAMES:
            raise ValueError(f"point_rule must be 'unscented' or one of {CUBATURE_RULE_NAMES}.")
        if self.covariance_update not in {"downdate", "qr"}:
            raise ValueError("covariance_update must be 'downdate' or 'qr'.")


@dataclass(frozen=True)
class UKFState:
    """Filtered state and covariance at one epoch."""

    x: np.ndarray
    p: np.ndarray


@dataclass(frozen=True)
class SquareRootUKFState:
    """Filtered state and lower-triangular covariance square root."""

    x: np.ndarray
    sqrt_p: np.ndarray

    @property
    def p(self) -> np.ndarray:
        return _symmetrize(self.sqrt_p @ self.sqrt_p.T)


@dataclass(frozen=True)
class UKFUpdateDiagnostics:
    """Innovation diagnostics for one UKF measurement update."""

    innovation: np.ndarray
    innovation_covariance: np.ndarray
    kalman_gain: np.ndarray
    predicted_measurement: np.ndarray
    normalized_innovation_squared: float
    measurement_noise_scale: float
    robust_component_weights: np.ndarray
    accepted: bool
    accepted_components: np.ndarray


@dataclass(frozen=True)
class UKFPerformanceDiagnostics:
    elapsed_s: float
    process_function_evaluations: int
    unique_dynamic_propagations: int
    dynamic_propagation_cache_hits: int
    measurement_function_evaluations: int
    unique_measurement_model_evaluations: int
    measurement_model_cache_hits: int


@dataclass(frozen=True)
class UKFStabilityDiagnostics:
    finite_state_history: bool
    finite_covariance_history: bool
    positive_semidefinite_covariances: bool
    min_covariance_eigenvalue: float
    max_covariance_condition_number: float
    max_normalized_innovation_squared: float
    accepted_update_fraction: float
    robust_reweighted_fraction: float
    stable: bool
    failures: tuple[str, ...]


@dataclass(frozen=True)
class UKFAdaptiveConfig:
    """Optional consistency and covariance tuning controls for UKF updates.

    ``robust_weight_covariance`` selects the variance that normalises each innovation component in the robust
    weight (Student-t or Huber): ``"innovation"`` (default) uses the diagonal of the innovation covariance ``S``,
    ``"measurement"`` (opt-in) uses the diagonal of the measurement covariance ``R`` of the update. See
    ``_robust_measurement_covariance``.
    """

    covariance_inflation: float = 1.0
    adaptive_process_noise: bool = False
    initial_process_noise_scale: float = 1.0
    min_process_noise_scale: float = 0.1
    max_process_noise_scale: float = 100.0
    process_noise_adaptation_gain: float = 0.2
    adaptive_measurement_noise: bool = False
    max_measurement_noise_scale: float = 100.0
    nis_gate: float | None = None
    component_nis_gate: float | None = None
    component_gate_mode: Literal["marginal", "conditional"] = "marginal"
    robust_measurement_update: bool = False
    robust_loss: Literal["student_t", "huber"] = "student_t"
    robust_student_t_dof: float = 5.0
    robust_huber_threshold: float = 3.0
    robust_min_component_weight: float = 0.05
    robust_weight_covariance: Literal["innovation", "measurement"] = "innovation"

    def __post_init__(self) -> None:
        if self.covariance_inflation < 1.0:
            raise ValueError("covariance_inflation must be at least 1.0.")
        if self.initial_process_noise_scale <= 0.0:
            raise ValueError("initial_process_noise_scale must be positive.")
        if self.min_process_noise_scale <= 0.0:
            raise ValueError("min_process_noise_scale must be positive.")
        if self.max_process_noise_scale < self.min_process_noise_scale:
            raise ValueError("max_process_noise_scale must be at least min_process_noise_scale.")
        if not (self.min_process_noise_scale <= self.initial_process_noise_scale <= self.max_process_noise_scale):
            raise ValueError("initial_process_noise_scale must be within the min/max process-noise scale bounds.")
        if not (0.0 <= self.process_noise_adaptation_gain <= 1.0):
            raise ValueError("process_noise_adaptation_gain must be between 0 and 1.")
        if self.max_measurement_noise_scale < 1.0:
            raise ValueError("max_measurement_noise_scale must be at least 1.0.")
        if self.nis_gate is not None and self.nis_gate <= 0.0:
            raise ValueError("nis_gate must be positive when provided.")
        if self.component_nis_gate is not None and self.component_nis_gate <= 0.0:
            raise ValueError("component_nis_gate must be positive when provided.")
        if self.component_gate_mode not in {"marginal", "conditional"}:
            raise ValueError("component_gate_mode must be 'marginal' or 'conditional'.")
        if self.robust_loss not in {"student_t", "huber"}:
            raise ValueError("robust_loss must be 'student_t' or 'huber'.")
        if self.robust_student_t_dof <= 2.0:
            raise ValueError("robust_student_t_dof must be greater than 2.")
        if self.robust_huber_threshold <= 0.0:
            raise ValueError("robust_huber_threshold must be positive.")
        if not (0.0 < self.robust_min_component_weight <= 1.0):
            raise ValueError("robust_min_component_weight must be in (0, 1].")
        if self.robust_weight_covariance not in {"innovation", "measurement"}:
            raise ValueError("robust_weight_covariance must be 'innovation' or 'measurement'.")


@dataclass(frozen=True)
class LunarUKFResult:
    """Sequential UKF estimates for one measurement arc."""

    t_update_s: np.ndarray
    obs_indices: np.ndarray
    state_estimates: np.ndarray
    covariances: np.ndarray
    innovations: np.ndarray
    innovation_covariances: np.ndarray
    predicted_measurements: np.ndarray
    normalized_innovation_squared: np.ndarray
    measurement_noise_scales: np.ndarray
    robust_component_weights: np.ndarray
    process_noise_scales: np.ndarray
    accepted_updates: np.ndarray
    accepted_components: np.ndarray
    final_state: np.ndarray
    final_covariance: np.ndarray
    performance: UKFPerformanceDiagnostics
    numerical_profile: dict | None = None


def assess_ukf_operational_stability(
    result: LunarUKFResult,
    *,
    covariance_eigenvalue_floor: float = -1e-10,
    max_covariance_condition_number: float = 1e18,
    max_normalized_innovation_squared: float = 1e9,
    min_accepted_update_fraction: float = 0.8,
) -> UKFStabilityDiagnostics:
    """Summarize numerical health of a completed UKF arc."""
    states = np.asarray(result.state_estimates, dtype=float)
    covariances = np.asarray(result.covariances, dtype=float)
    nis_values = np.asarray(result.normalized_innovation_squared, dtype=float)
    accepted = np.asarray(result.accepted_updates, dtype=bool)
    robust_weights = np.asarray(result.robust_component_weights, dtype=float)

    failures: list[str] = []
    finite_states = bool(np.all(np.isfinite(states)))
    finite_covariances = bool(np.all(np.isfinite(covariances)))
    finite_nis = bool(np.all(np.isfinite(nis_values)))
    if not finite_states:
        failures.append("nonfinite_state_history")
    if not finite_covariances:
        failures.append("nonfinite_covariance_history")
    if not finite_nis:
        failures.append("nonfinite_nis_history")

    min_eigenvalue = float("nan")
    max_condition = float("nan")
    psd_covariances = False
    if covariances.size and finite_covariances:
        eigenvalue_rows = np.asarray([np.linalg.eigvalsh(_symmetrize(covariance)) for covariance in covariances])
        min_eigenvalue = float(np.min(eigenvalue_rows))
        psd_covariances = bool(min_eigenvalue >= covariance_eigenvalue_floor)
        conditions = [float(np.linalg.cond(_symmetrize(covariance))) for covariance in covariances]
        max_condition = float(np.max(conditions)) if conditions else float("nan")
    if not psd_covariances:
        failures.append("covariance_not_psd")
    if np.isfinite(max_condition) and max_condition > max_covariance_condition_number:
        failures.append("covariance_condition_too_large")

    max_nis = float(np.max(nis_values)) if nis_values.size and finite_nis else float("nan")
    if np.isfinite(max_nis) and max_nis > max_normalized_innovation_squared:
        failures.append("nis_too_large")

    accepted_fraction = float(np.mean(accepted)) if accepted.size else 0.0
    if accepted_fraction < min_accepted_update_fraction:
        failures.append("accepted_update_fraction_too_low")

    robust_reweighted_fraction = (
        float(np.mean(robust_weights < (1.0 - 1e-12))) if robust_weights.size else 0.0
    )
    return UKFStabilityDiagnostics(
        finite_state_history=finite_states,
        finite_covariance_history=finite_covariances,
        positive_semidefinite_covariances=psd_covariances,
        min_covariance_eigenvalue=min_eigenvalue,
        max_covariance_condition_number=max_condition,
        max_normalized_innovation_squared=max_nis,
        accepted_update_fraction=accepted_fraction,
        robust_reweighted_fraction=robust_reweighted_fraction,
        stable=not failures,
        failures=tuple(failures),
    )


ProcessFunction = Callable[[np.ndarray], np.ndarray]
MeasurementFunction = Callable[[np.ndarray], np.ndarray]
ResidualFunction = Callable[[np.ndarray, np.ndarray], np.ndarray]
ProcessNoiseModel = Literal["discrete", "continuous_white_acceleration"]
CovarianceForm = Literal["standard", "square_root"]


def chi_square_nis_gate(dimension: int, *, sigma: float = 3.0, probability: float | None = None) -> float:
    """Return a chi-square NIS gate for a vector measurement.

    With ``probability=None``, the two-sided 1-D Gaussian probability contained
    inside ``+/- sigma`` is mapped to a chi-square quantile with ``dimension``
    degrees of freedom. For example, ``sigma=3`` corresponds to about
    99.73 percent probability.

    The ``sigma`` path works from the upper tail ``erfc(sigma / sqrt 2)``
    (``lunar_od.tail_probability.chi2_quantile_from_sigma``), so it stays accurate
    to 20 sigma. Forming ``erf(sigma / sqrt 2)`` first lost the tail to round-off
    and refused from 8.26 sigma (EU M8,
    docs/validation/eu-m8-information-spectrum-2026-12-12.md). The
    ``probability`` path is unchanged.
    """
    if dimension <= 0:
        raise ValueError("dimension must be positive.")
    if sigma <= 0.0:
        raise ValueError("sigma must be positive.")
    if probability is None:
        return chi2_quantile_from_sigma(int(dimension), float(sigma))
    if not (0.0 < float(probability) < 1.0):
        raise ValueError("probability must be in (0, 1).")
    from scipy.stats import chi2

    return float(chi2.ppf(float(probability), int(dimension)))


def sigma_points(
    mean: ArrayLike,
    covariance: ArrayLike,
    config: UnscentedTransformConfig | None = None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return sigma points and mean/covariance weights."""
    cfg = config or UnscentedTransformConfig()
    x = np.asarray(mean, dtype=float).reshape(-1)
    p = _symmetrize(np.asarray(covariance, dtype=float))
    if p.shape != (x.size, x.size):
        raise ValueError("covariance shape must match mean size.")
    if cfg.point_rule != "unscented":
        return cubature_points(x, _cholesky_psd(p, cfg.jitter), cfg.point_rule)

    n = x.size
    lam = cfg.alpha**2 * (n + cfg.kappa) - n
    scale = n + lam
    if scale <= 0.0:
        raise ValueError("unscented transform scale must be positive.")

    sqrt_p = _cholesky_psd(scale * p, cfg.jitter)
    points = np.zeros((2 * n + 1, n), dtype=float)
    points[0, :] = x
    for idx in range(n):
        col = sqrt_p[:, idx]
        points[1 + idx, :] = x + col
        points[1 + n + idx, :] = x - col

    wm = np.full(2 * n + 1, 0.5 / scale, dtype=float)
    wc = wm.copy()
    wm[0] = lam / scale
    wc[0] = wm[0] + (1.0 - cfg.alpha**2 + cfg.beta)
    return points, wm, wc


def _sigma_points_from_sqrt(
    mean: ArrayLike,
    sqrt_covariance: ArrayLike,
    config: UnscentedTransformConfig,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x = np.asarray(mean, dtype=float).reshape(-1)
    sqrt_p = np.asarray(sqrt_covariance, dtype=float)
    if sqrt_p.shape != (x.size, x.size):
        raise ValueError("sqrt_covariance shape must match mean size.")
    if config.point_rule != "unscented":
        return cubature_points(x, sqrt_p, config.point_rule)
    n = x.size
    lam = config.alpha**2 * (n + config.kappa) - n
    scale = n + lam
    if scale <= 0.0:
        raise ValueError("unscented transform scale must be positive.")
    spread = np.sqrt(scale) * sqrt_p
    points = np.zeros((2 * n + 1, n), dtype=float)
    points[0] = x
    for idx in range(n):
        points[1 + idx] = x + spread[:, idx]
        points[1 + n + idx] = x - spread[:, idx]
    wm = np.full(2 * n + 1, 0.5 / scale, dtype=float)
    wc = wm.copy()
    wm[0] = lam / scale
    wc[0] = wm[0] + (1.0 - config.alpha**2 + config.beta)
    return points, wm, wc


def unscented_mean_and_covariance(
    transformed_points: ArrayLike,
    wm: ArrayLike,
    wc: ArrayLike,
    *,
    additive_covariance: ArrayLike | None = None,
    residual_fn: ResidualFunction | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Recover a mean and covariance from transformed sigma points."""
    points = np.asarray(transformed_points, dtype=float)
    mean_weights = np.asarray(wm, dtype=float).reshape(-1)
    cov_weights = np.asarray(wc, dtype=float).reshape(-1)
    if points.ndim != 2:
        raise ValueError("transformed_points must be a 2-D array.")
    if points.shape[0] != mean_weights.size or mean_weights.size != cov_weights.size:
        raise ValueError("weight lengths must match the number of sigma points.")

    mean = _unscented_mean(points, mean_weights, residual_fn)
    cov = np.zeros((points.shape[1], points.shape[1]), dtype=float)
    for idx, point in enumerate(points):
        delta = _residual(point, mean, residual_fn)
        cov += cov_weights[idx] * np.outer(delta, delta)
    if additive_covariance is not None:
        cov += np.asarray(additive_covariance, dtype=float)
    return mean, _symmetrize(cov)


def ukf_predict(
    state: UKFState,
    process_fn: ProcessFunction,
    *,
    process_noise: ArrayLike | None = None,
    covariance_inflation: float = 1.0,
    config: UnscentedTransformConfig | None = None,
    residual_fn: ResidualFunction | None = None,
) -> tuple[UKFState, np.ndarray, np.ndarray, np.ndarray]:
    """Run one UKF prediction step through a nonlinear process function."""
    if covariance_inflation < 1.0:
        raise ValueError("covariance_inflation must be at least 1.0.")
    points, wm, wc = sigma_points(state.x, state.p, config)
    propagated = np.asarray([process_fn(point) for point in points], dtype=float)
    q = None if process_noise is None else np.asarray(process_noise, dtype=float)
    x_pred, p_pred = unscented_mean_and_covariance(
        propagated,
        wm,
        wc,
        additive_covariance=q,
        residual_fn=residual_fn,
    )
    p_pred *= covariance_inflation
    p_pred = _symmetrize(p_pred)
    if q is not None or covariance_inflation != 1.0:
        propagated, wm, wc = sigma_points(x_pred, p_pred, config)
    return UKFState(x_pred, p_pred), propagated, wm, wc


def square_root_ukf_predict(
    state: SquareRootUKFState,
    process_fn: ProcessFunction,
    *,
    process_noise: ArrayLike | None = None,
    covariance_inflation: float = 1.0,
    config: UnscentedTransformConfig | None = None,
    residual_fn: ResidualFunction | None = None,
    stm_fn: Callable[[np.ndarray], np.ndarray] | None = None,
) -> tuple[SquareRootUKFState, np.ndarray, np.ndarray, np.ndarray]:
    """Run a square-root UKF prediction using QR and Cholesky updates.

    When stm_fn is provided, it is called once on the mean state to obtain
    the 42-element augmented result [x_new(6), phi_flat(36)] and all sigma
    points are linearized via the STM, reducing 2n+1 ODE calls to one.
    """
    if covariance_inflation < 1.0:
        raise ValueError("covariance_inflation must be at least 1.0.")
    cfg = config or UnscentedTransformConfig()
    points, wm, wc = _sigma_points_from_sqrt(state.x, state.sqrt_p, cfg)
    if stm_fn is not None:
        x_mean = state.x[:6]
        aug_end = stm_fn(x_mean)              # (42,): [x_new(6), phi_flat(36)]
        x_mean_new = aug_end[:6]
        phi = aug_end[6:].reshape(6, 6, order="F")
        offsets_dyn = points[:, :6] - x_mean[None, :]
        propagated_dyn = x_mean_new[None, :] + (phi @ offsets_dyn.T).T
        if points.shape[1] > 6:
            propagated = np.concatenate([propagated_dyn, points[:, 6:]], axis=1)
        else:
            propagated = propagated_dyn
    else:
        propagated = np.asarray([process_fn(point) for point in points], dtype=float)
    x_pred = _unscented_mean(propagated, wm, residual_fn)
    sqrt_pred = _unscented_sqrt_covariance(
        propagated,
        x_pred,
        wc,
        additive_covariance=process_noise,
        residual_fn=residual_fn,
        jitter=cfg.jitter,
    )
    sqrt_pred *= np.sqrt(covariance_inflation)
    predicted = SquareRootUKFState(x_pred, sqrt_pred)
    propagated, wm, wc = _sigma_points_from_sqrt(predicted.x, predicted.sqrt_p, cfg)
    return predicted, propagated, wm, wc


def ukf_update(
    predicted_state: UKFState,
    predicted_sigma_points: ArrayLike,
    wm: ArrayLike,
    wc: ArrayLike,
    measurement: ArrayLike,
    measurement_fn: MeasurementFunction,
    measurement_noise: ArrayLike,
    *,
    state_residual_fn: ResidualFunction | None = None,
    measurement_residual_fn: ResidualFunction | None = None,
    adaptive_config: UKFAdaptiveConfig | None = None,
    config: UnscentedTransformConfig | None = None,
) -> tuple[UKFState, UKFUpdateDiagnostics]:
    """Run one UKF measurement update."""
    cfg = config or UnscentedTransformConfig()
    if cfg.covariance_update != "downdate":
        raise ValueError("covariance_update='qr' applies to the square-root update only (square_root_ukf_update).")
    adaptive = adaptive_config or UKFAdaptiveConfig()
    x_pred = np.asarray(predicted_state.x, dtype=float).reshape(-1)
    p_pred = _symmetrize(np.asarray(predicted_state.p, dtype=float))
    sigma_x = np.asarray(predicted_sigma_points, dtype=float)
    z_obs = np.asarray(measurement, dtype=float).reshape(-1)
    r_base = np.asarray(measurement_noise, dtype=float)

    sigma_z = np.asarray([measurement_fn(point) for point in sigma_x], dtype=float)
    z_pred, s_cov = unscented_mean_and_covariance(
        sigma_z,
        wm,
        wc,
        additive_covariance=r_base,
        residual_fn=measurement_residual_fn,
    )
    innovation = _residual(z_obs, z_pred, measurement_residual_fn)
    measurement_noise_scale = 1.0
    robust_component_weights = np.ones(z_pred.size, dtype=float)
    r_effective = r_base.copy()
    nis = normalized_innovation_squared(innovation, s_cov)
    if adaptive.adaptive_measurement_noise and z_pred.size > 0 and nis > float(z_pred.size):
        measurement_noise_scale = min(adaptive.max_measurement_noise_scale, nis / float(z_pred.size))
        r_effective = measurement_noise_scale * r_base
        s_cov = _symmetrize(s_cov + (r_effective - r_base))
        nis = normalized_innovation_squared(innovation, s_cov)
    if adaptive.robust_measurement_update and z_pred.size > 0:
        r_robust, robust_component_weights = _robust_measurement_covariance(
            innovation,
            s_cov,
            r_effective,
            adaptive,
            cfg.jitter,
        )
        s_cov = _symmetrize(s_cov + (r_robust - r_effective))
        r_effective = r_robust
        measurement_noise_scale = max(
            measurement_noise_scale,
            _relative_covariance_scale(r_base, r_effective, cfg.jitter),
        )
        nis = normalized_innovation_squared(innovation, s_cov)

    cov_weights = np.asarray(wc, dtype=float).reshape(-1)
    if state_residual_fn is None and measurement_residual_fn is None:
        dx_all = sigma_x - x_pred[None, :]
        dz_all = sigma_z - z_pred[None, :]
    else:
        n = sigma_x.shape[0]
        dx_all = np.array([_residual(sigma_x[i], x_pred, state_residual_fn) for i in range(n)])
        dz_all = np.array([_residual(sigma_z[i], z_pred, measurement_residual_fn) for i in range(n)])
    pxz = np.einsum("n,ni,nj->ij", cov_weights, dx_all, dz_all)

    s_cov = _symmetrize(s_cov)
    accepted_components = _component_gate_mask(
        innovation,
        s_cov,
        adaptive.component_nis_gate,
        adaptive.component_gate_mode,
        cfg.jitter,
    )

    accepted = bool(np.any(accepted_components))
    if adaptive.nis_gate is not None and nis > adaptive.nis_gate:
        accepted = False
        accepted_components[:] = False
    if not accepted:
        diagnostics = UKFUpdateDiagnostics(
            innovation=innovation,
            innovation_covariance=s_cov,
            kalman_gain=np.zeros((x_pred.size, z_pred.size), dtype=float),
            predicted_measurement=z_pred,
            normalized_innovation_squared=float(nis),
            measurement_noise_scale=float(measurement_noise_scale),
            robust_component_weights=robust_component_weights,
            accepted=False,
            accepted_components=accepted_components,
        )
        return UKFState(x_pred.copy(), p_pred.copy()), diagnostics

    active = np.flatnonzero(accepted_components)
    s_active = s_cov[np.ix_(active, active)]
    pxz_active = pxz[:, active]
    innovation_active = innovation[active]
    gain_active = np.linalg.solve(s_active.T, pxz_active.T).T
    gain = np.zeros_like(pxz)
    gain[:, active] = gain_active
    x_upd = x_pred + gain_active @ innovation_active
    p_upd = _symmetrize(p_pred - gain_active @ s_active @ gain_active.T)
    p_upd = _ensure_psd(p_upd, cfg.jitter)
    diagnostics = UKFUpdateDiagnostics(
        innovation=innovation,
        innovation_covariance=s_cov,
        kalman_gain=gain,
        predicted_measurement=z_pred,
        normalized_innovation_squared=float(nis),
        measurement_noise_scale=float(measurement_noise_scale),
        robust_component_weights=robust_component_weights,
        accepted=True,
        accepted_components=accepted_components,
    )
    return UKFState(x_upd, p_upd), diagnostics


def square_root_ukf_update(
    predicted_state: SquareRootUKFState,
    predicted_sigma_points: ArrayLike,
    wm: ArrayLike,
    wc: ArrayLike,
    measurement: ArrayLike,
    measurement_fn: MeasurementFunction,
    measurement_noise: ArrayLike,
    *,
    state_residual_fn: ResidualFunction | None = None,
    measurement_residual_fn: ResidualFunction | None = None,
    adaptive_config: UKFAdaptiveConfig | None = None,
    config: UnscentedTransformConfig | None = None,
) -> tuple[SquareRootUKFState, UKFUpdateDiagnostics]:
    """Run a square-root UKF measurement update."""
    cfg = config or UnscentedTransformConfig()
    adaptive = adaptive_config or UKFAdaptiveConfig()
    x_pred = np.asarray(predicted_state.x, dtype=float).reshape(-1)
    sigma_x = np.asarray(predicted_sigma_points, dtype=float)
    z_obs = np.asarray(measurement, dtype=float).reshape(-1)
    r_base = np.asarray(measurement_noise, dtype=float)
    sigma_z = np.asarray([measurement_fn(point) for point in sigma_x], dtype=float)
    z_pred = _unscented_mean(sigma_z, np.asarray(wm, dtype=float), measurement_residual_fn)
    sqrt_s = _unscented_sqrt_covariance(
        sigma_z,
        z_pred,
        np.asarray(wc, dtype=float),
        additive_covariance=r_base,
        residual_fn=measurement_residual_fn,
        jitter=cfg.jitter,
    )
    s_cov = _symmetrize(sqrt_s @ sqrt_s.T)
    innovation = _residual(z_obs, z_pred, measurement_residual_fn)
    measurement_noise_scale = 1.0
    robust_component_weights = np.ones(z_pred.size, dtype=float)
    r_effective = r_base.copy()
    nis = normalized_innovation_squared(innovation, s_cov)
    if adaptive.adaptive_measurement_noise and z_pred.size > 0 and nis > float(z_pred.size):
        measurement_noise_scale = min(adaptive.max_measurement_noise_scale, nis / float(z_pred.size))
        r_effective = measurement_noise_scale * r_base
        sqrt_s = _unscented_sqrt_covariance(
            sigma_z,
            z_pred,
            np.asarray(wc, dtype=float),
            additive_covariance=r_effective,
            residual_fn=measurement_residual_fn,
            jitter=cfg.jitter,
        )
        s_cov = _symmetrize(sqrt_s @ sqrt_s.T)
        nis = normalized_innovation_squared(innovation, s_cov)
    if adaptive.robust_measurement_update and z_pred.size > 0:
        r_effective, robust_component_weights = _robust_measurement_covariance(
            innovation,
            s_cov,
            r_effective,
            adaptive,
            cfg.jitter,
        )
        sqrt_s = _unscented_sqrt_covariance(
            sigma_z,
            z_pred,
            np.asarray(wc, dtype=float),
            additive_covariance=r_effective,
            residual_fn=measurement_residual_fn,
            jitter=cfg.jitter,
        )
        s_cov = _symmetrize(sqrt_s @ sqrt_s.T)
        measurement_noise_scale = max(
            measurement_noise_scale,
            _relative_covariance_scale(r_base, r_effective, cfg.jitter),
        )
        nis = normalized_innovation_squared(innovation, s_cov)

    cov_weights_sr = np.asarray(wc, dtype=float).reshape(-1)
    if state_residual_fn is None and measurement_residual_fn is None:
        dx_all = sigma_x - x_pred[None, :]
        dz_all = sigma_z - z_pred[None, :]
    else:
        n = sigma_x.shape[0]
        dx_all = np.array([_residual(sigma_x[i], x_pred, state_residual_fn) for i in range(n)])
        dz_all = np.array([_residual(sigma_z[i], z_pred, measurement_residual_fn) for i in range(n)])
    pxz = np.einsum("n,ni,nj->ij", cov_weights_sr, dx_all, dz_all)

    accepted_components = _component_gate_mask(
        innovation,
        s_cov,
        adaptive.component_nis_gate,
        adaptive.component_gate_mode,
        cfg.jitter,
    )
    accepted = bool(np.any(accepted_components))
    if adaptive.nis_gate is not None and nis > adaptive.nis_gate:
        accepted = False
        accepted_components[:] = False
    if not accepted:
        diagnostics = UKFUpdateDiagnostics(
            innovation=innovation,
            innovation_covariance=s_cov,
            kalman_gain=np.zeros((x_pred.size, z_pred.size), dtype=float),
            predicted_measurement=z_pred,
            normalized_innovation_squared=float(nis),
            measurement_noise_scale=float(measurement_noise_scale),
            robust_component_weights=robust_component_weights,
            accepted=False,
            accepted_components=accepted_components,
        )
        return predicted_state, diagnostics

    active = np.flatnonzero(accepted_components)
    s_active = s_cov[np.ix_(active, active)]
    pxz_active = pxz[:, active]
    gain_active = np.linalg.solve(s_active.T, pxz_active.T).T
    gain = np.zeros_like(pxz)
    gain[:, active] = gain_active
    x_upd = x_pred + gain_active @ innovation[active]
    if cfg.covariance_update == "qr":
        # EU M7 stage 2 (opt-in): Schur complement of S in the sigma-point array by one QR; fails closed.
        sqrt_upd = qr_measurement_update(predicted_state.sqrt_p, dx_all, dz_all[:, active], cov_weights_sr,
                                         r_effective[np.ix_(active, active)])
    else:
        update_root = gain_active @ _cholesky_psd(s_active, cfg.jitter)
        sqrt_upd = predicted_state.sqrt_p.copy()
        try:
            for col in range(update_root.shape[1]):
                sqrt_upd = _cholupdate_lower(sqrt_upd, update_root[:, col], sign=-1)
        except np.linalg.LinAlgError:
            _LOGGER.warning("SR-UKF measurement-update downdate failed; covariance re-factored "
                            "from P - K S K^T with the relative eigenvalue floor.")
            p_upd = predicted_state.p - gain_active @ s_active @ gain_active.T
            sqrt_upd = _cholesky_psd(_ensure_psd(p_upd, cfg.jitter), cfg.jitter)
    diagnostics = UKFUpdateDiagnostics(
        innovation=innovation,
        innovation_covariance=s_cov,
        kalman_gain=gain,
        predicted_measurement=z_pred,
        normalized_innovation_squared=float(nis),
        measurement_noise_scale=float(measurement_noise_scale),
        robust_component_weights=robust_component_weights,
        accepted=True,
        accepted_components=accepted_components,
    )
    return SquareRootUKFState(x_upd, sqrt_upd), diagnostics


def ukf_predict_update(
    state: UKFState,
    process_fn: ProcessFunction,
    measurement: ArrayLike,
    measurement_fn: MeasurementFunction,
    measurement_noise: ArrayLike,
    *,
    process_noise: ArrayLike | None = None,
    covariance_inflation: float = 1.0,
    config: UnscentedTransformConfig | None = None,
    state_residual_fn: ResidualFunction | None = None,
    measurement_residual_fn: ResidualFunction | None = None,
    adaptive_config: UKFAdaptiveConfig | None = None,
) -> tuple[UKFState, UKFUpdateDiagnostics]:
    """Convenience wrapper for one predict/update cycle."""
    predicted, sigma_x, wm, wc = ukf_predict(
        state,
        process_fn,
        process_noise=process_noise,
        covariance_inflation=covariance_inflation,
        config=config,
        residual_fn=state_residual_fn,
    )
    return ukf_update(
        predicted,
        sigma_x,
        wm,
        wc,
        measurement,
        measurement_fn,
        measurement_noise,
        state_residual_fn=state_residual_fn,
        measurement_residual_fn=measurement_residual_fn,
        adaptive_config=adaptive_config,
        config=config,
    )


def validate_ukf_measurement_support(
    estimator_type: str,
    measurement_type: str,
    measurement_model_profile: str | None = "geometric_instantaneous",
    *,
    apply_light_time: bool = False,
    apply_stellar_aberration: bool = False,
) -> None:
    """Reject estimator/measurement combinations the UKF cannot evaluate (FA-01).

    Shared safety gate for both enforcement layers: the scenario-config loader
    (``scenario_config._validate_cross_field_rules``) and the UKF runtime
    entry (``run_lunar_ukf``), so directly constructed ``ScenarioConfig``
    objects cannot bypass the rule. The legacy ``apply_light_time`` /
    ``apply_stellar_aberration`` booleans are treated as non-geometric
    physics selections for hand-built pass geometries whose profile field was
    left at its default. No-op for non-UKF estimators and non-position
    measurement types (the M3 two_way_range rejection is separate and
    unchanged).
    """
    if str(estimator_type).lower() != "ukf":
        return
    if str(measurement_type).lower() != "position":
        return
    profile = measurement_model_profile or "geometric_instantaneous"
    if profile != "geometric_instantaneous" or apply_light_time or apply_stellar_aberration:
        raise ValueError(
            f"measurement_model_profile={profile!r} (apply_light_time="
            f"{bool(apply_light_time)}, apply_stellar_aberration="
            f"{bool(apply_stellar_aberration)}): UKF position measurements "
            "currently support only the geometric instantaneous profile. CN "
            "and CN+S profiles require a profile-aware sigma-point observable "
            "and are therefore rejected; use estimator_type='bls_lm' or "
            "'srif' for light-time/aberration position physics."
        )


def run_lunar_ukf(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x0_mci: ArrayLike,
    p0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    measurement_type: str | None = None,
    bias_mode: str | None = None,
    process_noise: ArrayLike | None = None,
    process_noise_model: ProcessNoiseModel = "discrete",
    covariance_form: CovarianceForm = "square_root",
    adaptive_config: UKFAdaptiveConfig | None = None,
    config: UnscentedTransformConfig | None = None,
    frozen_state_indices: Sequence[int] = (),
    regularization_std_by_state: Mapping[int, float] | None = None,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    fast_sigma_propagator: Callable | None = None,
    use_stm_linearization: bool = False,
    j2_moon: float = 0.0,
    srp=None,
    solve_for_k_srp: bool = False,
    propagation_profile=None,
    dmc: DMCOptions | None = None,
) -> LunarUKFResult:
    """Run a sequential UKF over one prepared lunar OD arc.

    WP4.8c (EST-21): ``dmc`` adds the Gauss-Markov empirical acceleration ``w`` of
    ``dmc.py`` as state elements 6:9 (state ``[r, v, w, biases]``); every sigma point
    propagates under its own ``w`` and ``dmc_process_noise`` supplies the process noise
    (``process_noise`` must then be None).  Measurements see the state without ``w``.

    The first 6 elements are the dynamic lunar state. Optional trailing bias
    states follow the BLS/SRIF conventions: global_full, station_angles, or
    station_full. Bias states are modeled as constants unless process noise is
    supplied for them.

    ``j2_moon`` enters the shared sigma/STM process propagation (both the
    standard and square-root forms use the same process function). A caller
    supplying ``fast_sigma_propagator`` owns that propagator's force model and
    must build it with the same ``j2_moon`` (R0A).

    Phase 17-R (opt-in K_SRP solve-for). Same three independent switches as
    the BLS/SRIF two-way range estimators (s13):

    - ``srp=None`` (default): SRP off, identical to every prior phase.
    - ``srp=SRPOptions(...)``, ``solve_for_k_srp=False``: SRP on with a FIXED
      coefficient; the state stays 6-dimensional.
    - ``srp=SRPOptions(...)``, ``solve_for_k_srp=True``: ``x0_mci``/``p0`` must
      be 7-dimensional (state + K at index 6) and ``bias_mode`` must be
      ``None``/``"none"`` -- K and measurement bias are not combined in this
      phase. K propagates as a constant (Q_K = 0 unless the caller's
      ``process_noise`` says otherwise) while EACH sigma point's orbital
      state propagates under THAT point's own K-dependent SRP acceleration
      (s35): the existing bias-state pattern (dynamics on ``x[:6]``, the
      remainder carried through unchanged) already gives this for free, K
      simply also feeds ``propagate_state``'s ``srp=`` for its own point.
      ``final_state[6]`` is the K estimate; ``final_covariance[6, 6]`` its
      variance. Two-way range measurements remain unsupported (unchanged from
      before this phase); counted-Doppler range-rate is the qualified path
      for K sensitivity (Phase 17A-R).
    """
    start_time = perf_counter()
    propagation_profile = resolve_profile(srp, propagation_profile)
    if fast_sigma_propagator is not None and propagation_profile is not None:
        raise ValueError('An external fast sigma provider cannot verify the requested propagation profile or SRP.')
    propagation_kwargs = {} if propagation_profile is None else propagation_profile.propagator_kwargs()
    measurement_type = (measurement_type or pass_geo.measurement_type).lower()
    if measurement_type == "two_way_range":
        raise ValueError(
            "measurement_type='two_way_range' is not supported by the UKF in M3; "
            "use the BLS-LM or SRIF two-way range estimators."
        )
    if measurement_type not in {"position", "range_rate"}:
        raise ValueError("measurement_type must be 'position' or 'range_rate'.")
    if solve_for_k_srp:
        if srp is None or not srp.enabled:
            raise ValueError(
                "solve_for_k_srp=True requires an active srp=SRPOptions(...) "
                "(Phase 17-R s13)."
            )
        if bias_mode not in (None, "none"):
            raise ValueError(
                "K_SRP solve-for is not combined with UKF measurement-bias "
                "states in this phase (minimal scope, s71)."
            )
        if fast_sigma_propagator is not None:
            raise ValueError(
                "solve_for_k_srp is incompatible with a caller-supplied "
                "fast_sigma_propagator, which owns its own force model and "
                "has no K dependence."
            )
        if use_stm_linearization:
            raise ValueError(
                "solve_for_k_srp requires the unscented (sigma-point) process "
                "path; use_stm_linearization bypasses it."
            )
    if dmc is not None:
        if process_noise is not None:
            raise ValueError("dmc= supplies the process noise; process_noise must be None.")
        if solve_for_k_srp or fast_sigma_propagator is not None or use_stm_linearization:
            raise ValueError("dmc= is not combined with solve_for_k_srp, fast_sigma_propagator "
                             "or use_stm_linearization.")
        if propagation_profile is not None:
            raise ValueError("dmc= propagates with DOP853 at rtol/atol; propagation_profile is not supported.")
    # FA-01 runtime defense-in-depth: one check per arc, before any sigma-point
    # work, covering callers that bypass scenario-config validation.
    validate_ukf_measurement_support(
        "ukf",
        measurement_type,
        pass_geo.measurement_model_profile,
        apply_light_time=pass_geo.apply_light_time,
        apply_stellar_aberration=pass_geo.apply_stellar_aberration,
    )
    adaptive = adaptive_config or UKFAdaptiveConfig()

    t_pass = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs = np.asarray(obs_data, dtype=float)
    if obs.ndim != 2:
        raise ValueError("obs_data must be a 2-D array.")
    if measurement_type == "position" and obs.shape[1] < 6:
        raise ValueError("position obs_data must have at least 6 columns.")
    if measurement_type == "range_rate" and obs.shape[1] < 7:
        raise ValueError("range_rate obs_data must have at least 7 columns.")

    order = np.argsort(obs[:, 0], kind="stable")
    x0 = np.asarray(x0_mci, dtype=float).reshape(-1)
    if x0.size < 6:
        raise ValueError("x0_mci must contain at least the 6 dynamic state elements.")
    nx = x0.size
    if dmc is not None and nx < 6 + DMC_SIZE:
        raise ValueError("dmc= requires x0_mci = [r, v, w(3), biases...].")
    if solve_for_k_srp:
        if nx != 7:
            raise ValueError(
                f"solve_for_k_srp=True requires a 7-element state (6-state + "
                f"K_SRP at index 6); got {nx} elements."
            )
        if x0[6] < 0.0:
            raise ValueError(f"x0_mci[6] (K_SRP) must be non-negative; got {x0[6]}.")
    frozen_indices = _validate_state_constraints(
        nx,
        frozen_state_indices,
        regularization_std_by_state,
    )
    regularization = dict(regularization_std_by_state or {})
    constraints_active = bool(frozen_indices or regularization)
    state = UKFState(x0, _symmetrize(np.asarray(p0, dtype=float)))
    if state.p.shape != (nx, nx):
        raise ValueError("p0 must be an NxN covariance matrix matching x0_mci.")
    # K occupies index 6 but is not a measurement-bias state; size the bias
    # config off the dynamics+bias portion only (nx-1), so bias_mode=None
    # still resolves to "none" instead of raising on the extra dimension.
    nx_for_bias = nx - 1 if solve_for_k_srp else (nx - DMC_SIZE if dmc is not None else nx)
    bias_cfg = _resolve_ukf_bias_config(measurement_type, nx_for_bias, len(pass_geo.stations), bias_mode)

    if solve_for_k_srp:
        # s36: verify EVERY initial sigma point respects the K >= 0 domain.
        # Do not clip -- a covariance that produces an infeasible sigma point
        # is a scientifically invalid Gaussian representation of this
        # parameter for THIS prior, and must be reported as such, not masked.
        probe_points, _, _ = sigma_points(x0, state.p, config or UnscentedTransformConfig())
        k_col = probe_points[:, 6]
        if np.any(k_col < 0.0):
            raise ValueError(
                "solve_for_k_srp: the initial covariance produces sigma "
                f"points with negative K_SRP (min={k_col.min():.6g}, "
                f"max={k_col.max():.6g}). This is a direct-K Gaussian "
                "representation limitation (s36), not a numerical bug -- "
                "choose a covariance whose spread keeps K >= 0 for all "
                "sigma points, or classify this qualification as blocked."
            )

    if process_noise_model not in {"discrete", "continuous_white_acceleration"}:
        raise ValueError("process_noise_model must be 'discrete' or 'continuous_white_acceleration'.")
    if covariance_form not in {"standard", "square_root"}:
        raise ValueError("covariance_form must be 'standard' or 'square_root'.")
    q = _coerce_process_noise(process_noise, nx, process_noise_model)
    sqrt_state = SquareRootUKFState(state.x.copy(), _cholesky_psd(state.p, (config or UnscentedTransformConfig()).jitter))
    current_t = float(t_pass[0])
    states: list[np.ndarray] = []
    covariances: list[np.ndarray] = []
    innovations: list[np.ndarray] = []
    innovation_covariances: list[np.ndarray] = []
    predicted_measurements: list[np.ndarray] = []
    nis_values: list[float] = []
    measurement_noise_scales: list[float] = []
    robust_component_weight_rows: list[np.ndarray] = []
    process_noise_scales: list[float] = []
    accepted_updates: list[bool] = []
    accepted_component_rows: list[np.ndarray] = []
    t_updates: list[float] = []
    obs_indices: list[int] = []
    measurement_dim = 3 if measurement_type == "position" else 4
    q_scale = adaptive.initial_process_noise_scale
    epoch_accepted_nis: list[float] = []
    process_function_evaluations = 0
    unique_dynamic_propagations = 0
    dynamic_propagation_cache_hits = 0
    measurement_function_evaluations = 0
    unique_measurement_model_evaluations = 0
    measurement_model_cache_hits = 0

    for obs_idx in order:
        row = obs[obs_idx, :]
        target_t = float(row[0])
        is_time_advance = current_t != target_t
        if is_time_advance and epoch_accepted_nis:
            q_scale = adapt_process_noise_scale(
                q_scale,
                float(np.mean(epoch_accepted_nis)),
                measurement_dim,
                adaptive,
                enabled=q is not None or dmc is not None,
            )
            epoch_accepted_nis = []
        dt_s = abs(target_t - current_t)
        q_step = _discretize_process_noise(q, dt_s, nx, process_noise_model) if is_time_advance else None
        if dmc is not None and is_time_advance:
            mean = sqrt_state.x if covariance_form == "square_root" else state.x
            q_step = np.zeros((nx, nx))
            q_step[:6 + DMC_SIZE, :6 + DMC_SIZE] = dmc_process_noise(dmc, target_t - current_t, state6=mean[:6])
        propagation_cache: dict[bytes, np.ndarray] = {}

        def process_fn(x: np.ndarray, t0: float = current_t, t1: float = target_t) -> np.ndarray:
            nonlocal process_function_evaluations
            nonlocal unique_dynamic_propagations
            nonlocal dynamic_propagation_cache_hits
            process_function_evaluations += 1
            if t0 == t1:
                return x.copy()
            if dmc is not None:
                n_dyn = 6 + DMC_SIZE
                key = np.ascontiguousarray(x[:n_dyn]).tobytes()
                if key in propagation_cache:
                    dynamic_propagation_cache_hits += 1
                    return np.concatenate([propagation_cache[key], x[n_dyn:]])
                propagated_dyn = propagate_dmc_state(
                    [t0, t1], x[:n_dyn], dmc, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                    get_earth_pos, get_sun_pos, rtol=rtol, atol=atol, j2_moon=j2_moon, srp=srp, stm=False,
                )[-1, :]
                unique_dynamic_propagations += 1
                propagation_cache[key] = propagated_dyn
                return np.concatenate([propagated_dyn, x[n_dyn:]])
            if fast_sigma_propagator is not None:
                unique_dynamic_propagations += 1
                return np.concatenate([fast_sigma_propagator(t0, t1, x[:6]), x[6:]])
            point_srp = srp
            if solve_for_k_srp:
                k_point = float(x[6])
                if k_point < 0.0:
                    # s18/s36: a sigma point drifted negative during the
                    # sequential run (not caught by the s36 initial-point
                    # check, which only covers t=0). Refuse rather than
                    # clip: the correct response is a smaller/better-chosen
                    # covariance, classified as a limitation, not a silent
                    # bias toward K=0.
                    raise ValueError(
                        f"solve_for_k_srp: a sigma point's K went negative "
                        f"({k_point:.6g}) during propagation at t={t0:.3f}s. "
                        "This is a direct-K Gaussian representation "
                        "limitation (s36); it is not clipped."
                    )
                point_srp = replace(srp, k_srp_m2_per_kg=k_point)
                # The cache key must include K: sigma points that perturb ONLY
                # the K dimension share the SAME x[:6] as the mean point, so a
                # key based on position/velocity alone would silently reuse a
                # K-independent trajectory for a K-dependent one.
                key = np.ascontiguousarray(x[:7]).tobytes()
            else:
                key = np.ascontiguousarray(x[:6]).tobytes()
            if key in propagation_cache:
                dynamic_propagation_cache_hits += 1
                return np.concatenate([propagation_cache[key], x[6:]])
            propagated_dyn = propagate_state(
                [t0, t1],
                x[:6],
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                rtol=rtol,
                atol=atol,
                j2_moon=j2_moon,
                srp=point_srp,
                **propagation_kwargs,
            )[-1, :]
            unique_dynamic_propagations += 1
            propagation_cache[key] = propagated_dyn
            return np.concatenate([propagated_dyn, x[6:]])

        def _stm_fn(x6: np.ndarray, _t0: float = current_t, _t1: float = target_t) -> np.ndarray:
            if _t0 == _t1:
                return np.concatenate([x6.copy(), _IDENTITY_6_COL])
            x_aug0 = np.concatenate([x6, _IDENTITY_6_COL])
            return propagate_augmented_state(
                [_t0, _t1], x_aug0,
                mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos,
                rtol=rtol, atol=atol,
                j2_moon=j2_moon,
                srp=srp,
                **propagation_kwargs,
            )[-1, :]

        if covariance_form == "square_root":
            predicted, sigma_x, wm, wc = square_root_ukf_predict(
                sqrt_state,
                process_fn,
                process_noise=_scaled_process_noise(q_step, q_scale),
                covariance_inflation=adaptive.covariance_inflation if is_time_advance else 1.0,
                config=config,
                stm_fn=_stm_fn if (use_stm_linearization and is_time_advance) else None,
            )
        else:
            predicted, sigma_x, wm, wc = ukf_predict(
                state,
                process_fn,
                process_noise=_scaled_process_noise(q_step, q_scale),
                covariance_inflation=adaptive.covariance_inflation if is_time_advance else 1.0,
                config=config,
            )
        z, r, measurement_fn, measurement_dim, measurement_stats = _measurement_context(
            measurement_type,
            row,
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol,
            atol,
            bias_cfg,
            j2_moon=j2_moon, srp=srp, solve_for_k_srp=solve_for_k_srp,
            propagation_profile=propagation_profile,
        )
        if dmc is not None:
            measurement_fn = _without_dmc_state(measurement_fn)
        measurement_function_evaluations += int(sigma_x.shape[0])
        if covariance_form == "square_root":
            sqrt_state, diagnostics = square_root_ukf_update(
                predicted,
                sigma_x,
                wm,
                wc,
                z,
                measurement_fn,
                r,
                measurement_residual_fn=_measurement_residual(measurement_type),
                adaptive_config=adaptive,
                config=config,
            )
            state = UKFState(sqrt_state.x.copy(), sqrt_state.p)
        else:
            state, diagnostics = ukf_update(
                predicted,
                sigma_x,
                wm,
                wc,
                z,
                measurement_fn,
                r,
                measurement_residual_fn=_measurement_residual(measurement_type),
                adaptive_config=adaptive,
                config=config,
            )
        if constraints_active:
            state = _apply_state_constraints(
                state,
                UKFState(predicted.x.copy(), predicted.p),
                x0,
                frozen_indices,
                regularization,
                (config or UnscentedTransformConfig()).jitter,
            )
            if covariance_form == "square_root":
                sqrt_state = SquareRootUKFState(
                    state.x.copy(),
                    _cholesky_psd(state.p, (config or UnscentedTransformConfig()).jitter),
                )
            # WP4.4b (EST-13): the regularisation pseudo-measurement is prior information
            # about the initial mean; applied after every update it counted N times.
            regularization = {}
            constraints_active = bool(frozen_indices)
        unique_measurement_model_evaluations += measurement_stats["evaluations"]
        measurement_model_cache_hits += measurement_stats["cache_hits"]
        current_t = target_t
        states.append(state.x.copy())
        covariances.append(state.p.copy())
        innovations.append(diagnostics.innovation.copy())
        innovation_covariances.append(diagnostics.innovation_covariance.copy())
        predicted_measurements.append(diagnostics.predicted_measurement.copy())
        nis_values.append(float(diagnostics.normalized_innovation_squared))
        measurement_noise_scales.append(float(diagnostics.measurement_noise_scale))
        robust_component_weight_rows.append(diagnostics.robust_component_weights.copy())
        process_noise_scales.append(float(q_scale))
        accepted_updates.append(bool(diagnostics.accepted))
        accepted_component_rows.append(diagnostics.accepted_components.copy())
        if diagnostics.accepted:
            epoch_accepted_nis.append(float(diagnostics.normalized_innovation_squared))
        t_updates.append(target_t)
        obs_indices.append(int(obs_idx))

    state_estimates = np.asarray(states, dtype=float).reshape(len(states), nx)
    covariance_history = np.asarray(covariances, dtype=float).reshape(len(covariances), nx, nx)
    innovation_history = np.asarray(innovations, dtype=float).reshape(len(innovations), measurement_dim)
    innovation_covariance_history = np.asarray(innovation_covariances, dtype=float).reshape(
        len(innovation_covariances), measurement_dim, measurement_dim
    )
    predicted_history = np.asarray(predicted_measurements, dtype=float).reshape(len(predicted_measurements), measurement_dim)
    return LunarUKFResult(
        numerical_profile=numerical_metadata(srp,propagation_profile,rtol,atol,
            fast_sigma=fast_sigma_propagator is not None,adaptive_tolerances=False,
            local_state_model=range_rate_physics_config(pass_geo.range_rate_physics).local_state_model
                if measurement_type == 'range_rate' else 'not_applicable'),
        t_update_s=np.asarray(t_updates, dtype=float),
        obs_indices=np.asarray(obs_indices, dtype=int),
        state_estimates=state_estimates,
        covariances=covariance_history,
        innovations=innovation_history,
        innovation_covariances=innovation_covariance_history,
        predicted_measurements=predicted_history,
        normalized_innovation_squared=np.asarray(nis_values, dtype=float),
        measurement_noise_scales=np.asarray(measurement_noise_scales, dtype=float),
        robust_component_weights=np.asarray(robust_component_weight_rows, dtype=float).reshape(
            len(robust_component_weight_rows), measurement_dim
        ),
        process_noise_scales=np.asarray(process_noise_scales, dtype=float),
        accepted_updates=np.asarray(accepted_updates, dtype=bool),
        accepted_components=np.asarray(accepted_component_rows, dtype=bool).reshape(
            len(accepted_component_rows), measurement_dim
        ),
        final_state=state.x.copy(),
        final_covariance=state.p.copy(),
        performance=UKFPerformanceDiagnostics(
            elapsed_s=perf_counter() - start_time,
            process_function_evaluations=process_function_evaluations,
            unique_dynamic_propagations=unique_dynamic_propagations,
            dynamic_propagation_cache_hits=dynamic_propagation_cache_hits,
            measurement_function_evaluations=measurement_function_evaluations,
            unique_measurement_model_evaluations=unique_measurement_model_evaluations,
            measurement_model_cache_hits=measurement_model_cache_hits,
        ),
    )


def _without_dmc_state(measurement_fn: Callable[[np.ndarray], np.ndarray]) -> Callable[[np.ndarray], np.ndarray]:
    def wrapped(x: np.ndarray) -> np.ndarray:
        return measurement_fn(np.concatenate([x[:6], x[6 + DMC_SIZE:]]))
    return wrapped


def _residual(value: np.ndarray, reference: np.ndarray, residual_fn: ResidualFunction | None) -> np.ndarray:
    if residual_fn is None:
        return np.asarray(value, dtype=float) - np.asarray(reference, dtype=float)
    return np.asarray(residual_fn(value, reference), dtype=float)


def _validate_state_constraints(
    state_size: int,
    frozen_state_indices: Sequence[int],
    regularization_std_by_state: Mapping[int, float] | None,
) -> tuple[int, ...]:
    frozen = tuple(sorted(set(int(index) for index in frozen_state_indices)))
    regularization = regularization_std_by_state or {}
    indices = set(frozen) | {int(index) for index in regularization}
    if any(index < 0 or index >= state_size for index in indices):
        raise ValueError("State constraint index is outside the state vector.")
    if any(float(std) <= 0.0 or not np.isfinite(float(std)) for std in regularization.values()):
        raise ValueError("State regularization standard deviations must be finite and positive.")
    return frozen


def _apply_state_constraints(
    updated: UKFState,
    predicted: UKFState,
    prior_mean: np.ndarray,
    frozen_indices: Sequence[int],
    regularization_std_by_state: Mapping[int, float],
    jitter: float,
) -> UKFState:
    x = updated.x.copy()
    p = updated.p.copy()
    frozen = set(frozen_indices)
    for index, std in regularization_std_by_state.items():
        idx = int(index)
        if idx in frozen:
            continue
        covariance_column = p[:, idx].copy()
        innovation_variance = float(p[idx, idx] + float(std) ** 2)
        gain = covariance_column / max(innovation_variance, jitter)
        x += gain * (prior_mean[idx] - x[idx])
        p -= np.outer(covariance_column, covariance_column) / max(innovation_variance, jitter)
        p = _symmetrize(p)
    # WP4.4b (EST-13): a frozen state is a Schmidt-Kalman consider state -- its gain
    # rows are zero.  With K_c = 0 the Joseph form leaves x_c and P_cc at their
    # predicted values and gives the estimated block and the cross-covariance P_xc
    # exactly as the full update did; resetting P_xc to the prediction (as before)
    # discarded the correlation the update had learnt.
    frozen_list = list(frozen_indices)
    if frozen_list:
        x[frozen_list] = predicted.x[frozen_list]
        p[np.ix_(frozen_list, frozen_list)] = predicted.p[np.ix_(frozen_list, frozen_list)]
    return UKFState(x=x, p=_ensure_psd(p, jitter))


def _component_gate_mask(
    innovation: np.ndarray,
    covariance: np.ndarray,
    gate: float | None,
    mode: str,
    jitter: float,
) -> np.ndarray:
    if gate is None:
        return np.ones(innovation.size, dtype=bool)
    if mode == "marginal":
        statistics = innovation**2 / np.clip(np.diag(covariance), jitter, None)
        return statistics <= gate

    active = list(range(innovation.size))
    while len(active) > 1:
        active_covariance = covariance[np.ix_(active, active)]
        active_innovation = innovation[active]
        statistics = _conditional_component_nis(active_innovation, active_covariance, jitter)
        worst_local = int(np.argmax(statistics))
        if statistics[worst_local] <= gate:
            break
        del active[worst_local]
    if len(active) == 1:
        last = active[0]
        if innovation[last] ** 2 / max(covariance[last, last], jitter) > gate:
            active = []
    mask = np.zeros(innovation.size, dtype=bool)
    mask[active] = True
    return mask


def _conditional_component_nis(
    innovation: np.ndarray,
    covariance: np.ndarray,
    jitter: float,
) -> np.ndarray:
    statistics = np.zeros(innovation.size, dtype=float)
    for idx in range(innovation.size):
        others = np.array([j for j in range(innovation.size) if j != idx], dtype=int)
        if others.size == 0:
            statistics[idx] = innovation[idx] ** 2 / max(covariance[idx, idx], jitter)
            continue
        covariance_others = covariance[np.ix_(others, others)]
        cross = covariance[idx, others]
        solved_innovation = np.linalg.solve(covariance_others, innovation[others])
        solved_cross = np.linalg.solve(covariance_others, covariance[others, idx])
        conditional_residual = innovation[idx] - cross @ solved_innovation
        conditional_variance = covariance[idx, idx] - cross @ solved_cross
        statistics[idx] = conditional_residual**2 / max(float(conditional_variance), jitter)
    return statistics


def _robust_measurement_covariance(
    innovation: np.ndarray,
    innovation_covariance: np.ndarray,
    measurement_covariance: np.ndarray,
    adaptive: UKFAdaptiveConfig,
    jitter: float,
) -> tuple[np.ndarray, np.ndarray]:
    """Per-component robust weights ``w_i`` and the inflated measurement covariance ``R_ij / sqrt(w_i w_j)``.

    Student-t: ``w_i = (nu + 1) / (nu + d_i^2)`` with ``d_i^2 = e_i^2 / V_ii``, the EM/IRLS weight of a t model
    with one degree of freedom per component (Lange, Little & Taylor 1989, key ``lange1989``; section number
    UNVERIFIED). Huber: ``w_i = min(1, k / |d_i|)``. Weights are clipped to ``[robust_min_component_weight, 1]``.
    ``V`` is set by ``adaptive.robust_weight_covariance``:

    * ``"innovation"`` (default): ``V = S``, the innovation covariance, as in the Student-t filter, which
      normalises the innovation by its predicted covariance (Roth, Ozkan & Gustafsson 2013, key ``roth2013``;
      UNVERIFIED beyond the abstract).
    * ``"measurement"`` (opt-in): ``V = R``, the measurement covariance passed in (after any adaptive R scale).
      In ``lange1989`` the distance is taken against the scale of the noise itself. Where ``S`` is much larger
      than ``R`` (range rate: median ``S/R`` about 57 after 30 updates, EU M4,
      docs/validation/eu-m4-student-t-dof-2026-12-12.md, finding 3) an outlier is nearly invisible against ``S``.
      Against ``R`` it is visible, but an inlier also has ``E[d^2] = S_ii / R_ii``, so while the prediction
      variance dominates every component is down-weighted, not only the outlier.
    """
    residual = np.asarray(innovation, dtype=float).reshape(-1)
    s_cov = _symmetrize(np.asarray(innovation_covariance, dtype=float))
    r_cov = _symmetrize(np.asarray(measurement_covariance, dtype=float))
    if r_cov.shape != (residual.size, residual.size):
        raise ValueError("measurement_covariance shape must match innovation size.")
    if residual.size == 0:
        return r_cov.copy(), np.ones(0, dtype=float)

    reference = s_cov if adaptive.robust_weight_covariance == "innovation" else r_cov
    variance = np.clip(np.diag(reference), jitter, None)
    statistic = residual**2 / variance
    if adaptive.robust_loss == "student_t":
        dof = float(adaptive.robust_student_t_dof)
        weights = (dof + 1.0) / (dof + statistic)
    else:
        normalized_abs = np.sqrt(statistic)
        threshold = float(adaptive.robust_huber_threshold)
        weights = np.ones_like(normalized_abs)
        outlier = normalized_abs > threshold
        weights[outlier] = threshold / np.clip(normalized_abs[outlier], jitter, None)

    weights = np.clip(weights, adaptive.robust_min_component_weight, 1.0)
    scale = 1.0 / np.sqrt(weights)
    scaled_covariance = scale[:, None] * r_cov * scale[None, :]
    return _symmetrize(scaled_covariance), weights


def _relative_covariance_scale(
    base_covariance: np.ndarray,
    effective_covariance: np.ndarray,
    jitter: float,
) -> float:
    base_diag = np.diag(_symmetrize(np.asarray(base_covariance, dtype=float)))
    effective_diag = np.diag(_symmetrize(np.asarray(effective_covariance, dtype=float)))
    valid = base_diag > jitter
    if not np.any(valid):
        return 1.0
    ratio = np.max(effective_diag[valid] / np.clip(base_diag[valid], jitter, None))
    if not np.isfinite(ratio):
        return 1.0
    return float(max(1.0, ratio))


def _unscented_mean(
    points: np.ndarray,
    weights: np.ndarray,
    residual_fn: ResidualFunction | None,
) -> np.ndarray:
    if residual_fn is None:
        # WP4.4a (EST-11): X0 + sum w_i (X_i - X0).  sum w_i X_i on ~1e6 m states with
        # Wm0 = -1e6 (alpha 1e-3) cancelled to 3e-5 m; the deviations carry no offset.
        return points[0] + weights @ (points - points[0])

    mean = np.asarray(points[0], dtype=float).copy()
    for _ in range(20):
        correction = np.zeros(points.shape[1], dtype=float)
        for idx, point in enumerate(points):
            correction += weights[idx] * _residual(point, mean, residual_fn)
        mean = mean + correction
        if np.linalg.norm(correction, ord=np.inf) <= 1e-12:
            break
    return mean


def _unscented_sqrt_covariance(
    points: np.ndarray,
    mean: np.ndarray,
    weights: np.ndarray,
    *,
    additive_covariance: ArrayLike | None,
    residual_fn: ResidualFunction | None,
    jitter: float,
) -> np.ndarray:
    columns: list[np.ndarray] = []
    signed_columns: list[tuple[np.ndarray, int]] = []
    for idx, point in enumerate(np.asarray(points, dtype=float)):
        weight = float(weights[idx])
        if weight == 0.0:
            continue
        column = np.sqrt(abs(weight)) * _residual(point, mean, residual_fn)
        if weight > 0.0:
            columns.append(column)
        else:
            signed_columns.append((column, -1))
    if additive_covariance is not None:
        q = _symmetrize(np.asarray(additive_covariance, dtype=float))
        if q.shape != (mean.size, mean.size):
            raise ValueError("additive_covariance shape must match transformed point dimension.")
        q_root = _cholesky_psd(q, jitter)
        columns.extend(q_root[:, idx] for idx in range(q_root.shape[1]))

    if columns:
        matrix = np.column_stack(columns)
        _, upper = np.linalg.qr(matrix.T, mode="reduced")
        sqrt_covariance = upper.T
        signs = np.where(np.diag(sqrt_covariance) < 0.0, -1.0, 1.0)
        sqrt_covariance = sqrt_covariance @ np.diag(signs)
    else:
        sqrt_covariance = np.sqrt(jitter) * np.eye(mean.size)
    qr_root = sqrt_covariance
    try:
        for column, sign in signed_columns:
            sqrt_covariance = _cholupdate_lower(sqrt_covariance, column, sign=sign)
    except np.linalg.LinAlgError:
        sqrt_covariance = _refactorize_signed_covariance(qr_root, signed_columns, jitter=jitter)
    return sqrt_covariance


def _symmetrize(matrix: np.ndarray) -> np.ndarray:
    matrix = np.asarray(matrix, dtype=float)
    return 0.5 * (matrix + matrix.T)


def _cholupdate_rescale_exponent(lower: np.ndarray, vector: np.ndarray) -> int:
    """Power-of-two exponent that brings the largest entry into [0.5, 1); 0 when no rescaling is needed.

    The recursion squares entries. Inside [_CHOLUPDATE_MIN_ABS, _CHOLUPDATE_MAX_ABS] the squares and their sums stay
    finite and normal, so the factor is used as it is and the result is bitwise the unscaled one. Outside it (EU M8
    D1-D3) the entries are scaled by a power of two, which is exact, and the result is scaled back.
    """
    max_abs = max(float(np.max(np.abs(lower), initial=0.0)), float(np.max(np.abs(vector), initial=0.0)))
    if max_abs == 0.0 or _CHOLUPDATE_MIN_ABS <= max_abs <= _CHOLUPDATE_MAX_ABS:
        return 0
    return frexp(max_abs)[1]


def _cholupdate_lower(lower: np.ndarray, vector: ArrayLike, *, sign: int) -> np.ndarray:
    """Rank-one update or downdate of a lower Cholesky factor.

    Returns the lower factor of ``L L^T + sign v v^T``. Fails closed with ``np.linalg.LinAlgError`` when ``lower``
    or ``vector`` is not finite, when ``lower`` has a zero diagonal (the recursion divides by it), and when the
    downdate is not positive definite. Factors with entries from about 1e-300 to 1e300 are rescaled by a power of
    two so the squares neither overflow nor become subnormal (EU M8 D1-D5,
    docs/validation/eu-m8-information-spectrum-2026-12-12.md).
    """
    if sign not in {-1, 1}:
        raise ValueError("sign must be +1 or -1.")
    result = np.asarray(lower, dtype=float).copy()
    x = np.asarray(vector, dtype=float).reshape(-1).copy()
    if result.shape != (x.size, x.size):
        raise ValueError("lower shape must match vector size.")
    if not (np.all(np.isfinite(result)) and np.all(np.isfinite(x))):
        raise np.linalg.LinAlgError("Cholesky update input is not finite.")
    if np.any(np.diag(result) == 0.0):
        raise np.linalg.LinAlgError("Cholesky factor has a zero diagonal; the rank-one update is not defined.")
    exponent = _cholupdate_rescale_exponent(result, x)
    if exponent != 0:
        result = np.ldexp(result, -exponent)
        x = np.ldexp(x, -exponent)
    for idx in range(x.size):
        diagonal_sq = result[idx, idx] ** 2 + sign * x[idx] ** 2
        if diagonal_sq <= 0.0:
            raise np.linalg.LinAlgError("Cholesky downdate is not positive definite.")
        r = np.sqrt(diagonal_sq)
        c = r / result[idx, idx]
        s = x[idx] / result[idx, idx]
        result[idx, idx] = r
        if idx + 1 < x.size:
            column = result[idx + 1 :, idx].copy()
            result[idx + 1 :, idx] = (column + sign * s * x[idx + 1 :]) / c
            x[idx + 1 :] = c * x[idx + 1 :] - s * result[idx + 1 :, idx]
    if exponent == 0:
        return result
    result = np.ldexp(result, exponent)
    if not np.all(np.isfinite(result)):
        raise np.linalg.LinAlgError("Cholesky update result overflows float64.")
    return result


def _refactorize_signed_covariance(
    qr_root: np.ndarray,
    signed_columns: Sequence[tuple[np.ndarray, int]],
    *,
    jitter: float,
) -> np.ndarray:
    """Re-factor ``R R^T + sum(sign c c^T)`` after a failed rank-one downdate.

    WP4.4 (EST-10): the SR-UKF negative-weight (Wc0 < 0) downdate of the QR factor
    ``R`` (van der Merwe & Wan 2001, eq. 21-23) can fail in floating point even when the
    weighted sigma-point covariance is positive semidefinite.  The covariance is formed
    explicitly and factored again with the relative (Jacobi-equilibrated) eigenvalue
    floor of ``_ensure_psd``; a warning reports the explicit matrix's smallest
    equilibrated eigenvalue, so a genuinely indefinite covariance is visible, not hidden.
    """
    covariance = qr_root @ qr_root.T
    for column, sign in signed_columns:
        covariance = covariance + float(sign) * np.outer(column, column)
    covariance = _symmetrize(covariance)
    d = _jacobi_scale(covariance)
    min_eig = float(np.min(np.linalg.eigvalsh(covariance / d[:, None] / d[None, :])))
    _LOGGER.warning(
        "SR-UKF Cholesky downdate failed; covariance re-factored from its explicit form "
        "(smallest equilibrated eigenvalue %.3e, floor %.1e).",
        min_eig,
        jitter,
    )
    return _cholesky_psd(_ensure_psd(covariance, jitter), jitter)


def _jacobi_scale(matrix: np.ndarray) -> np.ndarray:
    """sqrt of the diagonal (1 where it is not positive): the matrix's own units."""
    d = np.sqrt(np.clip(np.diag(matrix), 0.0, None))
    d[d == 0.0] = 1.0
    return d


def _cholesky_psd(matrix: np.ndarray, jitter: float) -> np.ndarray:
    # WP4.4a (EST-12): jitter was an ABSOLUTE 1e-12 added to every diagonal, doubling a
    # 1e-12 rad^2 angle variance.  A positive-definite matrix is now factored as it is;
    # only a failed factorization gets jitter, relative to each diagonal (in the
    # Jacobi-equilibrated matrix), so no state is regularised in another's units.
    matrix = _symmetrize(matrix)
    d = _jacobi_scale(matrix)
    equilibrated = matrix / d[:, None] / d[None, :]
    eye = np.eye(matrix.shape[0], dtype=float)
    try:
        return d[:, None] * np.linalg.cholesky(equilibrated)
    except np.linalg.LinAlgError:
        pass
    attempt = jitter
    for _ in range(8):
        try:
            return d[:, None] * np.linalg.cholesky(equilibrated + attempt * eye)
        except np.linalg.LinAlgError:
            attempt *= 10.0
    vals, vecs = np.linalg.eigh(equilibrated)
    vals = np.clip(vals, attempt, None)
    return d[:, None] * (vecs @ np.diag(np.sqrt(vals)))


def _ensure_psd(matrix: np.ndarray, jitter: float) -> np.ndarray:
    # WP4.4a (EST-12): the eigenvalue floor is relative, in the Jacobi-equilibrated matrix.
    matrix = _symmetrize(matrix)
    d = _jacobi_scale(matrix)
    equilibrated = matrix / d[:, None] / d[None, :]
    vals, vecs = np.linalg.eigh(equilibrated)
    if np.min(vals) >= jitter:
        return matrix
    vals = np.clip(vals, jitter, None)
    return _symmetrize(d[:, None] * ((vecs * vals) @ vecs.T) * d[None, :])


def normalized_innovation_squared(innovation: ArrayLike, innovation_covariance: ArrayLike) -> float:
    """Return innovation.T @ inv(S) @ innovation for consistency monitoring."""
    residual = np.asarray(innovation, dtype=float).reshape(-1)
    covariance = _symmetrize(np.asarray(innovation_covariance, dtype=float))
    if covariance.shape != (residual.size, residual.size):
        raise ValueError("innovation_covariance shape must match innovation size.")
    return float(residual @ np.linalg.solve(covariance, residual))


def normalized_estimation_error_squared(
    estimate: ArrayLike,
    truth: ArrayLike,
    covariance: ArrayLike,
    *,
    residual_fn: ResidualFunction | None = None,
) -> float:
    """Return estimation-error NEES when a truth state is available."""
    error = _residual(np.asarray(estimate, dtype=float), np.asarray(truth, dtype=float), residual_fn).reshape(-1)
    covariance_arr = _symmetrize(np.asarray(covariance, dtype=float))
    if covariance_arr.shape != (error.size, error.size):
        raise ValueError("covariance shape must match estimate size.")
    return float(error @ np.linalg.solve(covariance_arr, error))


def _scaled_process_noise(process_noise: np.ndarray | None, scale: float) -> np.ndarray | None:
    if process_noise is None:
        return None
    return float(scale) * np.asarray(process_noise, dtype=float)


def discretize_white_acceleration_process_noise(
    acceleration_psd: ArrayLike,
    dt_s: float,
    *,
    state_size: int = 6,
) -> np.ndarray:
    """Discretize continuous white acceleration PSD for [position, velocity] states."""
    if dt_s < 0.0:
        raise ValueError("dt_s must be non-negative.")
    if state_size < 6:
        raise ValueError("state_size must be at least 6.")
    spectral_density = np.asarray(acceleration_psd, dtype=float)
    if spectral_density.ndim == 0:
        spectral_density = float(spectral_density) * np.eye(3)
    elif spectral_density.shape == (3,):
        spectral_density = np.diag(spectral_density)
    if spectral_density.shape != (3, 3):
        raise ValueError("acceleration_psd must be scalar, length 3, or 3x3.")
    spectral_density = _symmetrize(spectral_density)
    if np.any(np.linalg.eigvalsh(spectral_density) < -1e-15):
        raise ValueError("acceleration_psd must be positive semidefinite.")

    dt = float(dt_s)
    q = np.zeros((state_size, state_size), dtype=float)
    q[:3, :3] = (dt**3 / 3.0) * spectral_density
    q[:3, 3:6] = (dt**2 / 2.0) * spectral_density
    q[3:6, :3] = q[:3, 3:6]
    q[3:6, 3:6] = dt * spectral_density
    return q


def _coerce_process_noise(
    process_noise: ArrayLike | None,
    state_size: int,
    model: ProcessNoiseModel,
) -> np.ndarray | None:
    if process_noise is None:
        return None
    q = np.asarray(process_noise, dtype=float)
    if model == "continuous_white_acceleration":
        if q.ndim == 0 or q.shape in {(3,), (3, 3)}:
            return q
        raise ValueError(
            "continuous_white_acceleration process_noise must be scalar, length 3, or 3x3 acceleration PSD."
        )
    if q.shape == (state_size, state_size):
        return q
    if state_size > 6 and q.shape == (6, 6):
        q_aug = np.zeros((state_size, state_size), dtype=float)
        q_aug[:6, :6] = q
        return q_aug
    raise ValueError("process_noise must be either 6x6 or NxN matching x0_mci.")


def _discretize_process_noise(
    process_noise: np.ndarray | None,
    dt_s: float,
    state_size: int,
    model: ProcessNoiseModel,
) -> np.ndarray | None:
    if process_noise is None:
        return None
    if model == "continuous_white_acceleration":
        return discretize_white_acceleration_process_noise(process_noise, dt_s, state_size=state_size)
    return process_noise


def adapt_process_noise_scale(
    current_scale: float,
    nis: float,
    measurement_dim: int,
    adaptive: UKFAdaptiveConfig,
    *,
    enabled: bool,
) -> float:
    if not enabled or not adaptive.adaptive_process_noise:
        return float(current_scale)
    if measurement_dim <= 0:
        return float(current_scale)
    normalized_nis = float(nis) / float(measurement_dim)
    if not np.isfinite(normalized_nis) or normalized_nis <= 0.0:
        return float(current_scale)
    new_scale = float(current_scale) * normalized_nis ** adaptive.process_noise_adaptation_gain
    return float(np.clip(new_scale, adaptive.min_process_noise_scale, adaptive.max_process_noise_scale))


def _resolve_ukf_bias_config(
    measurement_type: str,
    state_size: int,
    num_stations: int,
    bias_mode: str | None,
) -> dict:
    nx_dyn = 6
    if state_size < nx_dyn:
        raise ValueError("state vector must contain at least 6 dynamic elements.")
    measurement_dim = 3 if measurement_type == "position" else 4

    if bias_mode is None:
        if state_size == nx_dyn:
            bias_mode = "none"
        elif state_size == nx_dyn + measurement_dim:
            bias_mode = "global_full"
        else:
            raise ValueError(
                "Provide bias_mode for station-specific UKF bias states. "
                "Supported modes: global_full, station_angles, station_full."
            )

    mode = bias_mode.lower()
    aliases = {
        "global": "global_full",
        "global_rr_full": "global_full",
        "station": "station_full",
        "station_rr_full": "station_full",
    }
    mode = aliases.get(mode, mode)

    if mode == "none":
        expected = nx_dyn
        block_size = 0
    elif mode == "global_full":
        expected = nx_dyn + measurement_dim
        block_size = measurement_dim
    elif mode == "station_angles":
        expected = nx_dyn + 2 * num_stations
        block_size = 2
    elif mode == "station_full":
        expected = nx_dyn + measurement_dim * num_stations
        block_size = measurement_dim
    else:
        raise ValueError(f"Unsupported UKF bias mode: {bias_mode}")

    if state_size != expected:
        raise ValueError(f"bias_mode={mode} expects state size {expected}, got {state_size}.")
    return {
        "mode": mode,
        "size": state_size - nx_dyn,
        "block_size": block_size,
        "measurement_type": measurement_type,
        "measurement_dim": measurement_dim,
        "num_stations": num_stations,
    }


def _apply_ukf_measurement_bias(
    measurement: np.ndarray,
    obs_row: np.ndarray,
    state: ArrayLike,
    bias_cfg: dict,
) -> np.ndarray:
    bias = np.asarray(state, dtype=float).reshape(-1)[6:]
    if bias.size == 0 or bias_cfg["mode"] == "none":
        return np.asarray(measurement, dtype=float)

    value = np.asarray(measurement, dtype=float).copy()
    mode = bias_cfg["mode"]
    measurement_type = bias_cfg["measurement_type"]
    if mode == "global_full":
        return value + bias.reshape(value.shape)

    station_col = 4 if measurement_type == "position" else 5
    station_id = int(obs_row[station_col]) - 1
    if station_id < 0 or station_id >= bias_cfg["num_stations"]:
        raise ValueError("Observation station id is out of range for UKF bias state.")

    if mode == "station_angles":
        col0 = station_id * 2
        value[-2:] += bias[col0 : col0 + 2]
    elif mode == "station_full":
        block_size = int(bias_cfg["block_size"])
        col0 = station_id * block_size
        value += bias[col0 : col0 + block_size]
    return value


def _position_measurement_from_state(state_mci: ArrayLike, obs_row: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    station_id = int(obs_row[4]) - 1
    time_idx = int(obs_row[5]) - 1
    station = pass_geo.stations[station_id]
    r_mci = np.asarray(state_mci, dtype=float).reshape(-1)[:3]
    dr_eci = r_mci - pass_geo.earth_pos_mci_m[time_idx, :]
    r_ecef = pass_geo.x_j2000_to_itrf93[time_idx, :3, :3] @ dr_eci
    rho_ecef = r_ecef - station.r_ecef_m
    az_rad, el_rad, range_m = ecef2razel_sez(rho_ecef, station.lat_rad, station.lon_rad)
    return np.array([range_m, az_rad, el_rad], dtype=float)


def _position_measurement_covariance(obs_row: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    station_id = int(obs_row[4]) - 1
    station = pass_geo.stations[station_id]
    sigma = np.array([station.sigma_range_m, station.sigma_angle_rad, station.sigma_angle_rad], dtype=float)
    if np.any(~np.isfinite(sigma)) or np.any(sigma <= 0.0):
        raise ValueError("Position measurement sigmas must be finite and positive.")
    return np.diag(sigma**2)


def _position_measurement_residual(value: np.ndarray, reference: np.ndarray) -> np.ndarray:
    diff = np.asarray(value, dtype=float).reshape(3) - np.asarray(reference, dtype=float).reshape(3)
    diff[1] = wrap_to_pi(diff[1])
    diff[2] = wrap_to_pi(diff[2])
    return diff


def _measurement_context(
    measurement_type: str,
    obs_row: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    bias_cfg: dict,
    *, j2_moon: float = 0.0, srp=None, solve_for_k_srp: bool = False,
    propagation_profile=None,
) -> tuple[np.ndarray, np.ndarray, MeasurementFunction, int, dict[str, int]]:
    physical_cache: dict[bytes, np.ndarray] = {}
    stats = {"evaluations": 0, "cache_hits": 0}

    def cached_physical_measurement(x: np.ndarray) -> np.ndarray:
        dynamic_size = 7 if solve_for_k_srp else 6
        key = np.ascontiguousarray(np.asarray(x, dtype=float).reshape(-1)[:dynamic_size]).tobytes()
        if key in physical_cache:
            stats["cache_hits"] += 1
            return physical_cache[key]
        stats["evaluations"] += 1
        if measurement_type == "position":
            value = _position_measurement_from_state(x, obs_row, pass_geo)
        else:
            value = _range_rate_measurement_from_state(
                np.asarray(x, dtype=float).reshape(-1)[:6],
                obs_row,
                pass_geo,
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                rtol,
                atol,
                j2_moon=j2_moon,
                srp=replace(srp, k_srp_m2_per_kg=float(x[6])) if solve_for_k_srp else srp,
                propagation_profile=propagation_profile,
            )
        physical_cache[key] = value
        return value

    if measurement_type == "position":
        z = obs_row[1:4]
        r = _position_measurement_covariance(obs_row, pass_geo)
        measurement_fn = lambda x, row=obs_row: _apply_ukf_measurement_bias(
            cached_physical_measurement(x),
            row,
            x,
            bias_cfg,
        )
        return z, r, measurement_fn, 3, stats
    z = obs_row[1:5]
    r = _range_rate_measurement_covariance(obs_row, pass_geo)
    measurement_fn = lambda x, row=obs_row: _apply_ukf_measurement_bias(
        cached_physical_measurement(x),
        row,
        x,
        bias_cfg,
    )
    return z, r, measurement_fn, 4, stats


def _measurement_residual(measurement_type: str) -> ResidualFunction:
    if measurement_type == "position":
        return _position_measurement_residual
    return _range_rate_measurement_residual


def _range_rate_measurement_from_state(
    state_mci: ArrayLike,
    obs_row: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    bias_cfg: dict | None = None,
    *, j2_moon: float = 0.0, srp=None, propagation_profile=None,
) -> np.ndarray:
    station_id = int(obs_row[5]) - 1
    time_idx = int(obs_row[6]) - 1
    station = pass_geo.stations[station_id]
    rr_physics = range_rate_physics_config(pass_geo.range_rate_physics)
    companion_geometry = normalize_companion_geometry(
        getattr(pass_geo, "companion_geometry", "instantaneous")
    )
    state_full = np.asarray(state_mci, dtype=float).reshape(-1)
    state = state_full[:6]
    earth_state = np.concatenate([pass_geo.earth_pos_mci_m[time_idx, :], pass_geo.earth_vel_mci_mps[time_idx, :]])
    state_sat_eci = state - earth_state
    state_sat_ecef = pass_geo.x_j2000_to_itrf93[time_idx, :, :] @ state_sat_eci
    rho_ecef = state_sat_ecef[:3] - station.r_ecef_m
    v_rel_ecef = state_sat_ecef[3:]
    range_m = float(np.linalg.norm(rho_ecef))
    local_histories = None
    if companion_geometry == "apparent_one_way" or rr_physics.mode != "geometric_instantaneous":
        history_count_interval_s = (
            rr_physics.count_interval_s
            if rr_physics.mode != "geometric_instantaneous"
            else max(1.0, 2.0 * range_m / rr_physics.light_speed_mps)
        )
        local_histories = _two_way_local_histories(
            float(obs_row[0]),
            state,
            range_m,
            pass_geo,
            history_count_interval_s,
            rr_physics.light_speed_mps,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol,
            atol,
            rr_physics.local_state_model,
            rr_physics=rr_physics,
            j2_moon=j2_moon, srp=srp, propagation_profile=propagation_profile,
        )
    if companion_geometry == "instantaneous":
        az_rad, el_rad, _ = ecef2razel_sez(rho_ecef, station.lat_rad, station.lon_rad)
    else:
        local_t, local_state, local_earth_pos, local_earth_vel, local_xforms = local_histories
        t_rx = np.array([float(obs_row[0])])
        earth_rx = _interp_pass_earth_state(local_t, local_earth_pos, local_earth_vel, t_rx)[0][0]
        xform_rx = _interp_pass_transforms(local_t, local_xforms, t_rx)[0]
        range_m, az_rad, el_rad = _range_rate_companion_observable(
            float(obs_row[0]),
            station,
            local_t,
            local_state,
            earth_rx,
            xform_rx,
            companion_geometry=companion_geometry,
        )
    if rr_physics.mode == "geometric_instantaneous":
        rr_mps = instantaneous_geometric_range_rate(rho_ecef, v_rel_ecef)
    else:
        local_t, local_state, local_earth_pos, local_earth_vel, local_xforms = local_histories
        rr_mps = two_way_counted_doppler_observable(
            float(obs_row[0]),
            station,
            local_t,
            local_state,
            local_earth_pos,
            local_earth_vel,
            local_xforms,
            rr_physics,
            # R3: the UKF local window is resampled from pass_geo onto the same
            # scenario-seconds base, so the scenario ET origin still applies and
            # this route honours the configured station method (R3-P09/R3-P24).
            # In exact mode local_xforms is no longer read for the station
            # state; it still feeds the companion range/az/el observable.
            et0_s=pass_geo.et0_s,
        )
    measurement = np.array([range_m, rr_mps, az_rad, el_rad], dtype=float)
    if bias_cfg is None:
        bias_cfg = _resolve_ukf_bias_config("range_rate", state_full.size, len(pass_geo.stations), None)
    return _apply_ukf_measurement_bias(measurement, obs_row, state_full, bias_cfg)


def _range_rate_measurement_covariance(obs_row: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    station_id = int(obs_row[5]) - 1
    station = pass_geo.stations[station_id]
    if station.sigma_range_rate_mps is None:
        raise ValueError("range-rate UKF measurements require station.sigma_range_rate_mps.")
    sigma = np.array(
        [station.sigma_range_m, station.sigma_range_rate_mps, station.sigma_angle_rad, station.sigma_angle_rad],
        dtype=float,
    )
    if np.any(~np.isfinite(sigma)) or np.any(sigma <= 0.0):
        raise ValueError("Range-rate measurement sigmas must be finite and positive.")
    return np.diag(sigma**2)


def _range_rate_measurement_residual(value: np.ndarray, reference: np.ndarray) -> np.ndarray:
    diff = np.asarray(value, dtype=float).reshape(4) - np.asarray(reference, dtype=float).reshape(4)
    diff[2] = wrap_to_pi(diff[2])
    diff[3] = wrap_to_pi(diff[3])
    return diff


def _two_way_local_histories(
    receive_mid_time_s: float,
    state_mid_mci: np.ndarray,
    range_estimate_m: float,
    pass_geo: PassGeometry,
    count_interval_s: float,
    light_speed_mps: float,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    local_state_model: str = "ode",
    rr_physics: RangeRatePhysicsConfig | None = None,
    *, j2_moon: float = 0.0, srp=None, propagation_profile=None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    half_count = 0.5 * count_interval_s
    raw_count_start_s = receive_mid_time_s - half_count
    raw_count_end_s = receive_mid_time_s + half_count
    # The counted observable clock-corrects the count endpoints before the
    # light-time solve, so the local envelope must cover the corrected receive
    # epochs (either side, depending on the offset/drift sign) — not just the
    # raw count window (FA-03B / P0B-2E2).
    count_start_anchor_s = raw_count_start_s
    count_end_anchor_s = raw_count_end_s
    if rr_physics is not None and rr_physics.mode != "geometric_instantaneous":
        corrected_count_start_s = _clock_corrected_receive_time(raw_count_start_s, rr_physics)
        corrected_count_end_s = _clock_corrected_receive_time(raw_count_end_s, rr_physics)
        count_start_anchor_s = min(raw_count_start_s, corrected_count_start_s)
        count_end_anchor_s = max(raw_count_end_s, corrected_count_end_s)
    one_way_light_time_s = max(float(range_estimate_m) / light_speed_mps, 0.0)
    light_time_margin_s = max(2.0, 2.5 * one_way_light_time_s + 1.0)
    start_t = count_start_anchor_s - light_time_margin_s
    end_t = count_end_anchor_s
    step_s = min(5.0, max(1.0, count_interval_s / 6.0))
    n_grid = max(2, int(np.ceil((end_t - start_t) / step_s)) + 1)
    local_t = np.linspace(start_t, end_t, n_grid)
    local_t = np.unique(
        np.concatenate(
            [
                local_t,
                np.array(
                    [
                        count_start_anchor_s,
                        raw_count_start_s,
                        receive_mid_time_s,
                        raw_count_end_s,
                        count_end_anchor_s,
                    ],
                    dtype=float,
                ),
            ]
        )
    )
    local_t.sort()

    source_t = np.asarray(pass_geo.t_s, dtype=float).reshape(-1)
    support_start_s = float(source_t[0])
    support_end_s = float(source_t[-1])
    requested_start_s = float(local_t[0])
    requested_end_s = float(local_t[-1])
    normalized_start_s = requested_start_s
    normalized_end_s = requested_end_s
    for history_name in (
        "earth_position_mci",
        "earth_velocity_mci",
        "j2000_to_itrf93_state_transform",
    ):
        normalized_start_s = normalize_supported_epoch(
            requested_start_s,
            support_start_s,
            support_end_s,
            history_name=history_name,
            model_context="two_way_counted_doppler_ukf_local",
            consumer="_two_way_local_histories",
            event_label="ukf-local-source-interval",
        )
        normalized_end_s = normalize_supported_epoch(
            requested_end_s,
            support_start_s,
            support_end_s,
            history_name=history_name,
            model_context="two_way_counted_doppler_ukf_local",
            consumer="_two_way_local_histories",
            event_label="ukf-local-source-interval",
        )

    source_lookup_t = local_t
    if normalized_start_s != requested_start_s or normalized_end_s != requested_end_s:
        source_lookup_t = np.clip(local_t, normalized_start_s, normalized_end_s)

    # A single Taylor polynomial cannot represent an illumination contact.
    # Preserve the requested forces by using the event-aware ODE history for
    # shadowed SRP, rather than silently using a shadow-free local model.
    shadowed_srp = srp is not None and srp.enabled and srp.shadow_model == "CONICAL_PENUMBRA"
    if local_state_model == "taylor3" and not shadowed_srp:
        local_state = _taylor3_local_state_history(
            local_t,
            receive_mid_time_s,
            state_mid_mci,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            j2_moon=j2_moon, srp=srp,
        )
    else:
        local_state = _propagate_local_state_history(
            local_t,
            receive_mid_time_s,
            state_mid_mci,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol,
            atol,
            j2_moon=j2_moon, srp=srp, propagation_profile=propagation_profile,
        )

    # WP1.1 (MEAS-04): the same cubic-Hermite Earth state as the batch counted-Doppler path, and a
    # rotation-preserving transform instead of element-wise linear interpolation.
    local_earth_pos, local_earth_vel = _interp_pass_earth_state(
        pass_geo.t_s, pass_geo.earth_pos_mci_m, pass_geo.earth_vel_mci_mps, source_lookup_t
    )
    local_xforms = _interp_pass_transforms(pass_geo.t_s, pass_geo.x_j2000_to_itrf93, source_lookup_t)
    return local_t, local_state, local_earth_pos, local_earth_vel, local_xforms


def _taylor3_local_state_history(
    local_t_s: np.ndarray,
    mid_time_s: float,
    state_mid_mci: np.ndarray,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *, j2_moon: float = 0.0, srp=None,
) -> np.ndarray:
    local_t = np.asarray(local_t_s, dtype=float).reshape(-1)
    state_mid = np.asarray(state_mid_mci, dtype=float).reshape(6)
    def acceleration_at(t, state):
        earth = np.asarray(get_earth_pos(float(t)), dtype=float).reshape(-1, 3)[0]
        sun = np.asarray(get_sun_pos(float(t)), dtype=float).reshape(-1, 3)[0]
        return f3body_moon(state, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                          earth, sun, j2_moon=j2_moon, srp=srp)[3:6]
    acceleration = acceleration_at(mid_time_s, state_mid)
    # Total derivative includes motion of Earth/Sun as well as the spacecraft.
    # Difference the same force law, never a Jacobian with fewer force terms.
    h = .01
    flow = np.r_[state_mid[3:6], acceleration]
    jerk = (acceleration_at(mid_time_s+h, state_mid+h*flow)
            - acceleration_at(mid_time_s-h, state_mid-h*flow))/(2*h)
    dt = (local_t - float(mid_time_s)).reshape(-1, 1)
    state_history = np.zeros((local_t.size, 6), dtype=float)
    state_history[:, :3] = (
        state_mid[:3]
        + dt * state_mid[3:6]
        + 0.5 * dt**2 * acceleration
        + (dt**3 / 6.0) * jerk
    )
    state_history[:, 3:6] = state_mid[3:6] + dt * acceleration + 0.5 * dt**2 * jerk
    return state_history


def _propagate_local_state_history(
    local_t_s: np.ndarray,
    mid_time_s: float,
    state_mid_mci: np.ndarray,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    *, j2_moon: float = 0.0, srp=None, propagation_profile=None,
) -> np.ndarray:
    local_t = np.asarray(local_t_s, dtype=float).reshape(-1)
    state_mid = np.asarray(state_mid_mci, dtype=float).reshape(6)
    if propagation_profile is None and srp is not None and srp.enabled:
        propagation_profile = PropagationProfile()
    propagation_kwargs = {} if propagation_profile is None else propagation_profile.propagator_kwargs()
    state_history = np.zeros((local_t.size, 6), dtype=float)
    before_idx = np.where(local_t < mid_time_s)[0]
    # Epoch equality is exact: a relative tolerance grows with the scenario
    # origin and used to overwrite already propagated pre-midpoint samples.
    mid_idx = np.where(local_t == mid_time_s)[0]
    after_idx = np.where(local_t > mid_time_s)[0]

    if before_idx.size:
        backward_times = np.concatenate([[mid_time_s], local_t[before_idx][::-1]])
        backward_history = propagate_state(
            backward_times,
            state_mid,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=rtol,
            atol=atol,
            j2_moon=j2_moon, srp=srp, **propagation_kwargs,
        )
        state_history[before_idx, :] = backward_history[1:, :][::-1, :]
    if mid_idx.size:
        state_history[mid_idx, :] = state_mid
    if after_idx.size:
        forward_times = np.concatenate([[mid_time_s], local_t[after_idx]])
        forward_history = propagate_state(
            forward_times,
            state_mid,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=rtol,
            atol=atol,
            j2_moon=j2_moon, srp=srp, **propagation_kwargs,
        )
        state_history[after_idx, :] = forward_history[1:, :]
    return state_history


def _require_pass_support(source_t: np.ndarray, target_t: np.ndarray, consumer: str) -> None:
    # Phase 17-HARDEN-D19: the production callers (_two_way_local_histories)
    # normalize their lookup interval onto closed support first, so edge
    # extrapolation is reached only within the two-ULP representation
    # allowance; any farther (or non-finite) target raises.
    for target in target_t[~((target_t >= source_t[0]) & (target_t <= source_t[-1]))]:
        require_supported_epoch(
            float(target),
            float(source_t[0]),
            float(source_t[-1]),
            history_name="ukf_pass_history",
            model_context="ukf_pass_interpolation",
            consumer=consumer,
        )


def _interp_pass_earth_state(
    source_t_s: ArrayLike, earth_pos: ArrayLike, earth_vel: ArrayLike, target_t_s: ArrayLike
) -> tuple[np.ndarray, np.ndarray]:
    """Cubic-Hermite Earth position and velocity, the batch counted-Doppler interpolation (HARDEN-D23)."""
    source_t = np.asarray(source_t_s, dtype=float).reshape(-1)
    target_t = np.asarray(target_t_s, dtype=float).reshape(-1)
    _require_pass_support(source_t, target_t, "filters._interp_pass_earth_state")
    history = np.hstack([np.asarray(earth_pos, dtype=float), np.asarray(earth_vel, dtype=float)])
    out = np.array([_interp_state(source_t, history, float(t)) for t in target_t]).reshape(target_t.size, 6)
    return out[:, :3], out[:, 3:6]


def _interp_pass_transforms(source_t_s: ArrayLike, xforms: ArrayLike, target_t_s: ArrayLike) -> np.ndarray:
    """Interpolate 6x6 J2000->ITRF93 state transforms [[R, 0], [dR, R]] as rotations.

    R follows the constant-rate rotation between the bracketing samples (geodesic
    interpolation, so it stays orthonormal); dR = W R with W = dR R^T, the
    skew-symmetric rate matrix, interpolated linearly. Grid samples are returned
    exactly. Element-wise linear interpolation is not a rotation between nodes
    (assessment MEAS-04: 15-244 m of station position at a 60-240 s midpoint).
    """
    from scipy.spatial.transform import Rotation

    source_t = np.asarray(source_t_s, dtype=float).reshape(-1)
    target_t = np.asarray(target_t_s, dtype=float).reshape(-1)
    x = np.asarray(xforms, dtype=float).reshape(source_t.size, 6, 6)
    _require_pass_support(source_t, target_t, "filters._interp_pass_transforms")
    out = np.empty((target_t.size, 6, 6), dtype=float)
    for k, t in enumerate(target_t):
        node = np.flatnonzero(source_t == t)
        if node.size:
            out[k] = x[node[0]]
            continue
        i1 = int(np.clip(np.searchsorted(source_t, t, side="right"), 1, source_t.size - 1))
        i0 = i1 - 1
        s = (t - source_t[i0]) / (source_t[i1] - source_t[i0])
        r0, r1 = x[i0, :3, :3], x[i1, :3, :3]
        step = Rotation.from_matrix(r1 @ r0.T).as_rotvec()
        r = Rotation.from_rotvec(s * step).as_matrix() @ r0
        w = (1.0 - s) * (x[i0, 3:6, :3] @ r0.T) + s * (x[i1, 3:6, :3] @ r1.T)
        w = 0.5 * (w - w.T)
        out[k] = 0.0
        out[k, :3, :3] = r
        out[k, 3:6, 3:6] = r
        out[k, 3:6, :3] = w @ r
    return out


def _interp_pass_values(source_t_s: ArrayLike, values: ArrayLike, target_t_s: ArrayLike) -> np.ndarray:
    """Element-wise linear interpolation of pass histories (not for rotations; see _interp_pass_transforms)."""
    source_t = np.asarray(source_t_s, dtype=float).reshape(-1)
    target_t = np.asarray(target_t_s, dtype=float).reshape(-1)
    array = np.asarray(values, dtype=float)
    original_shape = array.shape[1:]
    flat = array.reshape(source_t.size, -1)
    out = np.empty((target_t.size, flat.shape[1]), dtype=float)
    _require_pass_support(source_t, target_t, "filters._interp_pass_values")
    left_mask = target_t < source_t[0]
    right_mask = target_t > source_t[-1]
    for col in range(flat.shape[1]):
        col_vals = flat[:, col]
        out[:, col] = np.interp(target_t, source_t, col_vals)
        if left_mask.any():
            sl = (col_vals[1] - col_vals[0]) / (source_t[1] - source_t[0])
            out[left_mask, col] = col_vals[0] + sl * (target_t[left_mask] - source_t[0])
        if right_mask.any():
            sl = (col_vals[-1] - col_vals[-2]) / (source_t[-1] - source_t[-2])
            out[right_mask, col] = col_vals[-1] + sl * (target_t[right_mask] - source_t[-1])
    return out.reshape((target_t.size, *original_shape))
