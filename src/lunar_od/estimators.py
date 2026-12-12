"""Estimator helpers for the Python Lunar OD port.

Lunar solid tide (F3 WP3.2 S1, opt-in, default-off): every batch estimator that takes
``propagation_profile`` also takes ``lunar_tide`` (a ``lunar_tide.LunarTideOptions``) and
forwards it to every propagation of the solve: nominal, candidate, rescore, Jacobian, K
sensitivity and posterior.  ``None`` leaves every call exactly as before.

Lunar albedo/IR radiation pressure (F3 WP3.2 S2, opt-in, default-off): the same functions
take ``lunar_radiation`` (a ``lunar_radiation.LunarRadiationOptions``) and forward it the
same way.  It scales with the SRP coefficient, so it needs an active ``srp``.

Earth shadow on the SRP (F3 WP3.2 S3, opt-in, default-off): the same functions take
``earth_shadow`` (an ``earth_shadow.EarthShadowOptions``) and forward it the same way.  It
scales the SRP, so it needs an active ``srp``.

SRP light time (F3 WP3.2 S4, opt-in, default-off): the same functions take ``srp_light_time``
(an ``srp_light_time.SRPLightTimeOptions``) and forward it the same way.  It replaces the SRP
force by its light-time form, so it needs an active ``srp``.
"""

from __future__ import annotations

import math
import warnings
from collections.abc import Callable
from dataclasses import dataclass, replace

from .propagation_contract import model_options, propagator_options, resolve_profile

import numpy as np
from numpy.typing import ArrayLike
# Phase 17-R1COV.  scipy is already a hard dependency of lunar_od (dynamics,
# filters, ephemeris), so this adds no new requirement; it is imported here for
# the triangular solves of the square-root covariance path, which must never
# form or invert the normal matrix.
from scipy.linalg import solve_triangular

from .accelerated import apply_stm_to_jacobian
from .dynamics import (
    propagate_augmented_state,
    propagate_state,
    propagate_state_with_k_sensitivity,
)
from .geometry import wrap_to_pi
from .noise_models import _gauss_markov_links
from .measurements import (
    PassGeometry,
    compute_position_residuals_analytic,
    position_initial_state_jacobian_from_augmented_history,
)
from .measurements import compute_range_rate_residuals
from .measurements import (
    compute_range_rate_residuals_analytic,
    measurement_sigma_vector,
    range_rate_companion_initial_state_jacobian,
)
from .radiometrics import RangeRatePhysicsConfig, range_rate_physics_config
from .radiometrics import two_way_counted_doppler_initial_state_jacobian
from .two_way_range import (
    compute_two_way_range_residuals,
    two_way_range_nominal_and_initial_jacobian,
)


_IDENTITY_6_COL: np.ndarray = np.eye(6).reshape(-1, order="F")


def _adaptive_tol(iteration: int, max_iter: int, rtol: float, atol: float) -> tuple[float, float]:
    """Loosen ODE tolerances for early BLS iterations; tighten as convergence nears."""
    if max_iter <= 1:
        return rtol, atol
    frac = (iteration - 1) / (max_iter - 1)
    if frac < 0.40:
        return max(rtol, 1e-8), max(atol, 1e-9)
    if frac < 0.75:
        return max(rtol, 1e-10), max(atol, 1e-11)
    return rtol, atol


@dataclass(frozen=True)
class EstimatorStats:
    iterations: int
    # Batch: accepted data + explicit-prior objective; UKF: accumulated NIS.
    final_cost: float
    position_step_norm_m: float
    velocity_step_norm_mps: float
    condition_number: float = float("nan")
    rank: int = 0
    rejected_components: int = 0
    active_weight_fraction: float = 1.0
    posterior_information: np.ndarray | None = None
    posterior_covariance: np.ndarray | None = None
    posterior_sqrt_information: np.ndarray | None = None
    termination_detail: str = ""
    #: Phase 17-R (opt-in K_SRP solve-for). None unless solve_for_k_srp=True
    #: was passed to the estimator; existing callers are unaffected.
    k_srp_estimate: float | None = None
    k_srp_prior_status: str | None = None
    k_srp_negative_step_rejections: int = 0
    #: Phase 17-HARDEN-BLS1: negative-K trials replaced by the K-fixed
    #: (bound-active) step instead of being discarded.  BLS only.
    k_srp_bound_active_steps: int = 0
    #: Phase 17-HARDEN-D27: Gauss-Newton decrement at the returned point,
    #: evaluated only when BLS-LM exhausts its damping (NaN otherwise).
    gauss_newton_decrement: float = float("nan")
    #: Phase 17-HARDEN-D30: steps the caller-tolerance score rejected but the
    #: tighter rescore accepted (two-way range BLS-LM only).
    acceptance_rescore_accepts: int = 0
    #: F2 WP2.3: two-way range biases [m] by 1-based station id
    #: (bias_mode='station_range') or by (station id, 1-based pass index)
    #: (bias_mode='pass_range'); None otherwise.
    station_range_biases_m: dict | None = None
    #: F2 WP2.3 slice 4: receive time-tag offsets [s] by 1-based station id
    #: (bias_mode='station_time_tag'); None otherwise.
    station_time_tag_biases_s: dict | None = None


def estimate_position_srif(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 40,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Position-only SRIF/QR estimator for the initial state.

    Supported solve-for layouts:
    - 6 elements: dynamic state only
    - 9 elements: dynamic state plus global `[range, az, el]` bias
    - 6 + 2*num_stations elements with `bias_mode="station_angles"`
    - 6 + 3*num_stations elements with `bias_mode="station_full"`
    """
    propagation_profile = resolve_profile(srp, propagation_profile)
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()

    nx = 6
    bias_cfg = _resolve_position_bias_config(x_nominal.size, nx, len(pass_geo.stations), bias_mode)
    nb = bias_cfg["size"]
    na = x_nominal.size

    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    x_prior = x_nominal.copy()
    prior_inv, prior_sqrt_info, scale, _, prior_sqrt_scaled = _prior_information_and_scale(
        nx,
        bias_cfg,
        _position_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    r_bar = prior_sqrt_scaled

    w_diag = _position_weight_diagonal(obs_data, pass_geo)
    w_sqrt = np.sqrt(w_diag)

    x_best = x_nominal.copy()
    best_cost = np.inf
    stop_reason = "MaxIter"
    termination_detail = ""
    gn_decrement = float("nan")
    caller_tolerance = propagation_profile is not None
    pending_convergence = None
    last_step = np.zeros(6)
    last_condition_number = float("nan")
    last_rank = 0

    def _scored_cost(x_state, r_tol, a_tol):
        # WP4.1 (EST-01): incumbent and every trial are scored on this one path.
        x_hist_trial = propagate_state(
            t_pass_s, x_state[:nx], mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=r_tol, atol=a_tol, j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        _, h_trial, _ = compute_position_residuals_analytic(x_hist_trial, obs_data, pass_geo)
        h_trial_aug = _apply_position_bias(
            h_trial, obs_data, x_state[nx:] if nb else np.zeros(0), bias_cfg)
        return _weighted_map_cost(_position_residual_from_h(obs_data, h_trial_aug), w_diag,
            x_state, x_prior, prior_sqrt_info if has_explicit_prior else None)

    for iteration in range(1, max_iter + 1):
        x_dyn_nominal = x_nominal[:nx]
        b_nominal = x_nominal[nx:] if nb else np.zeros(0)
        _atol_r, _atol_a = (rtol, atol) if caller_tolerance else _adaptive_tol(iteration, max_iter, rtol, atol)

        x_aug0 = np.concatenate([x_dyn_nominal, _IDENTITY_6_COL])
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=_atol_r,
            atol=_atol_a,
            j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        x_hist = x_aug_hist[:, :6]
        _, h_nom, h_tilde = compute_position_residuals_analytic(x_hist, obs_data, pass_geo)
        h_nom_aug = _apply_position_bias(h_nom, obs_data, b_nominal, bias_cfg)
        residual = _position_residual_from_h(obs_data, h_nom_aug)
        current_cost = _scored_cost(x_nominal, _atol_r, _atol_a)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()

        h_initial_state = _position_initial_state_jacobian(
            obs_data, x_aug_hist, h_tilde, pass_geo
        )

        if nb:
            h_initial = np.hstack([h_initial_state, _position_bias_jacobian(obs_data, bias_cfg)])
        else:
            h_initial = h_initial_state

        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_diag, scale, *_objective_prior_terms(
                    scale, prior_sqrt_info if has_explicit_prior else None, x_prior - x_nominal))
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        h_scaled = h_initial @ scale
        weighted_h = h_scaled * w_sqrt[:, None]
        weighted_r = residual * w_sqrt
        z_bar = prior_sqrt_info @ (x_prior - x_nominal) if has_explicit_prior else np.zeros(na)
        combined = np.vstack(
            [
                np.column_stack([r_bar, z_bar]),
                np.column_stack([weighted_h, weighted_r]),
            ]
        )
        _, r_qr = np.linalg.qr(combined, mode="reduced")
        r_hat = r_qr[:na, :na]
        z_hat = r_qr[:na, na]
        last_condition_number, last_rank = _equilibrated_condition(r_hat, normal=False)

        if not np.all(np.isfinite(r_hat)) or last_condition_number > SINGULAR_CONDITION_LIMIT:
            stop_reason = "Singular"
            break

        step_bar = np.linalg.solve(r_hat, z_hat)
        step = scale @ step_bar
        pos_step_norm = float(np.linalg.norm(step[:3]))
        if pos_step_norm > 20000.0:
            step *= 20000.0 / pos_step_norm
        last_step = step

        accepted, candidate_cost, halvings = _srif_backtrack(
            lambda s: _scored_cost(x_nominal + s, _atol_r, _atol_a), step, current_cost)
        if accepted is not None:
            step = last_step = accepted
            relative_improvement = abs(current_cost - candidate_cost) / max(current_cost, np.finfo(float).eps)
            x_nominal = x_nominal + step
            x_best = x_nominal.copy()
            best_cost = candidate_cost

            # A halved step's small gain says nothing about convergence.
            if halvings == 0 and (relative_improvement < tol_cost_stability
                                  or np.linalg.norm(step) < tol_step_norm):
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if relative_improvement < tol_cost_stability else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            if not caller_tolerance:
                caller_tolerance = True
                continue
            stop_reason, termination_detail, gn_decrement = _srif_exhaustion_status(
                h_initial, residual, w_diag, scale,
                prior_sqrt_info if has_explicit_prior else None, x_prior - x_nominal)
            break

    posterior_information, posterior_covariance, posterior_sqrt_information = (None, None, None)
    if return_posterior:
        # Phase 17-HARDEN-D28: the posterior carries only the objective's prior terms.
        post_prior_inv, post_prior_sqrt = _posterior_prior_terms(
            prior_inv, prior_sqrt_info, has_explicit_prior)
        posterior_information, posterior_design = _position_posterior_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_inv,
            w_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            return_design=True,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        # WP4.3 (EST-06): QR of the whitened, scaled design instead of clipping the
        # information eigenvalues at max*1e-14 in physical units.
        posterior_covariance, _ = _square_root_covariance_from_design(
            posterior_design, w_diag, post_prior_inv, scale)
        posterior_sqrt_information = _position_posterior_sqrt_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_sqrt,
            w_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:])),
        condition_number=last_condition_number,
        rank=last_rank,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        posterior_sqrt_information=posterior_sqrt_information,
        termination_detail=termination_detail,
        gauss_newton_decrement=gn_decrement,
    )
    return x_best, stop_reason, stats


def estimate_range_rate_srif(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 40,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    robust_outlier_rejection: bool = False,
    outlier_sigma: float = 3.0,
    max_outlier_fraction: float = 0.30,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Range/range-rate/azimuth/elevation SRIF estimator.

    Supported solve-for layouts:
    - 6 elements: dynamic state only
    - 10 elements: dynamic state plus global `[range, rr, az, el]` bias
    - 6 + 2*num_stations elements with `bias_mode="station_angles"`
    - 6 + 4*num_stations elements with `bias_mode="station_full"`
    """
    propagation_profile = resolve_profile(srp, propagation_profile)
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()
    nx = 6
    bias_cfg = _resolve_range_rate_bias_config(x_nominal.size, nx, len(pass_geo.stations), bias_mode)
    nb = bias_cfg["size"]
    na = x_nominal.size

    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    x_prior = x_nominal.copy()
    prior_inv, prior_sqrt_info, scale, _, prior_sqrt_scaled = _prior_information_and_scale(
        nx,
        bias_cfg,
        _range_rate_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    r_bar = prior_sqrt_scaled

    w_diag = _range_rate_weight_diagonal(obs_data, pass_geo)
    w_curr_diag = w_diag.copy()

    x_best = x_nominal.copy()
    best_cost = np.inf
    stop_reason = "MaxIter"
    termination_detail = ""
    gn_decrement = float("nan")
    caller_tolerance = propagation_profile is not None
    pending_convergence = None
    last_step = np.zeros(6)
    last_condition_number = float("nan")
    last_rank = 0
    last_rejected_components = 0
    last_active_weight_fraction = 1.0
    max_rejected_components = 0
    min_active_weight_fraction = 1.0

    def _scored_cost(x_state, weights, r_tol, a_tol):
        # WP4.1 (EST-01): incumbent and every trial are scored on this one path.
        x_hist_trial = propagate_state(
            t_pass_s, x_state[:nx], mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=r_tol, atol=a_tol, j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        _, h_trial = compute_range_rate_residuals(x_hist_trial, obs_data, pass_geo)
        h_trial_aug = _apply_range_rate_bias(
            h_trial, obs_data, x_state[nx:] if nb else np.zeros(0), bias_cfg)
        return _weighted_map_cost(_range_rate_residual_from_h(obs_data, h_trial_aug), weights,
            x_state, x_prior, prior_sqrt_info if has_explicit_prior else None)

    for iteration in range(1, max_iter + 1):
        x_dyn_nominal = x_nominal[:nx]
        b_nominal = x_nominal[nx:] if nb else np.zeros(0)
        _atol_r, _atol_a = (rtol, atol) if caller_tolerance else _adaptive_tol(iteration, max_iter, rtol, atol)
        x_aug0 = np.concatenate([x_dyn_nominal, _IDENTITY_6_COL])
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=_atol_r,
            atol=_atol_a,
            j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        h_nom, h_initial_state = _range_rate_nominal_and_initial_jacobian(
            t_pass_s,
            obs_data,
            x_dyn_nominal,
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            x_aug_hist,
            rtol,
            atol,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        h_nom_aug = _apply_range_rate_bias(h_nom, obs_data, b_nominal, bias_cfg)
        residual = _range_rate_residual_from_h(obs_data, h_nom_aug)
        w_curr_diag, last_rejected_components, last_active_weight_fraction = _robust_weight_diagonal(
            w_diag,
            residual,
            iteration,
            enabled=robust_outlier_rejection,
            outlier_sigma=outlier_sigma,
            max_outlier_fraction=max_outlier_fraction,
        )
        w_sqrt = np.sqrt(w_curr_diag)
        max_rejected_components = max(max_rejected_components, last_rejected_components)
        min_active_weight_fraction = min(min_active_weight_fraction, last_active_weight_fraction)
        current_cost = _scored_cost(x_nominal, w_curr_diag, _atol_r, _atol_a)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()

        if nb:
            h_initial = np.hstack([h_initial_state, _range_rate_bias_jacobian(obs_data, bias_cfg)])
        else:
            h_initial = h_initial_state

        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_curr_diag, scale, *_objective_prior_terms(
                    scale, prior_sqrt_info if has_explicit_prior else None, x_prior - x_nominal))
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        h_scaled = h_initial @ scale
        weighted_h = h_scaled * w_sqrt[:, None]
        weighted_r = residual * w_sqrt
        z_bar = prior_sqrt_info @ (x_prior - x_nominal) if has_explicit_prior else np.zeros(na)
        combined = np.vstack(
            [
                np.column_stack([r_bar, z_bar]),
                np.column_stack([weighted_h, weighted_r]),
            ]
        )
        _, r_qr = np.linalg.qr(combined, mode="reduced")
        r_hat = r_qr[:na, :na]
        z_hat = r_qr[:na, na]
        last_condition_number, last_rank = _equilibrated_condition(r_hat, normal=False)

        if not np.all(np.isfinite(r_hat)) or last_condition_number > SINGULAR_CONDITION_LIMIT:
            stop_reason = "Singular"
            break

        step_bar = np.linalg.solve(r_hat, z_hat)
        step = scale @ step_bar
        pos_step_norm = float(np.linalg.norm(step[:3]))
        if pos_step_norm > 20000.0:
            step *= 20000.0 / pos_step_norm
        last_step = step

        accepted, candidate_cost, halvings = _srif_backtrack(
            lambda s: _scored_cost(x_nominal + s, w_curr_diag, _atol_r, _atol_a), step, current_cost)
        if accepted is not None:
            step = last_step = accepted
            relative_improvement = abs(current_cost - candidate_cost) / max(current_cost, np.finfo(float).eps)
            x_nominal = x_nominal + step
            x_best = x_nominal.copy()
            best_cost = candidate_cost

            # A halved step's small gain says nothing about convergence.
            if halvings == 0 and (relative_improvement < tol_cost_stability
                                  or np.linalg.norm(step) < tol_step_norm):
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if relative_improvement < tol_cost_stability else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            if not caller_tolerance:
                caller_tolerance = True
                continue
            stop_reason, termination_detail, gn_decrement = _srif_exhaustion_status(
                h_initial, residual, w_curr_diag, scale,
                prior_sqrt_info if has_explicit_prior else None, x_prior - x_nominal)
            break

    posterior_information, posterior_covariance, posterior_sqrt_information = (None, None, None)
    if return_posterior:
        # Phase 17-HARDEN-D28: the posterior carries only the objective's prior terms.
        post_prior_inv, post_prior_sqrt = _posterior_prior_terms(
            prior_inv, prior_sqrt_info, has_explicit_prior)
        posterior_information, posterior_design = _range_rate_posterior_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_inv,
            w_curr_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            return_design=True,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        # WP4.3 (EST-06): QR of the whitened, scaled design instead of clipping the
        # information eigenvalues at max*1e-14 in physical units.
        posterior_covariance, _ = _square_root_covariance_from_design(
            posterior_design, w_curr_diag, post_prior_inv, scale)
        posterior_sqrt_information = _range_rate_posterior_sqrt_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_sqrt,
            w_curr_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:])),
        condition_number=last_condition_number,
        rank=last_rank,
        rejected_components=max_rejected_components,
        active_weight_fraction=min_active_weight_fraction,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        posterior_sqrt_information=posterior_sqrt_information,
        termination_detail=termination_detail,
        gauss_newton_decrement=gn_decrement,
    )
    return x_best, stop_reason, stats


def estimate_position_bls_lm(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 60,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    lambda0: float = 1e-2,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
    damping_schedule: str = "fixed",
    measurement_correlation_time_s: float | None = None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Position-only batch least-squares with Levenberg-Marquardt damping.

    ``damping_schedule``: ``"fixed"`` (historical) or ``"nielsen"`` (gain-ratio
    lambda and More damping matrix, WP4.2b); see ``LM_DAMPING_SCHEDULES``.
    ``measurement_correlation_time_s`` (WP4.5b): each residual component of each
    station is weighted as Gauss-Markov noise with this time constant (Prais-Winsten
    whitening, :func:`_gauss_markov_whitening`); ``None`` keeps white weighting.
    """
    propagation_profile = resolve_profile(srp, propagation_profile)
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()

    nx = 6
    bias_cfg = _resolve_position_bias_config(x_nominal.size, nx, len(pass_geo.stations), bias_mode)
    nb = bias_cfg["size"]
    na = x_nominal.size

    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    x_prior = x_nominal.copy()
    prior_inv, prior_sqrt_info, scale, prior_inv_scaled, _ = _prior_information_and_scale(
        nx,
        bias_cfg,
        _position_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    w_diag = _position_weight_diagonal(obs_data, pass_geo)
    whitening = _gauss_markov_whitening(obs_data, w_diag, measurement_correlation_time_s, 3)
    if whitening is not None:
        w_diag = np.ones_like(w_diag)          # the whitened rows carry unit weight

    x_best = x_nominal.copy()
    best_cost = np.inf
    stop_reason = "MaxIter"
    termination_detail = ""
    gn_decrement = float("nan")
    damping = _LMDamping(lambda0, damping_schedule)
    pending_convergence = None
    caller_tolerance = propagation_profile is not None
    last_step = np.zeros(na)
    last_condition_number = float("nan")
    last_rank = 0

    def _linearize(x_state, r_tol, a_tol):
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            np.concatenate([x_state[:nx], _IDENTITY_6_COL]),
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=r_tol,
            atol=a_tol,
            j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        x_hist = x_aug_hist[:, :6]
        _, h_nom, h_tilde = compute_position_residuals_analytic(x_hist, obs_data, pass_geo)
        h_nom_aug = _apply_position_bias(
            h_nom, obs_data, x_state[nx:] if nb else np.zeros(0), bias_cfg)
        residual = _position_residual_from_h(obs_data, h_nom_aug)
        h_initial_state = _position_initial_state_jacobian(
            obs_data, x_aug_hist, h_tilde, pass_geo
        )
        if nb:
            h_initial = np.hstack([h_initial_state, _position_bias_jacobian(obs_data, bias_cfg)])
        else:
            h_initial = h_initial_state
        return _whiten(whitening, h_initial), _whiten(whitening, residual)

    for iteration in range(1, max_iter + 1):
        _atol_r, _atol_a = rtol, atol  # F4 WP4.2-R: BLS-LM scores every iteration at the caller's tolerance
        h_initial, residual = _linearize(x_nominal, _atol_r, _atol_a)
        current_cost = _weighted_map_cost(residual, w_diag, x_nominal, x_prior,
            prior_sqrt_info if has_explicit_prior else None)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()

        prior_rhs_scaled = (scale.T @ prior_inv @ (x_prior - x_nominal) if has_explicit_prior
                            else np.zeros(na))
        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_diag, scale, prior_inv_scaled if has_explicit_prior else None, prior_rhs_scaled)
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        step, last_condition_number, last_rank, singular = _lm_step(
            h_initial,
            residual,
            w_diag,
            scale,
            prior_inv_scaled,
            prior_rhs_scaled,
            damping.value,
            damping.damping_diag(h_initial, w_diag, scale, prior_inv_scaled),
        )
        if singular:
            stop_reason = "Singular"
            break

        step = _limit_step(step, pos_limit_m=20000.0)
        last_step = step

        x_candidate = x_nominal + step
        x_dyn_candidate = x_candidate[:nx]
        b_candidate = x_candidate[nx:] if nb else np.zeros(0)
        x_aug0_cand = np.concatenate([x_dyn_candidate, _IDENTITY_6_COL])
        x_aug_hist_cand = propagate_augmented_state(
            t_pass_s, x_aug0_cand, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=_atol_r, atol=_atol_a, j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        _, h_candidate, _ = compute_position_residuals_analytic(x_aug_hist_cand[:, :6], obs_data, pass_geo)
        h_candidate_aug = _apply_position_bias(h_candidate, obs_data, b_candidate, bias_cfg)
        residual_candidate = _whiten(whitening, _position_residual_from_h(obs_data, h_candidate_aug))
        candidate_cost = _weighted_map_cost(residual_candidate, w_diag, x_candidate, x_prior,
            prior_sqrt_info if has_explicit_prior else None)

        if candidate_cost < current_cost:
            relative_improvement = abs(current_cost - candidate_cost) / max(current_cost, np.finfo(float).eps)
            damping.accepted(current_cost - candidate_cost, _predicted_decrease(
                h_initial, residual, w_diag, step, x_nominal - x_prior,
                prior_inv if has_explicit_prior else None))
            x_nominal = x_candidate
            x_best = x_nominal.copy()
            best_cost = candidate_cost

            if relative_improvement < tol_cost_stability or np.linalg.norm(step) < tol_step_norm:
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if relative_improvement < tol_cost_stability else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            damping.rejected()
            if damping.exhausted:
                # Phase 17-HARDEN-D27: certify at the caller's tolerance.
                if (_atol_r, _atol_a) != (rtol, atol):
                    h_initial, residual = _linearize(x_best, rtol, atol)
                stop_reason, termination_detail, gn_decrement = _damping_exhaustion_status(
                    h_initial, residual, w_diag, scale,
                    prior_inv_scaled if has_explicit_prior else None, prior_rhs_scaled,
                )
                break

    if stop_reason != "Singular":
        last_condition_number, last_rank = _undamped_step_condition(
            _lm_step, h_initial, residual, w_diag, scale, prior_inv_scaled, prior_rhs_scaled)
    posterior_information, posterior_covariance = (None, None)
    if return_posterior:
        # Phase 17-HARDEN-D28: the posterior carries only the objective's prior terms.
        post_prior_inv, post_prior_sqrt = _posterior_prior_terms(
            prior_inv, None, has_explicit_prior)
        posterior_information, posterior_design = _position_posterior_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_inv,
            w_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            return_design=True,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        if whitening is not None:
            posterior_design = whitening(posterior_design)
            posterior_information = _symmetrize(posterior_design.T @ posterior_design + post_prior_inv)
        # WP4.3 (EST-06): QR of the whitened, scaled design instead of clipping the
        # information eigenvalues at max*1e-14 in physical units.
        posterior_covariance, _ = _square_root_covariance_from_design(
            posterior_design, w_diag, post_prior_inv, scale)

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:6])),
        condition_number=last_condition_number,
        rank=last_rank,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        termination_detail=termination_detail,
        gauss_newton_decrement=gn_decrement,
    )
    return x_best, stop_reason, stats


def estimate_range_rate_bls_lm(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 80,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    lambda0: float = 1e-2,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    robust_outlier_rejection: bool = False,
    outlier_sigma: float = 3.0,
    max_outlier_fraction: float = 0.30,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
    damping_schedule: str = "fixed",
    measurement_correlation_time_s: float | None = None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Range-rate batch least-squares with LM damping and optional outlier rejection.

    ``damping_schedule`` and ``measurement_correlation_time_s`` as in
    :func:`estimate_position_bls_lm` (WP4.2b, WP4.5b); the latter excludes
    ``robust_outlier_rejection``, whose sigma test is per component.
    """
    propagation_profile = resolve_profile(srp, propagation_profile)
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()

    nx = 6
    bias_cfg = _resolve_range_rate_bias_config(x_nominal.size, nx, len(pass_geo.stations), bias_mode)
    nb = bias_cfg["size"]
    na = x_nominal.size

    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    x_prior = x_nominal.copy()
    prior_inv, prior_sqrt_info, scale, prior_inv_scaled, _ = _prior_information_and_scale(
        nx,
        bias_cfg,
        _range_rate_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    w_diag = _range_rate_weight_diagonal(obs_data, pass_geo)
    if measurement_correlation_time_s is not None and robust_outlier_rejection:
        raise ValueError("measurement_correlation_time_s cannot be combined with robust_outlier_rejection.")
    whitening = _gauss_markov_whitening(obs_data, w_diag, measurement_correlation_time_s, 4)
    if whitening is not None:
        w_diag = np.ones_like(w_diag)          # the whitened rows carry unit weight
    w_curr_diag = w_diag.copy()

    x_best = x_nominal.copy()
    best_cost = np.inf
    stop_reason = "MaxIter"
    damping = _LMDamping(lambda0, damping_schedule)
    pending_convergence = None
    caller_tolerance = propagation_profile is not None
    last_step = np.zeros(na)
    last_condition_number = float("nan")
    last_rank = 0
    last_rejected_components = 0
    last_active_weight_fraction = 1.0
    max_rejected_components = 0
    min_active_weight_fraction = 1.0
    termination_detail = ""
    gn_decrement = float("nan")

    def _linearize(x_state, r_tol, a_tol):
        x_dyn = x_state[:nx]
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            np.concatenate([x_dyn, _IDENTITY_6_COL]),
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=r_tol,
            atol=a_tol,
            j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        h_nom, h_initial_state = _range_rate_nominal_and_initial_jacobian(
            t_pass_s,
            obs_data,
            x_dyn,
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            x_aug_hist,
            rtol,
            atol,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        h_nom_aug = _apply_range_rate_bias(
            h_nom, obs_data, x_state[nx:] if nb else np.zeros(0), bias_cfg)
        return (_whiten(whitening, h_initial_state),
                _whiten(whitening, _range_rate_residual_from_h(obs_data, h_nom_aug)))

    for iteration in range(1, max_iter + 1):
        _atol_r, _atol_a = rtol, atol  # F4 WP4.2-R: BLS-LM scores every iteration at the caller's tolerance
        h_initial_state, residual = _linearize(x_nominal, _atol_r, _atol_a)
        w_curr_diag, last_rejected_components, last_active_weight_fraction = _robust_weight_diagonal(
            w_diag,
            residual,
            iteration,
            enabled=robust_outlier_rejection,
            outlier_sigma=outlier_sigma,
            max_outlier_fraction=max_outlier_fraction,
        )
        max_rejected_components = max(max_rejected_components, last_rejected_components)
        min_active_weight_fraction = min(min_active_weight_fraction, last_active_weight_fraction)
        current_cost = _weighted_map_cost(residual, w_curr_diag, x_nominal, x_prior,
            prior_sqrt_info if has_explicit_prior else None)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()

        if nb:
            h_initial = np.hstack([h_initial_state,
                                   _whiten(whitening, _range_rate_bias_jacobian(obs_data, bias_cfg))])
        else:
            h_initial = h_initial_state

        prior_rhs_scaled = (scale.T @ prior_inv @ (x_prior - x_nominal) if has_explicit_prior
                            else np.zeros(na))
        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_curr_diag, scale, prior_inv_scaled if has_explicit_prior else None, prior_rhs_scaled)
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        step, last_condition_number, last_rank, singular = _lm_step(
            h_initial,
            residual,
            w_curr_diag,
            scale,
            prior_inv_scaled,
            prior_rhs_scaled,
            damping.value,
            damping.damping_diag(h_initial, w_curr_diag, scale, prior_inv_scaled),
        )
        if singular:
            stop_reason = "Singular"
            break

        step = _limit_step(step, pos_limit_m=20000.0)
        last_step = step

        x_candidate = x_nominal + step
        x_dyn_candidate = x_candidate[:nx]
        b_candidate = x_candidate[nx:] if nb else np.zeros(0)
        x_aug0_cand = np.concatenate([x_dyn_candidate, _IDENTITY_6_COL])
        x_aug_hist_cand = propagate_augmented_state(
            t_pass_s, x_aug0_cand, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=_atol_r, atol=_atol_a, j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        _, h_candidate = compute_range_rate_residuals(x_aug_hist_cand[:, :6], obs_data, pass_geo)
        h_candidate_aug = _apply_range_rate_bias(h_candidate, obs_data, b_candidate, bias_cfg)
        residual_candidate = _whiten(whitening, _range_rate_residual_from_h(obs_data, h_candidate_aug))
        candidate_cost = _weighted_map_cost(residual_candidate, w_curr_diag, x_candidate, x_prior,
            prior_sqrt_info if has_explicit_prior else None)

        if candidate_cost < current_cost:
            relative_improvement = abs(current_cost - candidate_cost) / max(current_cost, np.finfo(float).eps)
            damping.accepted(current_cost - candidate_cost, _predicted_decrease(
                h_initial, residual, w_curr_diag, step, x_nominal - x_prior,
                prior_inv if has_explicit_prior else None))
            x_nominal = x_candidate
            x_best = x_nominal.copy()
            best_cost = candidate_cost

            min_cost_stability_iteration = 3 if robust_outlier_rejection else 1
            cost_stable = relative_improvement < tol_cost_stability and iteration >= min_cost_stability_iteration
            if cost_stable or np.linalg.norm(step) < tol_step_norm:
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if cost_stable else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            damping.rejected()
            if damping.exhausted:
                # Phase 17-HARDEN-D27: certify at the caller's tolerance.
                if (_atol_r, _atol_a) != (rtol, atol):
                    h_initial_state, residual = _linearize(x_best, rtol, atol)
                    h_initial = (np.hstack([h_initial_state,
                                            _whiten(whitening, _range_rate_bias_jacobian(obs_data, bias_cfg))])
                                 if nb else h_initial_state)
                stop_reason, termination_detail, gn_decrement = _damping_exhaustion_status(
                    h_initial, residual, w_curr_diag, scale,
                    prior_inv_scaled if has_explicit_prior else None, prior_rhs_scaled,
                )
                break

    if stop_reason != "Singular":
        last_condition_number, last_rank = _undamped_step_condition(
            _lm_step, h_initial, residual, w_curr_diag, scale, prior_inv_scaled, prior_rhs_scaled)
    posterior_information, posterior_covariance = (None, None)
    if return_posterior:
        # Phase 17-HARDEN-D28: the posterior carries only the objective's prior terms.
        post_prior_inv, post_prior_sqrt = _posterior_prior_terms(
            prior_inv, None, has_explicit_prior)
        posterior_information, posterior_design = _range_rate_posterior_information(
            t_pass_s,
            obs_data,
            x_best[:nx],
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            bias_cfg,
            post_prior_inv,
            w_curr_diag,
            rtol,
            atol,
            j2_moon=j2_moon,
            return_design=True,
            **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        if whitening is not None:
            posterior_design = whitening(posterior_design)
            posterior_information = _symmetrize(posterior_design.T @ posterior_design + post_prior_inv)
        # WP4.3 (EST-06): QR of the whitened, scaled design instead of clipping the
        # information eigenvalues at max*1e-14 in physical units.
        posterior_covariance, _ = _square_root_covariance_from_design(
            posterior_design, w_curr_diag, post_prior_inv, scale)

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:6])),
        condition_number=last_condition_number,
        rank=last_rank,
        rejected_components=max_rejected_components,
        active_weight_fraction=min_active_weight_fraction,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        termination_detail=termination_detail,
        gauss_newton_decrement=gn_decrement,
    )
    return x_best, stop_reason, stats


def _gauss_markov_whitening(obs_data, w_diag, tau, components):
    """WP4.5b (EST-15): O(n) Prais-Winsten whitening for Gauss-Markov measurement noise.

    Each residual component of each station is a first-order Gauss-Markov process in
    time with correlation exp(-dt / tau) and the station sigma as its stationary sigma
    (before WP4.5b such noise could be generated, but every estimator weighted it as
    white).  Returns a function for a residual vector or a design matrix in residual
    order: rows divided by sigma, then each row minus rho times the previous row of the
    same series, scaled by 1 / sqrt(1 - rho^2) -- :func:`gauss_markov_whitening_matrix`
    applied without forming it, so |L r|^2 = r^T Sigma^-1 r and the whitened rows carry
    unit weight.  ``None`` when ``tau`` is ``None``.
    """
    if tau is None:
        return None
    if not (np.isfinite(tau) and tau > 0.0):
        raise ValueError("measurement_correlation_time_s must be finite and positive.")
    obs = np.asarray(obs_data, dtype=float)
    station_col = 4 if components == 3 else 5
    times = np.repeat(obs[:, 0], components)
    groups = (np.repeat(obs[:, station_col].astype(int), components) * components
              + np.tile(np.arange(components), obs.shape[0]))
    rho, prev = _gauss_markov_links(times, groups, tau)
    rows = np.flatnonzero(prev >= 0)
    link = prev[rows]
    scale = 1.0 / np.sqrt(1.0 - rho[rows] ** 2)
    coupling = rho[rows] * scale
    inv_sigma = np.sqrt(np.asarray(w_diag, dtype=float))

    def whiten(values):
        v = np.asarray(values, dtype=float)
        col = (slice(None),) + (None,) * (v.ndim - 1)
        u = v * inv_sigma[col]
        out = u.copy()
        out[rows] = u[rows] * scale[col] - coupling[col] * u[link]
        return out

    return whiten


def _whiten(whitening, values):
    return values if whitening is None else whitening(values)


def _weighted_map_cost(residual, weights, state, prior_mean, prior_sqrt_information=None):
    """The accepted objective: data chi-square plus explicit prior chi-square.

    A numerical step regularizer is not a physical prior. Callers pass None
    for it so the data-only objective stays byte-for-byte identical.
    """
    cost = float(np.dot(weights * residual, residual))
    if prior_sqrt_information is not None:
        prior_residual = prior_sqrt_information @ (state - prior_mean)
        cost += float(prior_residual @ prior_residual)
    return cost


def _posterior_prior_terms(prior_inv, prior_sqrt_info, has_explicit_prior: bool):
    """Phase 17-HARDEN-D28.  The prior terms a posterior may carry: exactly those of the objective.

    With no explicit prior every estimator here fits a DATA-ONLY objective: the right-hand
    side never pulls toward ``x_prior`` and the BLS acceptance cost has no prior term.  The
    15 km / 5 m/s diagonal that ``_prior_information_and_scale`` supplies in that case is a
    numerical STEP REGULARIZER inherited from the MATLAB design (``P_bar_inv``, "a priori
    covariance inverse (Regularization)", used only in the LM step); it is not a prior.
    Before D28 the posterior added it anyway, so the reported covariance belonged to a
    weakly regularized problem nobody had solved.  The posterior now carries the prior only
    when one was supplied; the step path is untouched.
    """
    if has_explicit_prior:
        return prior_inv, prior_sqrt_info
    zero_inv = None if prior_inv is None else np.zeros_like(np.asarray(prior_inv, dtype=float))
    zero_sqrt = None if prior_sqrt_info is None else np.zeros_like(np.asarray(prior_sqrt_info, dtype=float))
    return zero_inv, zero_sqrt


def _prior_information_and_scale(
    nx: int,
    bias_cfg: dict,
    bias_prior_and_scale,
    prior_covariance: ArrayLike | None,
    prior_sqrt_information: ArrayLike | None,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    nb = int(bias_cfg["size"])
    na = nx + nb
    dyn_prior_diag = [1.0 / 15000.0**2] * 3 + [1.0 / 5.0**2] * 3
    scale_diag = [1e6] * 3 + [1e3] * 3

    if nb:
        bias_prior_diag, bias_scale_diag = bias_prior_and_scale(bias_cfg)
        scale_diag.extend(bias_scale_diag)
    else:
        bias_prior_diag = []

    if prior_covariance is not None and prior_sqrt_information is not None:
        raise ValueError("Use either prior_covariance or prior_sqrt_information, not both.")

    if prior_sqrt_information is not None:
        sqrt_info = np.asarray(prior_sqrt_information, dtype=float)
        if sqrt_info.shape == (nx, nx):
            prior_sqrt_info = np.zeros((na, na), dtype=float)
            prior_sqrt_info[:nx, :nx] = sqrt_info
            if nb:
                prior_sqrt_info[nx:, nx:] = np.diag(np.sqrt(bias_prior_diag))
        elif sqrt_info.shape == (na, na):
            prior_sqrt_info = sqrt_info.copy()
        else:
            raise ValueError(
                f"prior_sqrt_information must have shape ({nx},{nx}) or ({na},{na})."
            )
        prior_inv = _symmetrize(prior_sqrt_info.T @ prior_sqrt_info)
    elif prior_covariance is None:
        prior_inv = np.diag(dyn_prior_diag + bias_prior_diag)
        prior_sqrt_info = np.diag(np.sqrt(dyn_prior_diag + bias_prior_diag))
    else:
        cov = np.asarray(prior_covariance, dtype=float)
        if cov.shape == (nx, nx):
            prior_inv = np.zeros((na, na), dtype=float)
            prior_inv[:nx, :nx] = _safe_information_from_covariance(cov)
            if nb:
                prior_inv[nx:, nx:] = np.diag(bias_prior_diag)
        elif cov.shape == (na, na):
            prior_inv = _safe_information_from_covariance(cov)
        else:
            raise ValueError(f"prior_covariance must have shape ({nx},{nx}) or ({na},{na}).")
        prior_sqrt_info = _sqrt_information_from_information(prior_inv)

    prior_inv = _symmetrize(prior_inv)
    scale = np.diag(scale_diag)
    prior_inv_scaled = scale.T @ prior_inv @ scale
    prior_sqrt_scaled = prior_sqrt_info @ scale
    return prior_inv, prior_sqrt_info, scale, prior_inv_scaled, prior_sqrt_scaled


def _position_posterior_information(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    prior_inv: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
    return_design: bool = False,
) -> np.ndarray:
    x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon,
        **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    _, _, h_tilde = compute_position_residuals_analytic(x_aug_hist[:, :6], obs_data, pass_geo)
    h_initial = _position_initial_state_jacobian(
        obs_data, x_aug_hist, h_tilde, pass_geo
    )
    if bias_cfg["size"]:
        h_initial = np.hstack([h_initial, _position_bias_jacobian(obs_data, bias_cfg)])
    information = _symmetrize(h_initial.T @ (w_diag[:, None] * h_initial) + prior_inv)
    # WP4.3: the design lets the caller take the covariance by QR (no eigenvalue clip).
    return (information, h_initial) if return_design else information


def _range_rate_nominal_and_initial_jacobian(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    x_aug_hist: np.ndarray | None,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> tuple[np.ndarray, np.ndarray]:
    if x_aug_hist is None:
        x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol=rtol,
            atol=atol,
            j2_moon=j2_moon,
            **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )

    rr_physics = range_rate_physics_config(pass_geo.range_rate_physics)
    if rr_physics.mode == "geometric_instantaneous":
        _, h_nom, h_tilde = compute_range_rate_residuals_analytic(x_aug_hist[:, :6], obs_data, pass_geo)
        h_initial = _range_rate_initial_jacobian_from_local(obs_data, x_aug_hist, h_tilde)
        return h_nom, range_rate_companion_initial_state_jacobian(obs_data, x_aug_hist, pass_geo, h_initial)

    _, h_nom = compute_range_rate_residuals(x_aug_hist[:, :6], obs_data, pass_geo)
    h_initial = _range_rate_two_way_analytic_initial_jacobian(obs_data, pass_geo, x_aug_hist, rr_physics)
    return h_nom, h_initial


def _range_rate_two_way_analytic_initial_jacobian(
    obs_data: np.ndarray,
    pass_geo: PassGeometry,
    x_aug_hist: np.ndarray,
    rr_physics: RangeRatePhysicsConfig,
) -> np.ndarray:
    geometric_pass_geo = replace(pass_geo, range_rate_physics=RangeRatePhysicsConfig())
    _, _, h_tilde = compute_range_rate_residuals_analytic(x_aug_hist[:, :6], obs_data, geometric_pass_geo)
    h_initial = _range_rate_initial_jacobian_from_local(obs_data, x_aug_hist, h_tilde)
    h_initial = range_rate_companion_initial_state_jacobian(obs_data, x_aug_hist, pass_geo, h_initial)
    for obs_idx in range(obs_data.shape[0]):
        row0 = obs_idx * 4
        station_id = int(obs_data[obs_idx, 5]) - 1
        time_idx = int(obs_data[obs_idx, 6]) - 1
        station = pass_geo.stations[station_id]
        h_initial[row0 + 1, :] = two_way_counted_doppler_initial_state_jacobian(
            float(pass_geo.t_s[time_idx]),
            station,
            pass_geo.t_s,
            x_aug_hist,
            pass_geo.earth_pos_mci_m,
            pass_geo.earth_vel_mci_mps,
            pass_geo.x_j2000_to_itrf93,
            rr_physics,
            # R3: transport the scenario ET origin so this route resolves the
            # same station-state method the observable used (R3-P09).
            et0_s=pass_geo.et0_s,
        )
    return h_initial


def _range_rate_initial_jacobian_from_local(
    obs_data: np.ndarray,
    x_aug_hist: np.ndarray,
    h_tilde: np.ndarray,
) -> np.ndarray:
    return apply_stm_to_jacobian(obs_data, x_aug_hist, h_tilde, 4, 6)


def _position_initial_state_jacobian(
    obs_data: np.ndarray,
    x_aug_hist: np.ndarray,
    h_tilde: np.ndarray,
    pass_geo: PassGeometry,
) -> np.ndarray:
    """Apply the shared position initial-state mapping contract."""
    return position_initial_state_jacobian_from_augmented_history(
        obs_data, x_aug_hist, h_tilde, pass_geo
    )


def _range_rate_numerical_initial_jacobian(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    warnings.warn(
        "_range_rate_numerical_initial_jacobian runs 12 ODE integrations per call "
        "and is ~10x slower than the analytic path; use only in tests.",
        RuntimeWarning,
        stacklevel=2,
    )
    h_initial = np.zeros((obs_data.shape[0] * 4, 6), dtype=float)
    steps = _range_rate_initial_fd_steps(x_dyn)
    for col_idx, step in enumerate(steps):
        perturb = np.zeros(6, dtype=float)
        perturb[col_idx] = step
        h_plus = _range_rate_h_vector_from_initial(
            t_pass_s,
            obs_data,
            x_dyn + perturb,
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol,
            atol,
            j2_moon=j2_moon, **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        h_minus = _range_rate_h_vector_from_initial(
            t_pass_s,
            obs_data,
            x_dyn - perturb,
            pass_geo,
            mu_moon_m3_s2,
            mu_earth_m3_s2,
            mu_sun_m3_s2,
            get_earth_pos,
            get_sun_pos,
            rtol,
            atol,
            j2_moon=j2_moon, **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
        )
        delta = (h_plus - h_minus).reshape(-1, 4)
        delta[:, 2] = wrap_to_pi(delta[:, 2])
        delta[:, 3] = wrap_to_pi(delta[:, 3])
        h_initial[:, col_idx] = delta.reshape(-1) / (2.0 * step)
    return h_initial


def _range_rate_h_vector_from_initial(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon, **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    _, h_meas = compute_range_rate_residuals(x_aug_hist[:, :6], obs_data, pass_geo)
    return h_meas.reshape(-1)


def _range_rate_initial_fd_steps(x_dyn: np.ndarray) -> np.ndarray:
    x_dyn = np.asarray(x_dyn, dtype=float).reshape(6)
    steps = np.empty(6, dtype=float)
    steps[:3] = np.maximum(np.abs(x_dyn[:3]) * 1e-7, 10.0)
    steps[3:] = np.maximum(np.abs(x_dyn[3:]) * 1e-7, 1e-3)
    return steps


def _range_rate_posterior_information(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    prior_inv: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
    return_design: bool = False,
) -> np.ndarray:
    x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon,
        **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    _, h_initial = _range_rate_nominal_and_initial_jacobian(
        t_pass_s,
        obs_data,
        x_dyn,
        pass_geo,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        x_aug_hist,
        rtol,
        atol,
        j2_moon=j2_moon,
        **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    if bias_cfg["size"]:
        h_initial = np.hstack([h_initial, _range_rate_bias_jacobian(obs_data, bias_cfg)])
    information = _symmetrize(h_initial.T @ (w_diag[:, None] * h_initial) + prior_inv)
    # WP4.3: the design lets the caller take the covariance by QR (no eigenvalue clip).
    return (information, h_initial) if return_design else information


def _position_posterior_sqrt_information(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    prior_sqrt_info: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    h_initial = _position_initial_jacobian(
        t_pass_s,
        obs_data,
        x_dyn,
        pass_geo,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        bias_cfg,
        rtol,
        atol,
        j2_moon=j2_moon,
        **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    rows = np.vstack([prior_sqrt_info, h_initial * np.sqrt(w_diag)[:, None]])
    return _upper_triangular_qr_factor(rows)


def _range_rate_posterior_sqrt_information(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    prior_sqrt_info: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    h_initial = _range_rate_initial_jacobian(
        t_pass_s,
        obs_data,
        x_dyn,
        pass_geo,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        bias_cfg,
        rtol,
        atol,
        j2_moon=j2_moon,
        **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    rows = np.vstack([prior_sqrt_info, h_initial * np.sqrt(w_diag)[:, None]])
    return _upper_triangular_qr_factor(rows)


def _position_initial_jacobian(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon,
        **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    _, _, h_tilde = compute_position_residuals_analytic(x_aug_hist[:, :6], obs_data, pass_geo)
    h_initial = _position_initial_state_jacobian(
        obs_data, x_aug_hist, h_tilde, pass_geo
    )
    if bias_cfg["size"]:
        h_initial = np.hstack([h_initial, _position_bias_jacobian(obs_data, bias_cfg)])
    return h_initial


def _range_rate_initial_jacobian(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    bias_cfg: dict,
    rtol: float,
    atol: float,
    *,
    j2_moon: float = 0.0,
    srp=None,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> np.ndarray:
    x_aug0 = np.concatenate([x_dyn, np.eye(6).reshape(-1, order="F")])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon,
        **propagator_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    _, h_initial = _range_rate_nominal_and_initial_jacobian(
        t_pass_s,
        obs_data,
        x_dyn,
        pass_geo,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        x_aug_hist,
        rtol,
        atol,
        j2_moon=j2_moon,
        **model_options(srp, propagation_profile, lunar_tide, lunar_radiation, earth_shadow, srp_light_time),
    )
    if bias_cfg["size"]:
        h_initial = np.hstack([h_initial, _range_rate_bias_jacobian(obs_data, bias_cfg)])
    return h_initial


def _safe_information_from_covariance(covariance: np.ndarray) -> np.ndarray:
    cov = _symmetrize(np.asarray(covariance, dtype=float))
    vals, vecs = np.linalg.eigh(cov)
    max_val = float(np.max(np.abs(vals))) if vals.size else 1.0
    floor = max(max_val * 1e-14, np.finfo(float).eps)
    vals = np.clip(vals, floor, None)
    return _symmetrize((vecs / vals) @ vecs.T)


def _sqrt_information_from_information(information: np.ndarray) -> np.ndarray:
    info = _symmetrize(np.asarray(information, dtype=float))
    vals, vecs = np.linalg.eigh(info)
    max_val = float(np.max(np.abs(vals))) if vals.size else 1.0
    floor = max(max_val * 1e-14, np.finfo(float).eps)
    if np.min(vals) <= floor:
        vals = np.clip(vals, floor, None)
        info = _symmetrize((vecs * vals) @ vecs.T)
    try:
        return np.linalg.cholesky(info).T
    except np.linalg.LinAlgError:
        vals = np.clip(vals, floor, None)
        sqrt_info = (np.sqrt(vals)[:, None] * vecs.T)
        return _upper_triangular_qr_factor(sqrt_info)


def _upper_triangular_qr_factor(rows: np.ndarray) -> np.ndarray:
    _, r_factor = np.linalg.qr(np.asarray(rows, dtype=float), mode="reduced")
    n_cols = rows.shape[1]
    r_factor = r_factor[:n_cols, :n_cols]
    signs = np.where(np.diag(r_factor) < 0.0, -1.0, 1.0)
    return signs[:, None] * r_factor


def _safe_covariance_from_information(information: np.ndarray) -> np.ndarray:
    info = _symmetrize(np.asarray(information, dtype=float))
    if not np.all(np.isfinite(info)):
        raise ValueError(
            "Posterior information matrix contains nonfinite values; "
            "covariance decomposition was not attempted."
        )
    vals, vecs = np.linalg.eigh(info)
    max_val = float(np.max(np.abs(vals))) if vals.size else 1.0
    floor = max(max_val * 1e-14, np.finfo(float).eps)
    vals = np.clip(vals, floor, None)
    return _symmetrize((vecs / vals) @ vecs.T)


class RankDeficientCovarianceError(np.linalg.LinAlgError):
    """No finite covariance exists for at least one direction of the problem.

    Phase 17-R1COV.  Raised in preference to returning a plausible-looking
    finite matrix: a caller told "no covariance exists" can act correctly,
    whereas a caller handed a floor-derived number cannot tell that anything
    went wrong.
    """

    def __init__(self, message: str, *, rank: int, n: int,
                 singular_ratio: float, threshold: float):
        super().__init__(message)
        self.rank = rank
        self.n = n
        self.singular_ratio = singular_ratio
        self.threshold = threshold


def _square_root_covariance_from_design(
    h_full: np.ndarray,
    w_diag: np.ndarray,
    prior_inv: np.ndarray,
    scale: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Phase 17-R1COV.  Posterior covariance without forming H^T W H.

    Returns ``(covariance_physical, sqrt_information_physical)``.

    WHY THIS EXISTS.  ``_safe_covariance_from_information`` recovers covariance
    by eigendecomposing the normal matrix and clipping eigenvalues at
    ``max_eig * 1e-14``.  For the K-augmented problem that clip is not a
    safety net, it is the answer: R1M measured that the reported sigma_K is
    reproduced to 1.5e-10 by ``sqrt(K_scale**2 / floor)`` alone, and that it
    scales linearly with the arbitrary K bookkeeping constant while every
    physical quantity stays invariant.

    The root cause is that forming the normal matrix squares the condition
    number exactly -- measured ratio cond(H^T W H) / cond(H_w)**2 = 1.0000 on
    every tested arc.  The whitened, scaled DESIGN matrix is conditioned at
    1e8-2.6e9 against a double-precision limit of 1/eps = 4.5e15, so the weak
    K direction is comfortably resolvable; squaring pushes it past the limit.

    This routine therefore never forms the normal matrix.  It builds

        A = [ W^(1/2) H S ; L^T ]      with  L L^T = S^T P0^-1 S

    factors A = Q R, and recovers P = R^-1 R^-T by two triangular solves.

    Qualified in Phase 17-R1COV against an EXACT rational-arithmetic oracle
    (agreement <= 1.6e-13 on sigma_K and <= 6.8e-12 across the full
    covariance), for scaling invariance (spread 0.0 across K scales spanning
    4x), for correct prior response, and against a sequentially accumulated
    SRIF R factor.

    Note that ``_sqrt_information_from_information`` cannot serve this purpose:
    it applies the SAME eigenvalue floor and then factors the already-floored
    matrix, so it is a square root OF the defect (measured 90-99.6% error).
    """
    h_full = np.asarray(h_full, dtype=float)
    w_diag = np.asarray(w_diag, dtype=float)
    n = h_full.shape[1]

    rows = [np.sqrt(w_diag)[:, None] * (h_full @ scale)]
    if prior_inv is not None:
        prior_scaled = _symmetrize(scale.T @ np.asarray(prior_inv, float) @ scale)
        # eigendecomposition rather than Cholesky: the prior information matrix
        # is routinely only SEMI-definite here (data-only is all zeros, and a
        # partial prior constrains some parameters and not others), and
        # Cholesky raises on both.
        p_vals, p_vecs = np.linalg.eigh(prior_scaled)
        keep = p_vals > 0.0
        if np.any(keep):
            rows.append(np.sqrt(p_vals[keep])[:, None] * p_vecs[:, keep].T)
    a_aug = np.vstack(rows)

    r_factor = np.asarray(np.linalg.qr(a_aug, mode="r"))[:n, :n]
    signs = np.where(np.diag(r_factor) < 0.0, -1.0, 1.0)
    r_factor = signs[:, None] * r_factor

    # Rank test on the SINGULAR VALUES of R (a triangular factor's diagonal can
    # be arbitrarily unrepresentative of them).  The criterion is a pure ratio,
    # hence invariant to any uniform rescaling -- precisely the scale-awareness
    # the absolute eigenvalue floor lacked.  On the weak-K lunar arcs the ratio
    # is ~3.8e-10 against a threshold of ~1.6e-15, five orders of margin, so
    # the weak direction is retained on its own merits.
    sv = np.linalg.svd(r_factor, compute_uv=False)
    threshold = float(n) * float(np.finfo(float).eps)
    ratio = float(sv[-1] / sv[0]) if sv[0] > 0.0 else 0.0
    rank = int(np.sum(sv > sv[0] * threshold))
    if rank < n or not np.all(np.isfinite(r_factor)):
        raise RankDeficientCovarianceError(
            "augmented problem is numerically rank %d of %d "
            "(sigma_min/sigma_max = %.3e, resolvability threshold %.3e); "
            "no finite covariance exists for the unresolved direction"
            % (rank, n, ratio, threshold),
            rank=rank, n=n, singular_ratio=ratio, threshold=threshold)

    eye = np.eye(n)
    y_factor = solve_triangular(r_factor, eye, trans="T", lower=False)
    cov_scaled = solve_triangular(r_factor, y_factor, lower=False)
    covariance = scale @ _symmetrize(cov_scaled) @ scale.T

    # R is expressed in scaled coordinates; map it back so the reported
    # sqrt-information satisfies R_phys^T R_phys = posterior_information.
    # scale is diagonal, so dividing columns preserves upper-triangularity.
    sqrt_information = r_factor / np.diag(scale)[None, :]
    return _symmetrize(covariance), sqrt_information


# WP4.3 (EST-07).  Before WP4.3 BLS-LM called a step singular when the normal matrix,
# formed in bookkeeping units (1e6 m, 1e3 m/s, bias/K scales), had cond > 1e15, while
# SRIF tested cond(R) > 1e14 -- i.e. a normal-equivalent 1e28 -- in the same units, and
# stats.condition_number reported the two different quantities under one name.  Every
# batch estimator now measures the condition of the column-equilibrated system as a
# normal-equivalent number (cond(R_eq)**2, or cond of the Jacobi-equilibrated normal
# matrix, identical in exact arithmetic), so the test is invariant to the units and the
# same for every estimator.  The 1e15 limit is HARDEN-BLS1's (_lm_step_square_root).
SINGULAR_CONDITION_LIMIT = 1e15
# EU M8 D6: a column whose largest |entry| lies outside [2**-480, 2**480] has squares that
# overflow (from about 1e154) or lose digits as subnormals (below about 1e-154) in the column
# norm.  2**480 leaves 2**64 rows of headroom below the float64 maximum 2**1024, and 2**-960
# is far above the smallest normal 2**-1022.
_COLUMN_NORM_SAFE_MAX = 2.0**480
_COLUMN_NORM_SAFE_MIN = 2.0**-480


def _equilibrated_condition(matrix: np.ndarray, *, normal: bool) -> tuple[float, int]:
    """(normal-equivalent condition number, numerical rank) after column equilibration.

    ``normal=True``: ``matrix`` is a symmetric normal matrix, equilibrated by its
    diagonal.  ``normal=False``: ``matrix`` is a factor or design (R, or [A; ...]),
    equilibrated by its column norms; the condition number is squared.  A column whose
    largest |entry| is outside the safe range is first scaled by a power of two (exact,
    so the equilibrated matrix is the same); other inputs take the unscaled path (EU M8 D6).
    """
    m = np.asarray(matrix, dtype=float)
    if not np.all(np.isfinite(m)):
        return float("inf"), 0
    if normal:
        d = np.sqrt(np.abs(np.diag(m)))
        d[d == 0.0] = 1.0
        eq = m / d[:, None] / d[None, :]
        return float(np.linalg.cond(eq)), int(np.linalg.matrix_rank(eq, hermitian=True))
    peak = np.max(np.abs(m), axis=0, initial=0.0)
    if np.any(peak > _COLUMN_NORM_SAFE_MAX) or np.any((peak > 0.0) & (peak < _COLUMN_NORM_SAFE_MIN)):
        m = np.ldexp(m, -np.frexp(peak)[1])
    col = np.linalg.norm(m, axis=0)
    col[col == 0.0] = 1.0
    eq = m / col
    return float(np.linalg.cond(eq)) ** 2, int(np.linalg.matrix_rank(eq))


def _symmetrize(matrix: np.ndarray) -> np.ndarray:
    return 0.5 * (matrix + matrix.T)


def _undamped_step_condition(step_fn, h_initial, residual, w_diag, scale, prior_inv_scaled, prior_rhs_scaled):
    """F4 WP4.2-R: (condition, rank) of the last linearization without the LM damping term.

    The step's own condition includes lambda*D and so depends on where the damping schedule ended; the
    reported number is the design's, the quantity SRIF reports (WP4.3).
    """
    _, condition_number, rank, _ = step_fn(h_initial, residual, w_diag, scale, prior_inv_scaled, prior_rhs_scaled, 0.0)
    return condition_number, rank

def _lm_step(
    h_initial: np.ndarray,
    residual: np.ndarray,
    w_diag: np.ndarray,
    scale: np.ndarray,
    prior_inv_scaled: np.ndarray,
    prior_rhs_scaled: np.ndarray,
    lambda_damping: float,
    damping_diag: np.ndarray | None = None,
) -> tuple[np.ndarray, float, int, bool]:
    h_scaled = h_initial @ scale
    weighted_h = h_scaled * w_diag[:, None]
    atwa = h_scaled.T @ weighted_h
    atwb = h_scaled.T @ (w_diag * residual) + prior_rhs_scaled
    # WP4.2b: ``damping_diag`` (scaled units) replaces diag(A^T A) when given
    damping_matrix = np.diag(np.diag(atwa) if damping_diag is None else np.asarray(damping_diag, dtype=float))
    if not np.any(np.diag(damping_matrix)):
        damping_matrix = np.eye(atwa.shape[0])
    normal_matrix = atwa + lambda_damping * damping_matrix + prior_inv_scaled
    condition_number, rank = _equilibrated_condition(normal_matrix, normal=True)
    if not np.all(np.isfinite(normal_matrix)) or condition_number > SINGULAR_CONDITION_LIMIT:
        return np.zeros(h_initial.shape[1]), condition_number, rank, True
    # WP4.3: solve the Jacobi-equilibrated system the condition test was made on.
    d = np.sqrt(np.abs(np.diag(normal_matrix)))
    d[d == 0.0] = 1.0
    try:
        step_bar = np.linalg.solve(normal_matrix / d[:, None] / d[None, :], atwb / d) / d
    except np.linalg.LinAlgError:
        return np.zeros(h_initial.shape[1]), condition_number, rank, True
    return scale @ step_bar, condition_number, rank, False


def _lm_step_square_root(
    h_initial: np.ndarray,
    residual: np.ndarray,
    w_diag: np.ndarray,
    scale: np.ndarray,
    prior_inv_scaled: np.ndarray,
    prior_rhs_scaled: np.ndarray,
    lambda_damping: float,
    damping_diag: np.ndarray | None = None,
) -> tuple[np.ndarray, float, int, bool]:
    """The SAME damped LM step as :func:`_lm_step`, solved without the normal matrix.

    Phase 17-HARDEN-BLS1.  ``_lm_step`` solves

        (A^T A + lambda D + P) d = A^T b + p,   A = sqrt(W) H scale,
        D = diag(A^T A)  (identity if that is all zero),

    by forming the normal matrix in the caller's bookkeeping units and calling
    it singular above cond 1e15.  With K_SRP solved for, those units (1e6 m,
    1e3 m/s, k_srp_scale) leave the columns ~1e8 apart in norm, so the formed
    matrix measured cond ~1e16-1e17 on a design whose column-equilibrated
    normal matrix has cond ~1e8: every small-lambda step was declared
    singular, the retry pushed lambda to ~1, and the weakly-determined
    state/K direction (normalised eigenvalue ~4e-8) could never be stepped
    along.  That is a units artefact, the same squaring Phase 17-R1M/R1COV
    removed from the covariance.

    Here the identical system is written as the stacked least-squares problem
    [A; sqrt(lambda D); U] d = [b; 0; U dbar] (U^T U = P, P dbar = p), whose
    normal equations ARE the system above, and solved by QR after column
    equilibration.  The objective, the damping matrix, lambda and its schedule
    are unchanged; only the arithmetic is.  The singularity guard keeps its
    threshold and its meaning -- cond of the normal matrix > 1e15 -- now
    evaluated in the equilibrated basis (cond(R)^2), so it no longer depends
    on the arbitrary units (contract s19/s20: scaling is numerical only).
    """
    a = (h_initial @ scale) * np.sqrt(w_diag)[:, None]
    b = np.sqrt(w_diag) * residual
    n = a.shape[1]
    d = np.einsum("ij,ij->j", a, a) if damping_diag is None else np.asarray(damping_diag, dtype=float)
    if not np.any(d):
        d = np.ones(n)
    rows, rhs = [a, np.diag(np.sqrt(lambda_damping * d))], [b, np.zeros(n)]
    if np.any(prior_inv_scaled):
        ev, vec = np.linalg.eigh(_symmetrize(prior_inv_scaled))
        u = np.sqrt(np.clip(ev, 0.0, None))[:, None] * vec.T
        dbar = np.linalg.lstsq(prior_inv_scaled, prior_rhs_scaled, rcond=None)[0]
        rows.append(u)
        rhs.append(u @ dbar)
    stacked = np.vstack(rows)
    if not np.all(np.isfinite(stacked)):
        return np.zeros(h_initial.shape[1]), float("inf"), 0, True
    col = np.linalg.norm(stacked, axis=0)
    col[col == 0.0] = 1.0
    q, r = np.linalg.qr(stacked / col)
    condition_number = float(np.linalg.cond(r)) ** 2
    rank = int(np.linalg.matrix_rank(r))
    if not np.isfinite(condition_number) or condition_number > SINGULAR_CONDITION_LIMIT:
        return np.zeros(h_initial.shape[1]), condition_number, rank, True
    step_bar = np.linalg.solve(r, q.T @ np.concatenate(rhs)) / col
    return scale @ step_bar, condition_number, rank, False


#: WP4.2b (EST-08): Levenberg-Marquardt damping schedules.  ``"fixed"`` is the
#: historical schedule (lambda / 5 after an accepted step, x 10 after a rejected
#: one, damping matrix diag(A^T A)): it ignores how well the linear model
#: predicted the gain, and a column carried only by the prior is not damped.
#: ``"nielsen"`` updates lambda from the gain ratio rho = actual / predicted
#: decrease of the scored objective (Nielsen 1999; Madsen, Nielsen & Tingleff
#: 2004, eq. 3.16), and damps with More's (1978) D = running maximum of
#: diag(A^T A + P), so each parameter is damped on the scale of all the
#: information it carries.  The objective, step acceptance and the WP4.2
#: certificate are the same for both schedules.
LM_DAMPING_SCHEDULES = ("fixed", "nielsen")
LM_LAMBDA_FLOOR = 1e-12
LM_LAMBDA_LIMIT = 1e12


class _LMDamping:
    """lambda and the damping matrix of one BLS-LM solve (WP4.2b)."""

    def __init__(self, lambda0: float, schedule: str):
        if schedule not in LM_DAMPING_SCHEDULES:
            raise ValueError(f"damping_schedule must be one of {LM_DAMPING_SCHEDULES}, got {schedule!r}.")
        self.value = float(lambda0)
        self.schedule = schedule
        self._nu = 2.0
        self._diag = None

    def damping_diag(self, h_initial, w_diag, scale, prior_inv_scaled):
        """More's D for ``"nielsen"``; ``None`` (the step's own diag(A^T A)) for ``"fixed"``."""
        if self.schedule == "fixed":
            return None
        a = (h_initial @ scale) * np.sqrt(w_diag)[:, None]
        d = np.einsum("ij,ij->j", a, a) + np.diag(prior_inv_scaled)
        self._diag = d if self._diag is None else np.maximum(self._diag, d)
        return self._diag

    def accepted(self, actual_decrease: float, predicted_decrease: float) -> None:
        if self.schedule == "fixed":
            self.value = max(self.value / 5.0, LM_LAMBDA_FLOOR)
            return
        rho = actual_decrease / predicted_decrease if predicted_decrease > 0.0 else 0.0
        self.value = max(self.value * max(1.0 / 3.0, 1.0 - (2.0 * rho - 1.0) ** 3), LM_LAMBDA_FLOOR)
        self._nu = 2.0

    def rejected(self) -> None:
        if self.schedule == "fixed":
            self.value *= 10.0
            return
        self.value *= self._nu
        self._nu *= 2.0

    @property
    def exhausted(self) -> bool:
        return self.value > LM_LAMBDA_LIMIT


#: Phase 17-HARDEN-D27 stationarity threshold on the Gauss-Newton decrement
#: (dimensionless, posterior-sigma units).  Declared before any case was scored.
STATIONARITY_DECREMENT_TOL = 0.1


def _predicted_decrease(
    h_initial: np.ndarray,
    residual: np.ndarray,
    w_diag: np.ndarray,
    step: np.ndarray,
    prior_offset: np.ndarray,
    prior_inv: np.ndarray | None,
) -> float:
    """Decrease of the linearised scored objective (2 J_MAP) for ``step``.

    ``prior_offset`` is the current state minus the prior mean (full solve
    vector); ``prior_inv`` is ``None`` when the objective has no prior term.
    Phase 17-HARDEN-D30.
    """
    after = residual - h_initial @ step
    gain = float(np.dot(w_diag * residual, residual) - np.dot(w_diag * after, after))
    if prior_inv is not None:
        moved = prior_offset + step
        gain += float(prior_offset @ prior_inv @ prior_offset - moved @ prior_inv @ moved)
    return gain


def _gauss_newton_decrement(
    h_initial: np.ndarray,
    residual: np.ndarray,
    w_diag: np.ndarray,
    scale: np.ndarray,
    prior_inv_scaled: np.ndarray | None,
    prior_rhs_scaled: np.ndarray | None,
) -> float:
    """Undamped Gauss-Newton decrement of the objective at the current point.

    Phase 17-HARDEN-D27.  For the whitened stacked system [A; U] d = [b; U dbar]
    (U^T U = P, P dbar = p, exactly the rows :func:`_lm_step_square_root`
    builds, with lambda = 0) the full Gauss-Newton step d removes

        delta^2 = || [A; U] d ||^2 = g^T N^+ g,   g = A^T b + p,  N = A^T A + P,

    from the cost r^T W r (+ prior term) under the linear model: the squared
    Newton decrement (Boyd & Vandenberghe 2004, s9.5.1).  delta is also the
    step's length in the posterior metric, so every parameter is within
    delta posterior sigma of the linearised minimiser (|d_i| / sigma_i <= delta).
    It is unit-free, needs no damping, and is computed by column-equilibrated
    least squares, so a rank-deficient direction contributes nothing instead of
    failing the solve.  Pass ``prior_inv_scaled=None`` for a data-only objective.
    """
    a = (h_initial @ scale) * np.sqrt(w_diag)[:, None]
    b = np.sqrt(w_diag) * residual
    rows, rhs = [a], [b]
    if prior_inv_scaled is not None and np.any(prior_inv_scaled):
        ev, vec = np.linalg.eigh(_symmetrize(prior_inv_scaled))
        u = np.sqrt(np.clip(ev, 0.0, None))[:, None] * vec.T
        dbar = np.linalg.lstsq(prior_inv_scaled, prior_rhs_scaled, rcond=None)[0]
        rows.append(u)
        rhs.append(u @ dbar)
    stacked = np.vstack(rows)
    target = np.concatenate(rhs)
    if not (np.all(np.isfinite(stacked)) and np.all(np.isfinite(target))):
        return float("inf")
    col = np.linalg.norm(stacked, axis=0)
    col[col == 0.0] = 1.0
    step_bar = np.linalg.lstsq(stacked / col, target, rcond=None)[0]
    return float(np.linalg.norm((stacked / col) @ step_bar))


def _damping_exhaustion_status(*decrement_args) -> tuple[str, str, float]:
    """Status of a BLS-LM solve whose damping passed the 1e12 guard.

    Phase 17-HARDEN-D27.  Damping exhaustion only says that no trial step
    lowered the scored cost.  At a minimiser that is expected: the remaining
    Gauss-Newton gain falls below the objective's integration noise, every
    trial is rejected and lambda climbs to the guard.  Far from a minimiser it
    is a genuine failure.  The two are told apart by the undamped decrement at
    the incumbent point, never by lambda itself: ``Converged`` /
    ``STATIONARY_AT_DAMPING_LIMIT`` only when the whole remaining correction is
    within ``STATIONARITY_DECREMENT_TOL`` posterior sigma, else ``DampingLimit``
    / ``LAMBDA_HARD_LIMIT`` exactly as before.  The returned estimate is the
    same either way.
    """
    decrement = _gauss_newton_decrement(*decrement_args)
    if np.isfinite(decrement) and decrement <= STATIONARITY_DECREMENT_TOL:
        return "Converged", "STATIONARY_AT_DAMPING_LIMIT", decrement
    return "DampingLimit", "LAMBDA_HARD_LIMIT", decrement


#: WP4.1 (EST-03): a rejected SRIF step is halved along its own QR direction at
#: most this many times (1/1024 of the full step) before the incumbent is
#: certified stationary or declared stalled.
SRIF_MAX_STEP_HALVINGS = 10


def _srif_backtrack(score, step: np.ndarray, current_cost: float) -> tuple[np.ndarray | None, float, int]:
    """First of ``step, step/2, ...`` whose scored cost is below ``current_cost``.

    WP4.1.  Returns ``(step, cost, halvings)``, or ``(None, inf, halvings)`` when
    every trial is rejected.  Before WP4.1 a rejected SRIF step reset to the
    incumbent and recomputed the identical step until ``max_iter``.
    """
    trial = np.asarray(step, dtype=float)
    for halvings in range(SRIF_MAX_STEP_HALVINGS + 1):
        cost = score(trial)
        if cost < current_cost:
            return trial, cost, halvings
        trial = 0.5 * trial
    return None, float("inf"), SRIF_MAX_STEP_HALVINGS


def _srif_exhaustion_status(
    h_initial: np.ndarray,
    residual: np.ndarray,
    w_diag: np.ndarray,
    scale: np.ndarray,
    objective_prior_sqrt: np.ndarray | None,
    prior_offset: np.ndarray | None,
) -> tuple[str, str, float]:
    """Status of an SRIF solve whose line search found no descent at the caller's tolerance.

    WP4.1, the SRIF counterpart of :func:`_damping_exhaustion_status`: at a
    minimiser every trial is rejected once the remaining gain is below the
    objective's integration noise, so the incumbent is certified by the undamped
    Gauss-Newton decrement of the SCORED objective.  ``objective_prior_sqrt`` is
    the square root of that objective's prior term (``None`` for data only) and
    ``prior_offset`` the prior mean minus the incumbent, both in solve units.
    """
    certified, decrement = _stationarity_certified(
        h_initial, residual, w_diag, scale, *_objective_prior_terms(scale, objective_prior_sqrt, prior_offset))
    if certified:
        return "Converged", "STATIONARY_AT_LINE_SEARCH_LIMIT", decrement
    return "NoDescent", "LINE_SEARCH_EXHAUSTED", decrement


def _objective_prior_terms(scale, objective_prior_sqrt, prior_offset):
    """``(prior_inv_scaled, prior_rhs_scaled)`` of a square-root prior for the decrement; ``(None, None)`` if absent."""
    if objective_prior_sqrt is None:
        return None, None
    information = objective_prior_sqrt.T @ objective_prior_sqrt
    return scale.T @ information @ scale, scale.T @ information @ prior_offset


def _stationarity_certified(*decrement_args) -> tuple[bool, float]:
    """WP4.2 (EST-04/05): the unit-free convergence certificate.

    ``True`` when the undamped Gauss-Newton decrement (:func:`_gauss_newton_decrement`,
    same arguments) is within ``STATIONARITY_DECREMENT_TOL`` posterior sigma.  The
    historical triggers -- relative cost change below ``tol_cost_stability`` or a
    step norm below ``tol_step_norm`` -- mix metres, m/s and bias units and fire on
    any heavily damped step; they now only nominate the accepted point, which is
    re-linearised at the caller's tolerance and declared converged only if this
    certificate holds there.
    """
    decrement = _gauss_newton_decrement(*decrement_args)
    return bool(np.isfinite(decrement) and decrement <= STATIONARITY_DECREMENT_TOL), decrement


def _limit_step(step: np.ndarray, *, pos_limit_m: float) -> np.ndarray:
    step = np.asarray(step, dtype=float).copy()
    pos_step_norm = float(np.linalg.norm(step[:3]))
    if pos_step_norm > pos_limit_m:
        step *= pos_limit_m / pos_step_norm
    return step


def _robust_weight_diagonal(
    base_w_diag: np.ndarray,
    residual: np.ndarray,
    iteration: int,
    *,
    enabled: bool,
    outlier_sigma: float,
    max_outlier_fraction: float,
) -> tuple[np.ndarray, int, float]:
    base_w_diag = np.asarray(base_w_diag, dtype=float)
    if not enabled or iteration <= 2:
        return base_w_diag.copy(), 0, 1.0

    sigma = np.full(base_w_diag.shape, np.inf, dtype=float)
    valid = base_w_diag > 0.0
    sigma[valid] = 1.0 / np.sqrt(base_w_diag[valid])
    normalized = np.abs(residual) / sigma
    bad = normalized > outlier_sigma
    rejected = int(np.sum(bad))
    max_rejected = int(np.floor(max_outlier_fraction * base_w_diag.size))
    if rejected == 0 or rejected > max_rejected:
        return base_w_diag.copy(), 0, 1.0

    w_diag = base_w_diag.copy()
    w_diag[bad] = 0.0
    active_fraction = float(np.count_nonzero(w_diag > 0.0) / w_diag.size)
    return w_diag, rejected, active_fraction


def _position_weight_diagonal(obs_data: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    sigma = measurement_sigma_vector(obs_data, pass_geo, "position")
    return 1.0 / sigma**2


def _range_rate_weight_diagonal(obs_data: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    sigma = measurement_sigma_vector(obs_data, pass_geo, "range_rate")
    return 1.0 / sigma**2


def _position_residual_from_h(obs_data: np.ndarray, h_meas: np.ndarray) -> np.ndarray:
    diff = obs_data[:, 1:4] - h_meas
    diff[:, 1] = np.arctan2(np.sin(diff[:, 1]), np.cos(diff[:, 1]))
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    return diff.T.reshape(-1, order="F")


def _range_rate_residual_from_h(obs_data: np.ndarray, h_meas: np.ndarray) -> np.ndarray:
    diff = obs_data[:, 1:5] - h_meas
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    diff[:, 3] = np.arctan2(np.sin(diff[:, 3]), np.cos(diff[:, 3]))
    return diff.T.reshape(-1, order="F")


def _resolve_range_rate_bias_config(
    solve_for_size: int,
    nx: int,
    num_stations: int,
    bias_mode: str | None,
) -> dict:
    if solve_for_size < nx:
        raise ValueError("x_nominal0 must contain at least the 6 dynamic state elements.")

    if bias_mode is None:
        if solve_for_size == nx:
            bias_mode = "none"
        elif solve_for_size == nx + 4:
            bias_mode = "global_full"
        else:
            raise ValueError(
                "Provide bias_mode for station-specific RR solve-for vectors. "
                "Supported modes: station_angles, station_full."
            )

    bias_mode = bias_mode.lower()
    if bias_mode == "global_rr_full":
        bias_mode = "global_full"
    elif bias_mode == "station_rr_full":
        bias_mode = "station_full"

    if bias_mode == "none":
        expected = nx
        block_size = 0
    elif bias_mode == "global_full":
        expected = nx + 4
        block_size = 4
    elif bias_mode == "station_angles":
        expected = nx + 2 * num_stations
        block_size = 2
    elif bias_mode == "station_full":
        expected = nx + 4 * num_stations
        block_size = 4
    else:
        raise ValueError(f"Unsupported RR bias mode: {bias_mode}")

    if solve_for_size != expected:
        raise ValueError(f"bias_mode={bias_mode} expects solve-for size {expected}, got {solve_for_size}.")

    return {
        "mode": bias_mode,
        "size": solve_for_size - nx,
        "block_size": block_size,
        "num_stations": num_stations,
    }


def _range_rate_bias_prior_and_scale(bias_cfg: dict) -> tuple[list[float], list[float]]:
    if bias_cfg["mode"] == "none":
        return [], []

    sig_range = 100.0
    sig_rr = 1e-2
    sig_angle = np.deg2rad(0.05)

    if bias_cfg["mode"] in {"global_full", "station_full"}:
        prior_block = [1.0 / sig_range**2, 1.0 / sig_rr**2, 1.0 / sig_angle**2, 1.0 / sig_angle**2]
        scale_block = [1e2, 1e-3, 1e-5, 1e-5]
    elif bias_cfg["mode"] == "station_angles":
        prior_block = [1.0 / sig_angle**2, 1.0 / sig_angle**2]
        scale_block = [1e-5, 1e-5]
    else:
        return [], []

    n_blocks = 1 if bias_cfg["mode"] == "global_full" else bias_cfg["num_stations"]
    return prior_block * n_blocks, scale_block * n_blocks


def _apply_range_rate_bias(
    h_meas: np.ndarray,
    obs_data: np.ndarray,
    bias: np.ndarray,
    bias_cfg: dict,
) -> np.ndarray:
    if bias.size == 0 or bias_cfg["mode"] == "none":
        return h_meas

    h_aug = h_meas.copy()
    if bias_cfg["mode"] == "global_full":
        return h_aug + bias.reshape(1, 4)

    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 5]) - 1
        if bias_cfg["mode"] == "station_angles":
            col0 = station_id * 2
            h_aug[obs_idx, 2:4] += bias[col0 : col0 + 2]
        elif bias_cfg["mode"] == "station_full":
            col0 = station_id * 4
            h_aug[obs_idx, :] += bias[col0 : col0 + 4]
    return h_aug


def _range_rate_bias_jacobian(obs_data: np.ndarray, bias_cfg: dict) -> np.ndarray:
    n_obs = obs_data.shape[0]
    if bias_cfg["mode"] == "global_full":
        return np.tile(np.eye(4), (n_obs, 1))
    if bias_cfg["mode"] == "station_angles":
        hb = np.zeros((n_obs * 4, bias_cfg["size"]), dtype=float)
        for obs_idx in range(n_obs):
            row0 = obs_idx * 4
            station_id = int(obs_data[obs_idx, 5]) - 1
            col0 = station_id * 2
            hb[row0 + 2, col0] = 1.0
            hb[row0 + 3, col0 + 1] = 1.0
        return hb
    if bias_cfg["mode"] == "station_full":
        hb = np.zeros((n_obs * 4, bias_cfg["size"]), dtype=float)
        for obs_idx in range(n_obs):
            row0 = obs_idx * 4
            station_id = int(obs_data[obs_idx, 5]) - 1
            col0 = station_id * 4
            hb[row0 : row0 + 4, col0 : col0 + 4] = np.eye(4)
        return hb
    return np.zeros((n_obs * 4, 0), dtype=float)


def _resolve_position_bias_config(
    solve_for_size: int,
    nx: int,
    num_stations: int,
    bias_mode: str | None,
) -> dict:
    if solve_for_size < nx:
        raise ValueError("x_nominal0 must contain at least the 6 dynamic state elements.")

    if bias_mode is None:
        if solve_for_size == nx:
            bias_mode = "none"
        elif solve_for_size == nx + 3:
            bias_mode = "global_full"
        else:
            raise ValueError(
                "Provide bias_mode for station-specific solve-for vectors. "
                "Supported modes: station_angles, station_full."
            )

    bias_mode = bias_mode.lower()
    if bias_mode == "none":
        expected = nx
        block_size = 0
    elif bias_mode == "global_full":
        expected = nx + 3
        block_size = 3
    elif bias_mode == "station_angles":
        expected = nx + 2 * num_stations
        block_size = 2
    elif bias_mode == "station_full":
        expected = nx + 3 * num_stations
        block_size = 3
    else:
        raise ValueError(f"Unsupported position bias mode: {bias_mode}")

    if solve_for_size != expected:
        raise ValueError(f"bias_mode={bias_mode} expects solve-for size {expected}, got {solve_for_size}.")

    return {
        "mode": bias_mode,
        "size": solve_for_size - nx,
        "block_size": block_size,
        "num_stations": num_stations,
    }


def _position_bias_prior_and_scale(bias_cfg: dict) -> tuple[list[float], list[float]]:
    sig_range = 100.0
    sig_angle = np.deg2rad(0.05)

    if bias_cfg["mode"] in {"global_full", "station_full"}:
        prior_block = [1.0 / sig_range**2, 1.0 / sig_angle**2, 1.0 / sig_angle**2]
        scale_block = [1e2, 1e-5, 1e-5]
    elif bias_cfg["mode"] == "station_angles":
        prior_block = [1.0 / sig_angle**2, 1.0 / sig_angle**2]
        scale_block = [1e-5, 1e-5]
    else:
        return [], []

    n_blocks = 1 if bias_cfg["mode"] == "global_full" else bias_cfg["num_stations"]
    return prior_block * n_blocks, scale_block * n_blocks


def _apply_position_bias(h_meas: np.ndarray, obs_data: np.ndarray, bias: np.ndarray, bias_cfg: dict) -> np.ndarray:
    if bias.size == 0 or bias_cfg["mode"] == "none":
        return h_meas

    h_aug = h_meas.copy()
    mode = bias_cfg["mode"]
    if mode == "global_full":
        return h_aug + bias.reshape(1, 3)

    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 4]) - 1
        if mode == "station_angles":
            col0 = station_id * 2
            h_aug[obs_idx, 1:3] += bias[col0 : col0 + 2]
        elif mode == "station_full":
            col0 = station_id * 3
            h_aug[obs_idx, :] += bias[col0 : col0 + 3]
    return h_aug


def _position_bias_jacobian(obs_data: np.ndarray, bias_cfg: dict) -> np.ndarray:
    n_obs = obs_data.shape[0]
    mode = bias_cfg["mode"]

    if mode == "global_full":
        return np.tile(np.eye(3), (n_obs, 1))
    if mode == "station_angles":
        hb = np.zeros((n_obs * 3, bias_cfg["size"]), dtype=float)
        for obs_idx in range(n_obs):
            row0 = obs_idx * 3
            station_id = int(obs_data[obs_idx, 4]) - 1
            col0 = station_id * 2
            hb[row0 + 1, col0] = 1.0
            hb[row0 + 2, col0 + 1] = 1.0
        return hb
    if mode == "station_full":
        hb = np.zeros((n_obs * 3, bias_cfg["size"]), dtype=float)
        for obs_idx in range(n_obs):
            row0 = obs_idx * 3
            station_id = int(obs_data[obs_idx, 4]) - 1
            col0 = station_id * 3
            hb[row0 : row0 + 3, col0 : col0 + 3] = np.eye(3)
        return hb
    return np.zeros((n_obs * 3, 0), dtype=float)


# ---------------------------------------------------------------------------
# Two-way range (M3): scalar converged-event observable.
#
# Both estimators consume the same (N, 6) arc-initial-state Jacobian from
# two_way_range_nominal_and_initial_jacobian; the rows already embed the
# event-epoch STMs, so no STM is applied here.  Bias solve-for states are not
# supported for this observable in M3 (deferred to the noise/bias phase).
# ---------------------------------------------------------------------------

_TWO_WAY_RANGE_NO_BIAS_CFG: dict = {"size": 0, "mode": None}

#: Phase C1-I.  A pass generated by ``relativistic_light_time.generate_two_way_range_measurements_ssb``
#: carries this profile; its nominal values, residuals and Jacobian come from that module (barycentric
#: light time, Shapiro delay, TT interval).  Every other profile runs the Moon-centred M3 code unchanged.
_TWO_WAY_SSB_PROFILE = "two_way_light_time_ssb"


def _two_way_nominal_and_jacobian(obs_data, pass_geo, x_aug_hist):
    if getattr(pass_geo, "measurement_model_profile", None) == _TWO_WAY_SSB_PROFILE:
        from .relativistic_light_time import two_way_range_nominal_and_initial_jacobian_ssb
        return two_way_range_nominal_and_initial_jacobian_ssb(obs_data, pass_geo, x_aug_hist)
    return two_way_range_nominal_and_initial_jacobian(obs_data, pass_geo, x_aug_hist)


def _two_way_residuals(state_history, obs_data, pass_geo):
    if getattr(pass_geo, "measurement_model_profile", None) == _TWO_WAY_SSB_PROFILE:
        from .relativistic_light_time import compute_two_way_range_residuals_ssb
        return compute_two_way_range_residuals_ssb(state_history, obs_data, pass_geo)
    return compute_two_way_range_residuals(state_history, obs_data, pass_geo)

#: Phase 17-R.  K_SRP solve-for is a separate opt-in mechanism from the M3
#: bias states above: it is activated by srp=/solve_for_k_srp=, never by
#: bias_mode, and x_nominal0 always stays a 6-vector (K is tracked alongside,
#: not concatenated into it).  See estimate_two_way_range_bls_lm.


def _two_way_range_k_srp_column(
    obs_data: np.ndarray,
    x_aug_hist: np.ndarray,
    h_initial: np.ndarray,
) -> np.ndarray:
    """K_SRP design-matrix column for the two-way range Jacobian.

    Reuses the Phase-17A-R-qualified composition, rather than re-deriving the
    event-solver mathematics (out of Phase 17-R's scope):

        H_K(t3_i) = H_x0(t3_i) . Phi(t3_i)^-1 . S_K(t3_i)

    ``H_x0`` is the already-qualified range Jacobian returned by
    ``two_way_range_nominal_and_initial_jacobian``; ``Phi`` and ``S_K`` are the
    already-qualified STM and trajectory sensitivity from
    ``propagate_state_with_k_sensitivity``.  ``obs_data`` column 3 is the
    1-based grid index used to GENERATE each receive tag, so ``Phi``/``S_K``
    are read at the exact epoch, not interpolated.  Phase 17A-R independently
    validated this composition against the production observable evaluated at
    perturbed inputs (never against this same formula) to a best relative
    error of about 4.6e-09 (measurement composition) and 4.9e-08 (full
    end-to-end), with a resolved plateau-then-roundoff convergence structure
    across 14 finite-difference steps.
    """
    time_idx = np.asarray(obs_data[:, 3], dtype=int) - 1
    phi_all = x_aug_hist[:, 6:42]
    s_k_all = x_aug_hist[:, 42:48]
    h_k = np.zeros(obs_data.shape[0], dtype=float)
    for i, row in enumerate(time_idx):
        phi_i = phi_all[row].reshape((6, 6), order="F")
        v_i = np.linalg.solve(phi_i, s_k_all[row])
        h_k[i] = float(h_initial[i] @ v_i)
    return h_k


def _two_way_range_bias_prior_and_scale(bias_cfg: dict) -> tuple[list[float], list[float]]:
    raise ValueError("two_way_range estimation does not support bias solve-for states.")


def _two_way_range_weight_diagonal(obs_data: np.ndarray, pass_geo: PassGeometry) -> np.ndarray:
    sigma = measurement_sigma_vector(obs_data, pass_geo, "two_way_range")
    return 1.0 / sigma**2


def _two_way_range_residual_from_h(obs_data: np.ndarray, h_meas: np.ndarray) -> np.ndarray:
    return np.asarray(obs_data[:, 1], dtype=float) - np.asarray(h_meas, dtype=float).reshape(-1)


#: F2 WP2.3 slice 1: the two-way range bias mode of estimate_two_way_range_bls_lm.
TWO_WAY_RANGE_STATION_BIAS_MODE = "station_range"
#: F2 WP2.3 slice 3: one range bias per tracking pass.
TWO_WAY_RANGE_PASS_BIAS_MODE = "pass_range"
#: F2 WP2.3 slice 4: per station a range bias and a receive time-tag offset (barycentric passes only).
TWO_WAY_RANGE_TIME_TAG_BIAS_MODE = "station_time_tag"
TWO_WAY_RANGE_BIAS_MODES = (TWO_WAY_RANGE_STATION_BIAS_MODE, TWO_WAY_RANGE_PASS_BIAS_MODE,
                            TWO_WAY_RANGE_TIME_TAG_BIAS_MODE)
#: A station's rows split into passes at time gaps above this [s] (bias_mode='pass_range').
TWO_WAY_RANGE_PASS_GAP_S = 600.0


def _bias_groups(obs_data, mode=TWO_WAY_RANGE_STATION_BIAS_MODE):
    """Row masks of the bias groups: by 1-based station id, or by (station id, 1-based pass index)."""
    sid = np.asarray(obs_data[:, 2], dtype=int)
    groups = []
    for station in np.unique(sid):
        rows = np.flatnonzero(sid == station)
        if mode != TWO_WAY_RANGE_PASS_BIAS_MODE:
            groups.append((int(station), sid == station))
            continue
        rows = rows[np.argsort(np.asarray(obs_data[rows, 0], dtype=float), kind="stable")]
        breaks = np.flatnonzero(np.diff(np.asarray(obs_data[rows, 0], dtype=float)) > TWO_WAY_RANGE_PASS_GAP_S) + 1
        for k, chunk in enumerate(np.split(rows, breaks), start=1):
            mask = np.zeros(sid.size, dtype=bool)
            mask[chunk] = True
            groups.append(((int(station), k), mask))
    return groups


def _station_bias_projection(obs_data, weight_diag, residual, design=None, mode=TWO_WAY_RANGE_STATION_BIAS_MODE,
                             columns=None):
    """Variable projection of one constant range bias per station or pass (F2 WP2.3).

    The bias enters the range linearly with a constant design column, so its
    weighted least-squares value for a given state is the weighted group mean
    of the residual; removing that mean from the residual and from the design
    rows is the exact Golub-Pereyra reduction.  With ``columns`` (slice 4, the
    time-tag column per row) each group has the two columns [1, g] and the
    reduction is the weighted projection off their span.  Returns the reduced
    residual, the reduced design (or None) and the bias by group key (see
    _bias_groups): a float, or (range bias, time-tag offset) with ``columns``."""
    r = np.array(residual, dtype=float).reshape(-1)
    h = None if design is None else np.array(design, dtype=float)
    biases = {}
    for key, rows in _bias_groups(obs_data, mode):
        w = np.asarray(weight_diag, dtype=float)[rows]
        if columns is None:
            b = float(w @ r[rows] / w.sum())
            biases[key] = b
            r[rows] -= b
            if h is not None:
                h[rows] -= (w @ h[rows]) / w.sum()
            continue
        basis = np.column_stack([np.ones(int(rows.sum())), np.asarray(columns, dtype=float)[rows]])
        normal = basis.T @ (w[:, None] * basis)
        coef = np.linalg.solve(normal, basis.T @ (w * r[rows]))
        biases[key] = (float(coef[0]), float(coef[1]))
        r[rows] -= basis @ coef
        if h is not None:
            h[rows] -= basis @ np.linalg.solve(normal, basis.T @ (w[:, None] * h[rows]))
    return r, h, biases


def _validate_two_way_range_station_bias(obs_data, solve_for_k_srp, robust_outlier_rejection,
                                         mode=TWO_WAY_RANGE_STATION_BIAS_MODE, pass_geo=None) -> None:
    if mode == TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
        if getattr(pass_geo, "measurement_model_profile", None) != _TWO_WAY_SSB_PROFILE:
            raise ValueError(f"bias_mode={mode!r} needs measurement_model_profile={_TWO_WAY_SSB_PROFILE!r} "
                             "(the time-tag column is the barycentric clock partial).")
        sid, counts = np.unique(np.asarray(obs_data[:, 2], dtype=int), return_counts=True)
        if np.any(counts < 3):
            raise ValueError(f"bias_mode={mode!r} needs at least three rows per station; got counts "
                             f"{dict(zip(sid, counts))}.")
    if solve_for_k_srp:
        raise ValueError(f"bias_mode={mode!r} cannot be combined with solve_for_k_srp (F2 WP2.3).")
    if robust_outlier_rejection:
        raise ValueError(f"bias_mode={mode!r} does not support robust_outlier_rejection (F2 WP2.3).")
    counts = {key: int(rows.sum()) for key, rows in _bias_groups(obs_data, mode)}
    if min(counts.values()) < 2:
        unit = "station" if mode == TWO_WAY_RANGE_STATION_BIAS_MODE else "pass"
        raise ValueError(f"bias_mode={mode!r} needs at least two rows per {unit}; got counts {counts}.")


def _validate_two_way_range_solve_for(x_nominal: np.ndarray, bias_mode: str | None) -> None:
    if bias_mode is not None:
        raise ValueError(
            "two_way_range estimation does not support bias_mode in M3; got "
            f"{bias_mode!r}."
        )
    if x_nominal.size != 6:
        raise ValueError(
            "two_way_range estimation solves for the 6-element dynamic state only; "
            f"got a {x_nominal.size}-element solve-for vector."
        )


def _posterior_dynamics_kwargs(
    srp, harmonic_kwargs: dict | None, propagation_kwargs: dict | None = None,
) -> dict:
    """Phase 17-HARDEN-D25.  The solve's dynamics contract for a posterior pass.

    Mirrors the estimators' own augmented-pass kwargs: ``srp`` only when given,
    and a harmonic field always with ``harmonic_stm_opt_in=True`` (the matched
    analytic Pines gradient), exactly as the solve iterations pass it.  Empty
    when neither is active, so the default call is unchanged.

    Phase D2: ``propagation_kwargs`` is the solve's ``PropagationProfile``
    (method, shadow events); omitted, nothing is added.
    """
    out = {}
    if srp is not None:
        out["srp"] = srp
    if harmonic_kwargs:
        out.update(harmonic_kwargs)
        out["harmonic_stm_opt_in"] = True
    if propagation_kwargs:
        out.update(propagation_kwargs)
    return out


def _two_way_range_posterior_information(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    prior_inv: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    j2_moon: float,
    *,
    srp=None,
    harmonic_kwargs: dict | None = None,
    propagation_kwargs: dict | None = None,
    return_design: bool = False,
) -> np.ndarray:
    """(6,6) posterior information at the converged state.

    Phase 17-HARDEN-D25: ``srp`` and ``harmonic_kwargs`` carry the SAME
    dynamics contract the solve iterated with (fixed SRP; lunar harmonic field
    with its matched analytic STM).  Before D25 this pass silently dropped
    both, so with either opt-in active the covariance was linearised on a
    different force model from the one that produced the estimate.  Omitted
    (the default), the propagation call is exactly the historical one.
    """
    x_aug0 = np.concatenate([x_dyn, _IDENTITY_6_COL])
    x_aug_hist = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon_m3_s2,
        mu_earth_m3_s2,
        mu_sun_m3_s2,
        get_earth_pos,
        get_sun_pos,
        rtol=rtol,
        atol=atol,
        j2_moon=j2_moon,
        **_posterior_dynamics_kwargs(srp, harmonic_kwargs, propagation_kwargs),
    )
    _, h_initial = _two_way_nominal_and_jacobian(obs_data, pass_geo, x_aug_hist)
    information = _symmetrize(h_initial.T @ (w_diag[:, None] * h_initial) + prior_inv)
    # WP4.3: the design lets the caller take the covariance by QR (no eigenvalue clip).
    return (information, h_initial) if return_design else information


def _two_way_range_posterior_information_with_k(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    k_srp: float,
    srp,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    prior_inv: np.ndarray,
    w_diag: np.ndarray,
    rtol: float,
    atol: float,
    j2_moon: float,
    *,
    harmonic_kwargs: dict | None = None,
) -> np.ndarray:
    """Phase 17-R.  (7,7) posterior information at the converged (x0, K)."""
    h_full = _two_way_range_posterior_design_with_k(
        t_pass_s, obs_data, x_dyn, k_srp, srp, pass_geo,
        mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
        get_earth_pos, get_sun_pos, rtol, atol, j2_moon,
        harmonic_kwargs=harmonic_kwargs,
    )
    return _symmetrize(h_full.T @ (w_diag[:, None] * h_full) + prior_inv)


def _two_way_range_posterior_design_with_k(
    t_pass_s: np.ndarray,
    obs_data: np.ndarray,
    x_dyn: np.ndarray,
    k_srp: float,
    srp,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    rtol: float,
    atol: float,
    j2_moon: float,
    *,
    harmonic_kwargs: dict | None = None,
    propagation_kwargs: dict | None = None,
) -> np.ndarray:
    """Phase 17-R1COV.  The (M,7) augmented design matrix at the solution.

    Split out of ``_two_way_range_posterior_information_with_k`` so the
    square-root covariance path can reach the design rows WITHOUT a second
    trajectory propagation, and without the information matrix ever being
    formed on its behalf.  The arithmetic of the information matrix is
    unchanged by the split, so ``posterior_information`` stays bitwise
    identical to Phase 17-R.

    Phase 17-HARDEN-D25: ``harmonic_kwargs`` is the solve's lunar harmonic
    field.  Without it the design was linearised on central/J2 gravity while
    the estimate came from the harmonic solve: measured sigma_K +9 %, sigma_z
    +3 % (KP2 CANON k0, GL1800F); with it, an independent rebuild agrees.
    """
    x_aug_hist = propagate_state_with_k_sensitivity(
        t_pass_s, x_dyn, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
        get_earth_pos, get_sun_pos, srp=replace(srp, k_srp_m2_per_kg=k_srp),
        rtol=rtol, atol=atol, j2_moon=j2_moon,
        **_posterior_dynamics_kwargs(None, harmonic_kwargs, propagation_kwargs),
    )
    _, h_x0 = _two_way_nominal_and_jacobian(obs_data, pass_geo, x_aug_hist)
    h_k = _two_way_range_k_srp_column(obs_data, x_aug_hist, h_x0)
    return np.hstack([h_x0, h_k[:, None]])


def estimate_two_way_range_bls_lm(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 80,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    lambda0: float = 1e-2,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    robust_outlier_rejection: bool = False,
    outlier_sigma: float = 3.0,
    max_outlier_fraction: float = 0.30,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    harmonic_model=None,
    harmonic_epoch_et0: float | None = None,
    srp=None,
    solve_for_k_srp: bool = False,
    k_srp_initial: float | None = None,
    k_srp_prior_sigma: float | None = None,
    k_srp_scale: float = 1e-2,
    acceptance_rescore_tolerance_factor: float | None = 1e-2,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Two-way range batch least-squares with LM damping.

    Phase D2 (``propagation_profile``, opt-in).  A
    ``dynamics.PropagationProfile`` makes every propagation in the solve
    (nominal/Jacobian, K sensitivity, candidate, rescore, posterior) use its
    method and shadow-event setting, and runs every iteration at the caller's
    rtol/atol: the early-iteration loosening is off, so no Converged or J-Stab
    can be declared on a loosened linearisation (D1 F4: "Converged" 13 m from
    the truth at iteration 25 of 80, on an rtol 1e-8 Jacobian).  ``None``
    keeps the historical behaviour bit for bit.

    Phase 17-HARDEN-D30 (``acceptance_rescore_tolerance_factor``).  A trial
    step that the caller-tolerance score rejects is rescored, together with
    the incumbent, at ``rtol``/``atol`` times this factor before lambda is
    raised, and accepted if the tighter score prefers it.  Every step the
    historical rule accepts is accepted identically; ``None`` restores the
    historical rule exactly.

    Lunar spherical harmonics (default-off, opt-in): pass ``harmonic_model``
    plus ``harmonic_epoch_et0`` (the SPICE ET at ``t = 0``) to run the estimator
    on a real GRAIL field evaluated in the exact-epoch ``MOON_PA_DE440`` frame.
    Both the nominal 42-state propagation AND the LM candidate propagation
    receive the SAME model, and the augmented pass sets
    ``harmonic_stm_opt_in=True`` so the variational equations use the MATCHED
    analytic Pines gradient rather than a lower-order one. Leaving the model
    ``None`` keeps the historical central/J2 behaviour bit-for-bit.

    Phase 17-R (opt-in K_SRP solve-for).  Three independent switches (s13):

    - ``srp=None`` (default): SRP off, identical to every prior phase.
    - ``srp=SRPOptions(...)``, ``solve_for_k_srp=False``: SRP on with a FIXED
      coefficient; the estimator still solves the 6-state orbit only.
    - ``srp=SRPOptions(...)``, ``solve_for_k_srp=True``: K_SRP becomes a 7th
      solve-for scalar.  ``x_nominal0`` stays a 6-vector always; K is tracked
      alongside it and returned in ``stats.k_srp_estimate`` /
      ``stats.posterior_covariance`` (7x7), never concatenated into the
      returned state.  This keeps ``x_best`` a 6-vector in every mode, so
      existing callers are structurally unaffected.

    ``k_srp_initial`` sets the solve's starting K (distinct from
    ``srp.k_srp_m2_per_kg``, which stays the FIXED value when
    ``solve_for_k_srp=False``); if omitted, the solve starts from
    ``srp.k_srp_m2_per_kg``.  ``k_srp_prior_sigma`` is an explicit
    QUALIFICATION_PRIOR sigma on K -- omit it for a data-only solve (s23).
    ``k_srp_scale`` is a NUMERICAL scale factor only (s19/s20); it carries no
    prior information and must not change the physical estimate.

    Production SRP rejects negative K (fail-closed).  A trial LM step whose
    candidate K would go negative is REJECTED without evaluating the
    observable -- not clipped to zero, which would bias the estimate low (s18)
    -- via the same damping-increase path already used for a rejected step.
    """
    _harm = (
        {} if harmonic_model is None
        else {"harmonic_model": harmonic_model,
              "harmonic_epoch_et0": harmonic_epoch_et0}
    )
    _prop = {} if propagation_profile is None else propagation_profile.propagator_kwargs()
    if lunar_tide is not None:   # F3 WP3.2 S1: every propagation and posterior carries it
        from .lunar_tide import require_lunar_tide_options
        _prop = {**_prop, "lunar_tide": require_lunar_tide_options(lunar_tide)}
    if lunar_radiation is not None:   # F3 WP3.2 S2: carried exactly like the tide
        from .lunar_radiation import require_lunar_radiation_options
        _prop = {**_prop, "lunar_radiation": require_lunar_radiation_options(lunar_radiation)}
    if earth_shadow is not None:      # F3 WP3.2 S3: carried exactly like the tide and the LRP
        from .earth_shadow import require_earth_shadow_options
        _prop = {**_prop, "earth_shadow": require_earth_shadow_options(earth_shadow)}
    if srp_light_time is not None:    # F3 WP3.2 S4: carried exactly like the Earth shadow
        from .srp_light_time import require_srp_light_time_options
        _prop = {**_prop, "srp_light_time": require_srp_light_time_options(srp_light_time)}
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()
    station_bias = bias_mode in TWO_WAY_RANGE_BIAS_MODES
    _validate_two_way_range_solve_for(x_nominal, None if station_bias else bias_mode)
    if station_bias:
        _validate_two_way_range_station_bias(obs_data, solve_for_k_srp, robust_outlier_rejection, bias_mode,
                                             pass_geo=pass_geo)

    if solve_for_k_srp:
        if srp is None or not srp.enabled:
            raise ValueError(
                "solve_for_k_srp=True requires an active srp=SRPOptions(...). "
                "SRP-enabled and K-solve-for-enabled are independent switches "
                "(Phase 17-R s13); solving for K without an active SRP force "
                "has no meaning."
            )
        k_current = (float(k_srp_initial) if k_srp_initial is not None
                     else float(srp.k_srp_m2_per_kg))
        if k_current < 0.0:
            raise ValueError(f"k_srp_initial/srp.k_srp_m2_per_kg must be non-negative; got {k_current}.")
        if k_srp_prior_sigma is not None and not (
            math.isfinite(k_srp_prior_sigma) and k_srp_prior_sigma > 0.0
        ):
            raise ValueError("k_srp_prior_sigma must be a finite positive number.")
        if not (math.isfinite(k_srp_scale) and k_srp_scale > 0.0):
            raise ValueError("k_srp_scale must be a finite positive number.")
    else:
        if k_srp_initial is not None or k_srp_prior_sigma is not None:
            raise ValueError(
                "k_srp_initial/k_srp_prior_sigma require solve_for_k_srp=True."
            )
        k_current = None

    nx = 6
    na = 7 if solve_for_k_srp else 6
    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    k_prior_active = solve_for_k_srp and k_srp_prior_sigma is not None
    prior_active = has_explicit_prior or k_prior_active
    x_prior = x_nominal.copy()
    k_prior_mean = k_current  # the solve's own starting point IS the prior mean
    prior_inv6, _, scale6, _, _ = _prior_information_and_scale(
        nx,
        _TWO_WAY_RANGE_NO_BIAS_CFG,
        _two_way_range_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    if solve_for_k_srp:
        prior_inv = np.zeros((7, 7), dtype=float)
        prior_inv[:6, :6] = prior_inv6
        if k_prior_active:
            prior_inv[6, 6] = 1.0 / float(k_srp_prior_sigma) ** 2
        prior_inv = _symmetrize(prior_inv)
        scale = np.diag(list(np.diag(scale6)) + [float(k_srp_scale)])
    else:
        prior_inv, scale = prior_inv6, scale6
    prior_inv_scaled = scale.T @ prior_inv @ scale
    w_diag = _two_way_range_weight_diagonal(obs_data, pass_geo)
    w_curr_diag = w_diag.copy()

    def _bias_reduced(residual_vec, design=None):
        """F2 WP2.3: station biases eliminated by variable projection (identity without bias_mode)."""
        if not station_bias:
            return residual_vec, design
        reduced, reduced_design, _b = _station_bias_projection(obs_data, w_diag, residual_vec, design, bias_mode,
                                                               columns=_time_tag_columns())
        return reduced, reduced_design

    _tag_cache = []

    def _refresh_time_tag_columns(state_history):
        """F2 WP2.3 slice 4: re-evaluate the time-tag column at each linearisation point (variable projection)."""
        if bias_mode == TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            from .relativistic_light_time import two_way_range_clock_columns_ssb
            _tag_cache[:] = [two_way_range_clock_columns_ssb(np.asarray(state_history)[:, :6], obs_data, pass_geo)]

    def _time_tag_columns():
        """F2 WP2.3 slice 4: the time-tag column at the latest linearisation point (first call: the a-priori
        state); None without bias_mode='station_time_tag'."""
        if bias_mode != TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            return None
        if not _tag_cache:
            from .relativistic_light_time import two_way_range_clock_columns_ssb
            hist0 = propagate_state(
                t_pass_s, x_nominal, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, rtol=rtol, atol=atol, j2_moon=j2_moon,
                srp=_active_srp(k_current), **_harm, **_prop,
            )
            _tag_cache.append(two_way_range_clock_columns_ssb(hist0, obs_data, pass_geo))
        return _tag_cache[0]

    x_best = x_nominal.copy()
    k_best = k_current
    best_cost = np.inf
    stop_reason = "MaxIter"
    termination_detail = "MAX_ITER"
    lambda_damping = float(lambda0)
    pending_convergence = None
    caller_tolerance = False
    last_step = np.zeros(na)
    last_condition_number = float("nan")
    last_rank = 0
    max_rejected_components = 0
    min_active_weight_fraction = 1.0
    negative_k_rejections = 0
    bound_active_steps = 0
    gn_decrement = float("nan")
    rescore_accepts = 0
    tight_incumbent = (None, float("nan"))  # (state key, tight cost)
    if acceptance_rescore_tolerance_factor is not None and not (
        math.isfinite(acceptance_rescore_tolerance_factor)
        and 0.0 < acceptance_rescore_tolerance_factor < 1.0
    ):
        raise ValueError("acceptance_rescore_tolerance_factor must be None or in (0, 1).")
    # Phase 17-HARDEN-BLS1: the K solve-for path solves the (unchanged) damped
    # LM system by equilibrated QR; the six-state path keeps _lm_step bit-for-bit.
    _step_fn = _lm_step_square_root if solve_for_k_srp else _lm_step

    def _active_srp(k_state):
        if srp is None:
            return None
        if not srp.enabled:
            return srp
        return replace(srp, k_srp_m2_per_kg=k_state if k_state is not None else srp.k_srp_m2_per_kg)

    def _acceptance_residual(x_state, k_state=None, tol_factor=1.0):
        """Residual used ONLY for the LM accept/reject comparison.

        PHASE 6.2 repair.  Previously the current state was scored from the
        42-state augmented propagation while the candidate was scored from a
        plain 6-state propagation.  Both carried the same nominal rtol label,
        but the augmented integrator also error-controls the 36 STM components
        and so takes a far smaller step sequence: measured 0.049-0.449 m
        trajectory error against 1.06-6.75 m for the 6-state path at the same
        label.  Near the solution, where residuals are small, that made a
        candidate look up to 1900x worse than the incumbent regardless of the
        step, so every candidate was rejected, lambda escalated to the 1e12
        guard, and the solve stopped with a "Singular" label despite a
        well-conditioned system.

        Both states now go through this one path at the CALLER'S requested
        tolerance, so the comparison is like-for-like.  The augmented pass keeps
        its own adaptive tolerance for the Jacobian, which does not need this
        accuracy.  Consequence: identical states produce identical costs.

        Phase 17-HARDEN-D30: ``tol_factor`` < 1 gives the tighter rescore.
        """
        if tol_factor == 1.0:
            tol_kw = dict(rtol=rtol, atol=atol)
        else:
            tol_kw = dict(rtol=rtol * tol_factor, atol=atol * tol_factor)
        hist = propagate_state(
            t_pass_s, x_state, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, **tol_kw, j2_moon=j2_moon,
            srp=_active_srp(k_state), **_harm, **_prop,
        )
        res, _ = _two_way_residuals(hist, obs_data, pass_geo)
        return _bias_reduced(np.asarray(res, dtype=float))[0]

    def _acceptance_cost(x_state, k_state, residual_vec, weight_diag):
        """Accept/reject scalar: the objective _lm_step actually minimises.

        PHASE 6.2 repair.  The LM normal equations carry both the
        measurement information and the prior information, so they are
        Gauss-Newton for the MAP objective

            J_MAP = 0.5 r^T W r + 0.5 (x - x_prior)^T P0^-1 (x - x_prior).

        Acceptance used to score only the measurement half, so a step the
        normal equations had proposed as a MAP descent could be rejected,
        and a step that worsened J_MAP could be accepted.  Both were
        observed in a real solve, at 0.13-0.14 m steps.

        The returned scalar is 2 * J_MAP: the measurement term keeps the
        factor of two it already carried and the prior term is given the
        same one, so only the objective changes, not its scaling.

        Phase 17-R: extended to the 7-parameter [x0, K] state.  When K carries
        no explicit prior, prior_inv's K row/column is exactly zero, so this
        reduces algebraically to the original 6-state formula -- no
        special-casing, and default invariance follows from that identity
        rather than from a separate code path.
        """
        cost = float(np.dot(weight_diag * residual_vec, residual_vec))
        if prior_active:
            delta = np.asarray(x_state, dtype=float) - x_prior
            if solve_for_k_srp:
                delta = np.concatenate([delta, [k_state - k_prior_mean]])
            cost += float(delta @ prior_inv @ delta)
        return cost

    for iteration in range(1, max_iter + 1):
        _atol_r, _atol_a = rtol, atol  # F4 WP4.2-R: BLS-LM scores every iteration at the caller's tolerance
        if solve_for_k_srp:
            # Phase 17-HARDEN-BLS1: no early-iteration loosening on this path.
            # The Gauss-Newton fixed point is H^T W r = 0 with the H actually
            # used, so a Jacobian integrated at rtol 1e-8 does not merely slow
            # convergence: its error along the weak state/K direction is
            # amplified ~1/s_min (~5e3 here), so near the optimum the steps
            # stop being descent directions for the scored cost.  Measured on
            # the KP2 cross-check (simplified dynamics): with the loosened
            # Jacobian every step from chi2 1423 was rejected up to the damping
            # guard; at the caller's tolerance the solve reaches the optimum
            # (chi2 902.44, Gauss-Newton remainder 0.02).
            _atol_r, _atol_a = rtol, atol
            x_aug_hist = propagate_state_with_k_sensitivity(
                t_pass_s, x_nominal, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, srp=replace(srp, k_srp_m2_per_kg=k_current),
                rtol=_atol_r, atol=_atol_a, j2_moon=j2_moon,
                **({} if not _harm else {**_harm, "harmonic_stm_opt_in": True}), **_prop,
            )
            h_nom, h_x0 = _two_way_nominal_and_jacobian(obs_data, pass_geo, x_aug_hist)
            h_k = _two_way_range_k_srp_column(obs_data, x_aug_hist, h_x0)
            h_initial = np.hstack([h_x0, h_k[:, None]])
        else:
            x_aug0 = np.concatenate([x_nominal, _IDENTITY_6_COL])
            x_aug_hist = propagate_augmented_state(
                t_pass_s,
                x_aug0,
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                rtol=_atol_r,
                atol=_atol_a,
                j2_moon=j2_moon,
                srp=srp,
                **({} if not _harm else {**_harm, "harmonic_stm_opt_in": True}), **_prop,
            )
            h_nom, h_initial = _two_way_nominal_and_jacobian(
                obs_data, pass_geo, x_aug_hist
            )
        residual = _two_way_range_residual_from_h(obs_data, h_nom)
        _refresh_time_tag_columns(x_aug_hist)
        residual, h_initial = _bias_reduced(residual, h_initial)
        w_curr_diag, rejected, active_fraction = _robust_weight_diagonal(
            w_diag,
            residual,
            iteration,
            enabled=robust_outlier_rejection,
            outlier_sigma=outlier_sigma,
            max_outlier_fraction=max_outlier_fraction,
        )
        max_rejected_components = max(max_rejected_components, rejected)
        min_active_weight_fraction = min(min_active_weight_fraction, active_fraction)
        _acc_residual = _acceptance_residual(x_nominal, k_current)
        current_cost = _acceptance_cost(x_nominal, k_current, _acc_residual, w_curr_diag)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()
            k_best = k_current

        x_prior_full = (np.concatenate([x_prior, [k_prior_mean]]) if solve_for_k_srp
                        else x_prior)
        x_current_full = (np.concatenate([x_nominal, [k_current]]) if solve_for_k_srp
                          else x_nominal)
        prior_rhs_scaled = (scale.T @ prior_inv @ (x_prior_full - x_current_full)
                            if prior_active else np.zeros(na))
        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_curr_diag, scale, prior_inv_scaled if prior_active else None, prior_rhs_scaled)
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        step, last_condition_number, last_rank, singular = _step_fn(
            h_initial, residual, w_curr_diag, scale, prior_inv_scaled,
            prior_rhs_scaled, lambda_damping,
        )
        if singular and solve_for_k_srp:
            # K's information content is routinely ~1e13-1e16x smaller than
            # the orbital state's in atwa units (range is extremely sensitive
            # to position, only weakly and indirectly to K), so lambda0's
            # damping can leave the matrix singular on the very FIRST attempt,
            # before the escalation loop below ever gets a chance to run (a
            # "singular" result breaks immediately, unlike a rejected step).
            # LM damping resolves any conditioning for a large enough lambda
            # whenever the diagonal is nonzero (diagonally-dominant limit), so
            # retry with escalating lambda before concluding genuine failure.
            # The na=6 path above is untouched: this retry is unreachable
            # there, so default behaviour keeps its original single-attempt
            # semantics exactly.
            retry_lambda = lambda_damping
            while singular and retry_lambda <= 1e12:
                retry_lambda *= 10.0
                step, last_condition_number, last_rank, singular = _step_fn(
                    h_initial, residual, w_curr_diag, scale, prior_inv_scaled,
                    prior_rhs_scaled, retry_lambda,
                )
            if not singular:
                lambda_damping = retry_lambda
        if singular:
            stop_reason = "Singular"
            termination_detail = "MATRIX_SINGULAR"
            break

        step = _limit_step(step, pos_limit_m=20000.0)
        last_step = step

        x_candidate = x_nominal + step[:6]
        if solve_for_k_srp:
            k_candidate = k_current + step[6]
            if k_candidate < 0.0:
                # s18: domain-infeasible trial point. It is never evaluated
                # (SRPOptions would raise on a negative K) and K is never
                # clipped toward zero, which would bias the estimate low.
                negative_k_rejections += 1
                # Phase 17-HARDEN-BLS1: the bound K >= 0 is ACTIVE for this
                # trial, so take the damped step in the feasible face instead
                # -- the same normal equations with K held at its current
                # value (the standard active-set treatment of a simple bound).
                # Previously the WHOLE step was discarded and lambda raised:
                # from a ~100 m a-priori orbit the coupled step aliases state
                # error into the weak K direction and points K negative on
                # every iteration, so the orbit correction was thrown away with
                # it, lambda ratcheted to the 1e12 guard, and the solve stalled
                # at 184 m RMS (cost 1400x the truth's) while K was walked to
                # ~0 by the accepted steps.  K is re-freed on the next
                # iteration, so this only ever changes WHICH feasible step is
                # tried, never the objective or the constraint.
                prior_rhs_x = prior_rhs_scaled[:nx]
                step_x, _cn, _rk, singular_x = _step_fn(
                    h_initial[:, :nx], residual, w_curr_diag, scale[:nx, :nx],
                    prior_inv_scaled[:nx, :nx], prior_rhs_x, lambda_damping,
                )
                if singular_x:
                    x_nominal = x_best.copy()
                    k_current = k_best
                    lambda_damping *= 10.0
                    if lambda_damping > 1e12:
                        stop_reason = "DampingLimit"
                        termination_detail = "LAMBDA_HARD_LIMIT_NEGATIVE_K"
                        break
                    continue
                bound_active_steps += 1
                step = np.concatenate([_limit_step(step_x, pos_limit_m=20000.0), [0.0]])
                last_step = step
                x_candidate = x_nominal + step[:6]
                k_candidate = k_current
        else:
            k_candidate = None
        residual_candidate = _acceptance_residual(x_candidate, k_candidate)
        candidate_cost = _acceptance_cost(x_candidate, k_candidate, residual_candidate, w_curr_diag)

        accepted = candidate_cost < current_cost
        cost_before, cost_after = current_cost, candidate_cost
        if not accepted and acceptance_rescore_tolerance_factor is not None and (
            _predicted_decrease(h_initial, residual, w_curr_diag, step, x_current_full - x_prior_full,
                                prior_inv if prior_active else None)
            >= STATIONARITY_DECREMENT_TOL ** 2
        ):
            # Phase 17-HARDEN-D30: at the caller's tolerance the scored cost
            # carries integration noise (~5 chi2 at rtol 1e-11 on the KP2
            # cross-check) that hides damped steps whose true gain is smaller,
            # so lambda escalated and the solve stalled away from the
            # minimiser.  Before raising lambda, rescore both points tighter;
            # a historical acceptance never reaches this branch.  Steps whose
            # predicted gain is below 0.01 chi2 (a 0.1 sigma move, D27's
            # certification level) are not rescored: there the tight score
            # only chases the tight integrator's own noise.
            f = acceptance_rescore_tolerance_factor
            key = (x_nominal.tobytes(), k_current, w_curr_diag.tobytes())
            if tight_incumbent[0] != key:
                tight_incumbent = (key, _acceptance_cost(
                    x_nominal, k_current, _acceptance_residual(x_nominal, k_current, f), w_curr_diag))
            tight_candidate = _acceptance_cost(
                x_candidate, k_candidate, _acceptance_residual(x_candidate, k_candidate, f), w_curr_diag)
            if tight_candidate < tight_incumbent[1]:
                accepted = True
                rescore_accepts += 1
                cost_before, cost_after = tight_incumbent[1], tight_candidate

        if accepted:
            relative_improvement = abs(cost_before - cost_after) / max(cost_before, np.finfo(float).eps)
            x_nominal = x_candidate
            if solve_for_k_srp:
                k_current = k_candidate
            x_best = x_nominal.copy()
            k_best = k_current
            best_cost = candidate_cost
            lambda_damping = max(lambda_damping / 5.0, 1e-12)

            min_cost_stability_iteration = 3 if robust_outlier_rejection else 1
            cost_stable = relative_improvement < tol_cost_stability and iteration >= min_cost_stability_iteration
            if cost_stable or np.linalg.norm(step) < tol_step_norm:
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if cost_stable else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            k_current = k_best
            lambda_damping *= 10.0
            if lambda_damping > 1e12:
                # PHASE 6.2: damping exhaustion, NOT a singular linear solve.
                # _lm_step reported no singularity to reach here; the LM step
                # simply stopped being accepted.  The 1e12 limit is unchanged.
                # Phase 17-HARDEN-D27: whether it stopped AT a minimiser is
                # decided by the decrement of the scored objective, linearised
                # at the caller's tolerance (the K path already is).
                if (_atol_r, _atol_a) != (rtol, atol):
                    x_aug_hist = propagate_augmented_state(
                        t_pass_s, np.concatenate([x_best, _IDENTITY_6_COL]),
                        mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                        get_earth_pos, get_sun_pos, rtol=rtol, atol=atol,
                        j2_moon=j2_moon, srp=srp,
                        **({} if not _harm else {**_harm, "harmonic_stm_opt_in": True}), **_prop,
                    )
                    h_nom, h_initial = _two_way_nominal_and_jacobian(
                        obs_data, pass_geo, x_aug_hist
                    )
                    residual = _two_way_range_residual_from_h(obs_data, h_nom)
                    _refresh_time_tag_columns(x_aug_hist)
                    residual, h_initial = _bias_reduced(residual, h_initial)
                stop_reason, termination_detail, gn_decrement = _damping_exhaustion_status(
                    h_initial, residual, w_curr_diag, scale,
                    prior_inv_scaled if prior_active else None, prior_rhs_scaled,
                )
                break

    if stop_reason != "Singular":
        last_condition_number, last_rank = _undamped_step_condition(
            _step_fn, h_initial, residual, w_curr_diag, scale, prior_inv_scaled, prior_rhs_scaled)
    posterior_information, posterior_covariance = (None, None)
    if return_posterior:
        # Phase 17-HARDEN-D28: the posterior carries only the objective's prior terms:
        # the explicit state prior (if supplied) and the explicit K qualification prior.
        post_prior_inv, _ = _posterior_prior_terms(prior_inv, None, has_explicit_prior)
        if solve_for_k_srp and k_prior_active and not has_explicit_prior:
            post_prior_inv[6, 6] = prior_inv[6, 6]
        if solve_for_k_srp:
            # Phase 17-R1COV.  The design matrix is read once and used for BOTH
            # the reported information matrix and the covariance.
            #
            # Phase 17-R conditioned on `scale` before the floored inverse and
            # believed that sufficed.  Phase 17-R1M showed it does not: the
            # reported sigma_K was reproduced to 1.5e-10 by the eigenvalue
            # floor alone and moved linearly with the arbitrary K bookkeeping
            # scale, i.e. it was an artifact rather than an uncertainty.  The
            # cause is that forming H^T W H squares the condition number
            # exactly, pushing a resolvable K direction past double precision.
            #
            # The covariance is therefore taken from an orthogonal
            # factorization of the design matrix, which never forms the normal
            # matrix.  posterior_information is still reported, unchanged, for
            # callers that want it -- it is only no longer INVERTED.
            posterior_design = _two_way_range_posterior_design_with_k(
                t_pass_s, obs_data, x_best, k_best, srp, pass_geo,
                mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, rtol, atol, j2_moon,
                harmonic_kwargs=_harm,     # Phase 17-HARDEN-D25: the solve's field
                propagation_kwargs=_prop,
            )
            posterior_information = _symmetrize(
                posterior_design.T @ (w_curr_diag[:, None] * posterior_design)
                + post_prior_inv
            )
            posterior_covariance, _ = _square_root_covariance_from_design(
                posterior_design, w_curr_diag, post_prior_inv, scale
            )
        else:
            posterior_information, posterior_design = _two_way_range_posterior_information(
                t_pass_s,
                obs_data,
                x_best,
                pass_geo,
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                post_prior_inv,
                w_curr_diag,
                rtol,
                atol,
                j2_moon,
                srp=srp,                   # Phase 17-HARDEN-D25: the solve's own
                harmonic_kwargs=_harm,     # dynamics contract (fixed SRP, field)
                propagation_kwargs=_prop,
                return_design=True,
            )
            if station_bias:
                # F2 WP2.3: the reduced design gives the orbit-state marginal (Schur complement).
                posterior_design = _bias_reduced(np.zeros(obs_data.shape[0]), posterior_design)[1]
                posterior_information = _symmetrize(
                    posterior_design.T @ (w_curr_diag[:, None] * posterior_design) + post_prior_inv)
            # WP4.3 (EST-06): QR of the design, as the K branch above.
            posterior_covariance, _ = _square_root_covariance_from_design(
                posterior_design, w_curr_diag, post_prior_inv, scale)

    station_biases = None
    time_tags = None
    if station_bias:
        hist_best = propagate_state(
            t_pass_s, x_best, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=rtol, atol=atol, j2_moon=j2_moon,
            srp=_active_srp(k_best), **_harm, **_prop,
        )
        raw, _ = _two_way_residuals(hist_best, obs_data, pass_geo)
        station_biases = _station_bias_projection(obs_data, w_diag, raw, mode=bias_mode,
                                                  columns=_time_tag_columns())[2]
        if bias_mode == TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            time_tags = {k: v[1] for k, v in station_biases.items()}
            station_biases = {k: v[0] for k, v in station_biases.items()}

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:6])),
        condition_number=last_condition_number,
        rank=last_rank,
        rejected_components=max_rejected_components,
        active_weight_fraction=min_active_weight_fraction,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        termination_detail=termination_detail,
        k_srp_estimate=k_best if solve_for_k_srp else None,
        k_srp_prior_status=(
            ("QUALIFICATION_PRIOR" if k_prior_active else "DATA_ONLY")
            if solve_for_k_srp else None
        ),
        k_srp_negative_step_rejections=negative_k_rejections,
        k_srp_bound_active_steps=bound_active_steps,
        gauss_newton_decrement=gn_decrement,
        acceptance_rescore_accepts=rescore_accepts,
        station_range_biases_m=station_biases,
        station_time_tag_biases_s=time_tags,
    )
    return x_best, stop_reason, stats


def estimate_two_way_range_srif(
    t_pass_s: ArrayLike,
    obs_data: ArrayLike,
    x_nominal0: ArrayLike,
    pass_geo: PassGeometry,
    mu_moon_m3_s2: float,
    mu_earth_m3_s2: float,
    mu_sun_m3_s2: float,
    get_earth_pos: Callable[[float], ArrayLike],
    get_sun_pos: Callable[[float], ArrayLike],
    *,
    max_iter: int = 40,
    tol_step_norm: float = 1e-8,
    tol_cost_stability: float = 1e-8,
    rtol: float = 1e-11,
    atol: float = 1e-12,
    j2_moon: float = 0.0,
    bias_mode: str | None = None,
    robust_outlier_rejection: bool = False,
    outlier_sigma: float = 3.0,
    max_outlier_fraction: float = 0.30,
    prior_covariance: ArrayLike | None = None,
    prior_sqrt_information: ArrayLike | None = None,
    return_posterior: bool = False,
    srp=None,
    solve_for_k_srp: bool = False,
    k_srp_initial: float | None = None,
    k_srp_prior_sigma: float | None = None,
    k_srp_scale: float = 1e-2,
    propagation_profile=None,
    lunar_tide=None,
    lunar_radiation=None,
    earth_shadow=None,
    srp_light_time=None,
) -> tuple[np.ndarray, str, EstimatorStats]:
    """Two-way range square-root information filter estimator.

    Phase D2 (``propagation_profile``, opt-in): as for
    ``estimate_two_way_range_bls_lm``, and in addition the incumbent is scored
    with the same 6-state propagation as the candidate (the BLS Phase 6.2
    rule), so a step is never judged across two propagators.  ``None`` keeps
    the historical behaviour bit for bit.

    Phase 17-R (opt-in K_SRP solve-for): same three independent switches as
    ``estimate_two_way_range_bls_lm`` (s13), and the same contract -- K is
    tracked alongside the 6-vector state, never concatenated into it.

    Unlike BLS-LM, this SRIF carries no Levenberg-Marquardt damping: a
    rejected step is simply retried at the same linearization next
    iteration. K's information content is routinely orders of magnitude
    smaller than the orbital state's (measured in the Phase 17-R campaign
    report), so an UNREGULARIZED K column here would frequently leave
    ``r_hat`` singular with no escape.  ``k_srp_prior_sigma`` is therefore
    REQUIRED (not optional) when solving for K -- exactly the s31 SRIF prior
    semantics: "sequential filtering requires an initial uncertainty."
    """
    _prop = {} if propagation_profile is None else propagation_profile.propagator_kwargs()
    if lunar_tide is not None:   # F3 WP3.2 S1: every propagation and posterior carries it
        from .lunar_tide import require_lunar_tide_options
        _prop = {**_prop, "lunar_tide": require_lunar_tide_options(lunar_tide)}
    if lunar_radiation is not None:   # F3 WP3.2 S2: carried exactly like the tide
        from .lunar_radiation import require_lunar_radiation_options
        _prop = {**_prop, "lunar_radiation": require_lunar_radiation_options(lunar_radiation)}
    if earth_shadow is not None:      # F3 WP3.2 S3: carried exactly like the tide and the LRP
        from .earth_shadow import require_earth_shadow_options
        _prop = {**_prop, "earth_shadow": require_earth_shadow_options(earth_shadow)}
    if srp_light_time is not None:    # F3 WP3.2 S4: carried exactly like the Earth shadow
        from .srp_light_time import require_srp_light_time_options
        _prop = {**_prop, "srp_light_time": require_srp_light_time_options(srp_light_time)}
    t_pass_s = np.asarray(t_pass_s, dtype=float).reshape(-1)
    obs_data = np.asarray(obs_data, dtype=float)
    x_nominal = np.asarray(x_nominal0, dtype=float).reshape(-1).copy()
    station_bias = bias_mode in TWO_WAY_RANGE_BIAS_MODES
    _validate_two_way_range_solve_for(x_nominal, None if station_bias else bias_mode)
    if station_bias:
        _validate_two_way_range_station_bias(obs_data, solve_for_k_srp, robust_outlier_rejection, bias_mode,
                                             pass_geo=pass_geo)

    if solve_for_k_srp:
        if srp is None or not srp.enabled:
            raise ValueError(
                "solve_for_k_srp=True requires an active srp=SRPOptions(...) "
                "(Phase 17-R s13)."
            )
        if k_srp_prior_sigma is None or not (
            math.isfinite(k_srp_prior_sigma) and k_srp_prior_sigma > 0.0
        ):
            raise ValueError(
                "k_srp_prior_sigma is required for SRIF K_SRP solve-for (s31): "
                "sequential filtering requires an initial uncertainty; this "
                "estimator carries no LM damping to fall back on."
            )
        k_current = (float(k_srp_initial) if k_srp_initial is not None
                     else float(srp.k_srp_m2_per_kg))
        if k_current < 0.0:
            raise ValueError(f"k_srp_initial/srp.k_srp_m2_per_kg must be non-negative; got {k_current}.")
        if not (math.isfinite(k_srp_scale) and k_srp_scale > 0.0):
            raise ValueError("k_srp_scale must be a finite positive number.")
    else:
        if k_srp_initial is not None or k_srp_prior_sigma is not None:
            raise ValueError(
                "k_srp_initial/k_srp_prior_sigma require solve_for_k_srp=True."
            )
        k_current = None

    nx = 6
    na = 7 if solve_for_k_srp else 6
    has_explicit_prior = prior_covariance is not None or prior_sqrt_information is not None
    x_prior = x_nominal.copy()
    k_prior_mean = k_current
    prior_inv6, prior_sqrt_info6, scale6, _, prior_sqrt_scaled6 = _prior_information_and_scale(
        nx,
        _TWO_WAY_RANGE_NO_BIAS_CFG,
        _two_way_range_bias_prior_and_scale,
        prior_covariance,
        prior_sqrt_information,
    )
    if solve_for_k_srp:
        prior_inv = np.zeros((7, 7), dtype=float)
        prior_inv[:6, :6] = prior_inv6
        prior_inv[6, 6] = 1.0 / float(k_srp_prior_sigma) ** 2
        prior_inv = _symmetrize(prior_inv)
        prior_sqrt_info = np.zeros((7, 7), dtype=float)
        prior_sqrt_info[:6, :6] = prior_sqrt_info6
        prior_sqrt_info[6, 6] = 1.0 / float(k_srp_prior_sigma)
        scale = np.diag(list(np.diag(scale6)) + [float(k_srp_scale)])
        r_bar = prior_sqrt_info @ scale
    else:
        prior_inv, scale = prior_inv6, scale6
        prior_sqrt_info = prior_sqrt_info6
        r_bar = prior_sqrt_scaled6
    # Phase 17-HARDEN-D29: the prior right-hand side carries only the PRIORS of the declared
    # problem.  ``r_bar`` keeps the full rows (with no explicit state prior the state block is
    # the 15 km / 5 m/s step regularizer, as in every other path - D28), but its right-hand side
    # is a pull toward x_prior only for an explicit state prior.  The K row is the required,
    # explicit K prior (s31).  Before D29 the K path multiplied the FULL prior square root here,
    # so the step regularizer silently became a Bayesian state prior in the estimate.
    prior_rhs_sqrt = prior_sqrt_info.copy()
    if solve_for_k_srp and not has_explicit_prior:
        prior_rhs_sqrt[:6, :] = 0.0

    w_diag = _two_way_range_weight_diagonal(obs_data, pass_geo)
    w_curr_diag = w_diag.copy()

    def _bias_reduced(residual_vec, design=None):
        """F2 WP2.3 slice 1b: station biases eliminated by variable projection, as in BLS-LM."""
        if not station_bias:
            return residual_vec, design
        reduced, reduced_design, _b = _station_bias_projection(obs_data, w_diag, residual_vec, design, bias_mode,
                                                               columns=_time_tag_columns())
        return reduced, reduced_design

    _tag_cache = []

    def _refresh_time_tag_columns(state_history):
        """F2 WP2.3 slice 4: re-evaluate the time-tag column at each linearisation point (variable projection)."""
        if bias_mode == TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            from .relativistic_light_time import two_way_range_clock_columns_ssb
            _tag_cache[:] = [two_way_range_clock_columns_ssb(np.asarray(state_history)[:, :6], obs_data, pass_geo)]

    def _time_tag_columns():
        """F2 WP2.3 slice 4: the time-tag column at the latest linearisation point (first call: the a-priori
        state); None without bias_mode='station_time_tag'."""
        if bias_mode != TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            return None
        if not _tag_cache:
            from .relativistic_light_time import two_way_range_clock_columns_ssb
            hist0 = propagate_state(
                t_pass_s, x_nominal, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, rtol=rtol, atol=atol, j2_moon=j2_moon,
                srp=_active_srp(k_current), **_prop,
            )
            _tag_cache.append(two_way_range_clock_columns_ssb(hist0, obs_data, pass_geo))
        return _tag_cache[0]

    x_best = x_nominal.copy()
    k_best = k_current
    best_cost = np.inf
    stop_reason = "MaxIter"
    last_step = np.zeros(na)
    last_condition_number = float("nan")
    last_rank = 0
    max_rejected_components = 0
    min_active_weight_fraction = 1.0
    negative_k_rejections = 0

    def _active_srp(k_state):
        if srp is None:
            return None
        if not srp.enabled:
            return srp
        return replace(srp, k_srp_m2_per_kg=k_state if k_state is not None else srp.k_srp_m2_per_kg)

    termination_detail = ""
    gn_decrement = float("nan")
    caller_tolerance = propagation_profile is not None   # Phase D2: the F4 guard
    pending_convergence = None
    scored_prior = has_explicit_prior or solve_for_k_srp
    x_prior_full = np.concatenate([x_prior, [k_prior_mean]]) if solve_for_k_srp else x_prior

    def _scored_cost(x_state, k_state, weights, r_tol, a_tol):
        # WP4.1: incumbent and every trial are scored on this one path (EST-01), and
        # on the objective the QR step minimises -- data plus the prior rows behind
        # z_bar -- not on the data alone (EST-02).
        x_hist_trial = propagate_state(
            t_pass_s, x_state, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=r_tol, atol=a_tol, j2_moon=j2_moon,
            srp=_active_srp(k_state), **_prop,
        )
        residual_trial, _ = _two_way_residuals(x_hist_trial, obs_data, pass_geo)
        residual_trial = _bias_reduced(np.asarray(residual_trial, dtype=float))[0]
        cost = float(np.dot(weights * residual_trial, residual_trial))
        if scored_prior:
            x_full = np.concatenate([x_state, [k_state]]) if solve_for_k_srp else x_state
            whitened = prior_rhs_sqrt @ (x_full - x_prior_full)
            cost += float(np.dot(whitened, whitened))
        return cost

    for iteration in range(1, max_iter + 1):
        _atol_r, _atol_a = (rtol, atol) if caller_tolerance else _adaptive_tol(iteration, max_iter, rtol, atol)
        if solve_for_k_srp:
            x_aug_hist = propagate_state_with_k_sensitivity(
                t_pass_s, x_nominal, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, srp=replace(srp, k_srp_m2_per_kg=k_current),
                rtol=_atol_r, atol=_atol_a, j2_moon=j2_moon, **_prop,
            )
            h_nom, h_x0 = _two_way_nominal_and_jacobian(obs_data, pass_geo, x_aug_hist)
            h_k = _two_way_range_k_srp_column(obs_data, x_aug_hist, h_x0)
            h_initial = np.hstack([h_x0, h_k[:, None]])
        else:
            x_aug0 = np.concatenate([x_nominal, _IDENTITY_6_COL])
            x_aug_hist = propagate_augmented_state(
                t_pass_s,
                x_aug0,
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                rtol=_atol_r,
                atol=_atol_a,
                j2_moon=j2_moon,
                srp=srp,
                **_prop,
            )
            h_nom, h_initial = _two_way_nominal_and_jacobian(
                obs_data, pass_geo, x_aug_hist
            )
        residual = _two_way_range_residual_from_h(obs_data, h_nom)
        _refresh_time_tag_columns(x_aug_hist)
        residual, h_initial = _bias_reduced(residual, h_initial)
        w_curr_diag, rejected, active_fraction = _robust_weight_diagonal(
            w_diag,
            residual,
            iteration,
            enabled=robust_outlier_rejection,
            outlier_sigma=outlier_sigma,
            max_outlier_fraction=max_outlier_fraction,
        )
        w_sqrt = np.sqrt(w_curr_diag)
        max_rejected_components = max(max_rejected_components, rejected)
        min_active_weight_fraction = min(min_active_weight_fraction, active_fraction)
        # Phase D2 scored the incumbent on the candidate's propagator only under a
        # propagation profile; WP4.1 does so always.
        current_cost = _scored_cost(x_nominal, k_current, w_curr_diag, _atol_r, _atol_a)

        if iteration == 1:
            best_cost = current_cost
            x_best = x_nominal.copy()
            k_best = k_current

        x_current_full = (np.concatenate([x_nominal, [k_current]]) if solve_for_k_srp
                          else x_nominal)
        # WP4.2: a nominated point is declared only if certified at the caller's tolerance.
        if pending_convergence is not None:
            certified, gn_decrement = _stationarity_certified(
                h_initial, residual, w_curr_diag, scale, *_objective_prior_terms(
                    scale, prior_rhs_sqrt if scored_prior else None, x_prior_full - x_current_full))
            if certified:
                stop_reason, termination_detail = pending_convergence
                break
            pending_convergence = None
        h_scaled = h_initial @ scale
        weighted_h = h_scaled * w_sqrt[:, None]
        weighted_r = residual * w_sqrt
        x_current_full = (np.concatenate([x_nominal, [k_current]]) if solve_for_k_srp
                          else x_nominal)
        z_bar = (prior_rhs_sqrt @ (x_prior_full - x_current_full)
                 if scored_prior else np.zeros(na))
        combined = np.vstack(
            [
                np.column_stack([r_bar, z_bar]),
                np.column_stack([weighted_h, weighted_r]),
            ]
        )
        _, r_qr = np.linalg.qr(combined, mode="reduced")
        r_hat = r_qr[:na, :na]
        z_hat = r_qr[:na, na]
        last_condition_number, last_rank = _equilibrated_condition(r_hat, normal=False)

        if not np.all(np.isfinite(r_hat)) or last_condition_number > SINGULAR_CONDITION_LIMIT:
            stop_reason = "Singular"
            break

        step_bar = np.linalg.solve(r_hat, z_hat)
        step = scale @ step_bar
        pos_step_norm = float(np.linalg.norm(step[:3]))
        if pos_step_norm > 20000.0:
            step *= 20000.0 / pos_step_norm

        if solve_for_k_srp:
            # s18: no LM damping to lean on here, so an infeasible trial K is
            # handled by backtracking ALONG THE SAME QR-computed direction
            # (halving magnitude, never flipping sign or clipping toward
            # zero) until the domain is respected -- a standard trust-region
            # safeguard, not a change to what the step means statistically.
            attempts = 0
            while k_current + step[6] < 0.0 and attempts < 40:
                step = step * 0.5
                attempts += 1
            if k_current + step[6] < 0.0:
                stop_reason = "NegativeKDomainLimit"
                break
            if attempts > 0:
                negative_k_rejections += 1
        last_step = step

        # Halving along the step keeps K >= 0: both k_current and k_current + step[6] are.
        accepted, candidate_cost, halvings = _srif_backtrack(
            lambda s: _scored_cost(x_nominal + s[:6], k_current + s[6] if solve_for_k_srp else k_current,
                                   w_curr_diag, _atol_r, _atol_a),
            step, current_cost)
        if accepted is not None:
            step = last_step = accepted
            relative_improvement = abs(current_cost - candidate_cost) / max(current_cost, np.finfo(float).eps)
            x_nominal = x_nominal + step[:6]
            if solve_for_k_srp:
                k_current = k_current + step[6]
            x_best = x_nominal.copy()
            k_best = k_current
            best_cost = candidate_cost

            # A halved step's small gain says nothing about convergence.
            if halvings == 0 and (relative_improvement < tol_cost_stability
                                  or np.linalg.norm(step) < tol_step_norm):
                # WP4.2: nominate only; certified at the caller's tolerance next iteration.
                pending_convergence = ("J-Stab", "COST_STABLE") if relative_improvement < tol_cost_stability else ("Converged", "STEP_NORM")
                caller_tolerance = True
        else:
            x_nominal = x_best.copy()
            k_current = k_best
            if not caller_tolerance:
                caller_tolerance = True
                continue
            stop_reason, termination_detail, gn_decrement = _srif_exhaustion_status(
                h_initial, residual, w_curr_diag, scale,
                prior_rhs_sqrt if scored_prior else None,
                x_prior_full - (np.concatenate([x_nominal, [k_current]]) if solve_for_k_srp else x_nominal))
            break

    posterior_information, posterior_covariance, posterior_sqrt_information = (None, None, None)
    if return_posterior:
        if solve_for_k_srp:
            # Phase 17-HARDEN-D29: the objective now carries the explicit state prior (if any) and
            # the required K prior only, so the posterior carries exactly those (as the BLS K path).
            post_prior_inv, _ = _posterior_prior_terms(prior_inv, None, has_explicit_prior)
            post_prior_inv[6, 6] = prior_inv[6, 6]
            # Phase 17-R1COV.  Same square-root covariance path as the BLS
            # branch (see its comment for the full rationale).  Unreachable for
            # solve_for_k_srp=False.
            posterior_design = _two_way_range_posterior_design_with_k(
                t_pass_s, obs_data, x_best, k_best, srp, pass_geo,
                mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
                get_earth_pos, get_sun_pos, rtol, atol, j2_moon,
                propagation_kwargs=_prop,
            )
            posterior_information = _symmetrize(
                posterior_design.T @ (w_curr_diag[:, None] * posterior_design)
                + post_prior_inv
            )
            posterior_covariance, k_sqrt_information = (
                _square_root_covariance_from_design(
                    posterior_design, w_curr_diag, post_prior_inv, scale
                )
            )
        else:
            # Phase 17-HARDEN-D28: data-only objective unless a prior was supplied.
            post_prior_inv, _ = _posterior_prior_terms(prior_inv, None, has_explicit_prior)
            posterior_information, posterior_design = _two_way_range_posterior_information(
                t_pass_s,
                obs_data,
                x_best,
                pass_geo,
                mu_moon_m3_s2,
                mu_earth_m3_s2,
                mu_sun_m3_s2,
                get_earth_pos,
                get_sun_pos,
                post_prior_inv,
                w_curr_diag,
                rtol,
                atol,
                j2_moon,
                srp=srp,                   # Phase 17-HARDEN-D25: the solve's fixed SRP
                propagation_kwargs=_prop,
                return_design=True,
            )
            if station_bias:
                # F2 WP2.3: the reduced design gives the orbit-state marginal (Schur complement).
                posterior_design = _bias_reduced(np.zeros(obs_data.shape[0]), posterior_design)[1]
                posterior_information = _symmetrize(
                    posterior_design.T @ (w_curr_diag[:, None] * posterior_design) + post_prior_inv)
            # WP4.3 (EST-06): the six-state path now takes the same design QR as the
            # K path, for the covariance and the sqrt-information alike.
            posterior_covariance, k_sqrt_information = _square_root_covariance_from_design(
                posterior_design, w_curr_diag, post_prior_inv, scale)
        # Phase 17-R1COV.  _sqrt_information_from_information applies the SAME
        # eigenvalue floor and then factors the already-floored matrix, so on
        # the K path it is a square root OF the defect (measured 90-99.6%
        # error against an exact oracle).  On that path the genuine R factor
        # from the design-matrix QR is used instead.  The six-state path is
        # untouched: shipping a qualified covariance beside a contaminated
        # sqrt-information in the same stats object would be a trap.
        posterior_sqrt_information = (
            k_sqrt_information if k_sqrt_information is not None
            else _sqrt_information_from_information(posterior_information)
        )

    station_biases = None
    time_tags = None
    if station_bias:
        hist_best = propagate_state(
            t_pass_s, x_best, mu_moon_m3_s2, mu_earth_m3_s2, mu_sun_m3_s2,
            get_earth_pos, get_sun_pos, rtol=rtol, atol=atol, j2_moon=j2_moon,
            srp=_active_srp(k_best), **_prop,
        )
        raw, _ = _two_way_residuals(hist_best, obs_data, pass_geo)
        station_biases = _station_bias_projection(obs_data, w_diag, raw, mode=bias_mode,
                                                  columns=_time_tag_columns())[2]
        if bias_mode == TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
            time_tags = {k: v[1] for k, v in station_biases.items()}
            station_biases = {k: v[0] for k, v in station_biases.items()}

    stats = EstimatorStats(
        iterations=iteration,
        final_cost=best_cost,
        position_step_norm_m=float(np.linalg.norm(last_step[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last_step[3:6])),
        condition_number=last_condition_number,
        rank=last_rank,
        rejected_components=max_rejected_components,
        active_weight_fraction=min_active_weight_fraction,
        posterior_information=posterior_information,
        posterior_covariance=posterior_covariance,
        posterior_sqrt_information=posterior_sqrt_information,
        k_srp_estimate=k_best if solve_for_k_srp else None,
        k_srp_prior_status="QUALIFICATION_PRIOR" if solve_for_k_srp else None,
        k_srp_negative_step_rejections=negative_k_rejections,
        termination_detail=termination_detail,
        gauss_newton_decrement=gn_decrement,
        station_range_biases_m=station_biases,
        station_time_tag_biases_s=time_tags,
    )
    return x_best, stop_reason, stats
