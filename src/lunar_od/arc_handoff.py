"""Arc-to-arc covariance handoff of the batch ``formal`` and ``sqrt_formal`` start modes.

The covariance of one arc, propagated to the next, becomes the prior of one maximum a
posteriori (MAP) fit whose unknowns are the orbit-frame coordinates of
:mod:`lunar_od.orbit_frame` about the propagated estimate, followed by the measurement
biases. The prior cost is then exactly quadratic; the same prior in Cartesian components
is overconfident along the weakly observed rotation of the orbit. Qualified by WP4.10-R
(``studies/phase17/reports/wp4_10r_formal_handoff.md``); built in by WP4.10-I.

The fit is Levenberg-Marquardt on a QR factor (no normal matrix, no eigenvalue floor).

Units: m, m/s, rad, s. Epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np
from numpy.typing import ArrayLike, NDArray

from lunar_od import estimators as est
from lunar_od.dynamics import propagate_augmented_state
from lunar_od.exceptions import LunarODError
from lunar_od.measurements import PassGeometry, compute_position_residuals_analytic
from lunar_od.orbit_frame import orbit_frame_state, orbit_frame_state_jacobian
from lunar_od.propagation_contract import model_options, propagator_options
from lunar_od.q_tuning import state_process_noise_covariance

__all__ = [
    "ArcHandoffError",
    "HANDOFF_MODEL",
    "HandoffArc",
    "HandoffDynamics",
    "MapFit",
    "handoff_process_noise",
    "handoff_tolerances",
    "map_fit",
    "prior_sqrt_information",
    "solve_handoff_arc",
    "state_sqrt_information",
]

FloatArray = NDArray[np.float64]
Model = Callable[[FloatArray], tuple[FloatArray, FloatArray]]

#: Name recorded in the numerical profile of a result.
HANDOFF_MODEL = "orbit_frame_map/1"
#: Process noise between arcs when the caller gives none (1 sigma): the WP4.10-R variant M2.
HANDOFF_SIGMA_POSITION_M = 0.1
HANDOFF_SIGMA_VELOCITY_MPS = 1e-5
#: Loosest integration tolerances of the handoff and its fit (WP4.10-I decision I2). At
#: rtol 1e-9 the integration error alone raised NEES/6 to 5.8 on a 50 x 300 km orbit.
HANDOFF_RTOL_MAX = 1e-11
HANDOFF_ATOL_MAX = 1e-12
#: Converged when the whole undamped correction is at most this many posterior sigmas.
STEP_TOL_SIGMA = 0.01
MAX_ITERATIONS = 40
MAX_MASK_ROUNDS = 10
LAMBDA_FIRST, LAMBDA_FACTOR = 1e-4, 10.0
#: Outlier rule of the range-rate and two-way range estimators (their default arguments).
OUTLIER_SIGMA, MAX_OUTLIER_FRACTION = 3.0, 0.30


class ArcHandoffError(LunarODError):
    """The covariance handed to an arc cannot serve as its prior."""


@dataclass(frozen=True)
class HandoffDynamics:
    """Force model and tolerances of the fit. ``mu`` is (Moon, Earth, Sun) in m^3/s^2."""

    mu: tuple[float, float, float]
    get_earth_pos: Callable[[float], ArrayLike]
    get_sun_pos: Callable[[float], ArrayLike]
    rtol: float
    atol: float
    j2_moon: float = 0.0
    srp: Any = None
    propagation_profile: Any = None

    def __post_init__(self) -> None:
        if not (0.0 < self.rtol <= HANDOFF_RTOL_MAX and 0.0 < self.atol <= HANDOFF_ATOL_MAX):
            raise ValueError("handoff tolerances must come from handoff_tolerances().")

    def augmented_history(self, t_s: FloatArray, state: FloatArray) -> FloatArray:
        """State and column-major STM history (n, 42) from ``state`` at ``t_s[0]``."""
        return propagate_augmented_state(
            t_s, np.concatenate([state, np.eye(6).reshape(-1, order="F")]), *self.mu,
            self.get_earth_pos, self.get_sun_pos, rtol=self.rtol, atol=self.atol, j2_moon=self.j2_moon,
            **propagator_options(self.srp, self.propagation_profile))


@dataclass(frozen=True)
class HandoffArc:
    """Measurements of one arc and what to solve for beside the state."""

    measurement_type: str
    t_s: FloatArray
    obs_data: FloatArray
    pass_geo: PassGeometry
    bias_mode: str | None = None
    robust_outlier_rejection: bool = False


@dataclass(frozen=True)
class MapFit:
    """Solution in the fit coordinates and how the iteration ended."""

    xi: FloatArray
    rows: FloatArray = field(repr=False)          # whitened design over prior factor, at xi
    correction: FloatArray                        # undamped step of the last iteration
    cost: float
    converged: bool
    iterations: int
    rejected: int
    decrement: float
    detail: str


def handoff_tolerances(rtol: float, atol: float) -> tuple[float, float]:
    """Tolerances of the handoff: the caller's, capped at the module limits."""
    return min(float(rtol), HANDOFF_RTOL_MAX), min(float(atol), HANDOFF_ATOL_MAX)


def handoff_process_noise(process_noise_covariance: ArrayLike | None) -> FloatArray:
    """Covariance added between arcs: the caller's matrix, or the qualified default for ``None``."""
    if process_noise_covariance is None:
        return state_process_noise_covariance(HANDOFF_SIGMA_POSITION_M, HANDOFF_SIGMA_VELOCITY_MPS)
    return np.asarray(process_noise_covariance, dtype=float)


def _to_state(xi: FloatArray, reference: FloatArray) -> FloatArray:
    """d(state, bias)/d(xi, bias); ``reference`` and ``xi`` include the biases."""
    out = np.eye(reference.size)
    out[:6, :6] = orbit_frame_state_jacobian(xi[:6], reference[:6])
    return out


def _upper_triangular(rows: FloatArray) -> FloatArray:
    """R of ``rows`` with a positive diagonal; columns are equilibrated for the factorisation."""
    size = np.linalg.norm(rows, axis=0)
    r = np.linalg.qr(rows / size, mode="r") * size
    return np.where(np.diag(r) < 0.0, -1.0, 1.0)[:, None] * r


def prior_sqrt_information(covariance: ArrayLike, reference: ArrayLike) -> FloatArray:
    """Upper-triangular R with ``R^T R = (T P T^T)^-1`` in the fit coordinates about ``reference``.

    P is the covariance of (state, bias) at ``reference``. The factor comes from the
    correlation matrix, so it does not depend on units and needs no floor. Raises
    :class:`ArcHandoffError` when P is not positive definite.
    """
    x = np.asarray(reference, dtype=float)
    to_xi = np.linalg.inv(_to_state(np.zeros(6), x))
    p = to_xi @ np.asarray(covariance, dtype=float) @ to_xi.T
    sigma = np.sqrt(np.clip(np.diag(p), 0.0, None))
    if not np.all(np.isfinite(sigma)) or np.any(sigma <= 0.0):
        raise ArcHandoffError("the handed-over covariance has a zero, negative or non-finite variance")
    try:
        factor = np.linalg.cholesky(0.5 * (p + p.T) / sigma[:, None] / sigma[None, :])
    except np.linalg.LinAlgError as exc:
        raise ArcHandoffError("the handed-over covariance is not positive definite") from exc
    return _upper_triangular(np.linalg.solve(factor, np.diag(1.0 / sigma)))


def state_sqrt_information(covariance: ArrayLike, reference: ArrayLike) -> FloatArray:
    """Upper-triangular R with ``R^T R = P^-1`` for the covariance P of (state, bias) at ``reference``."""
    x = np.asarray(reference, dtype=float)
    to_state = _to_state(np.zeros(6), x)
    return _upper_triangular(np.linalg.solve(to_state.T, prior_sqrt_information(covariance, x).T).T)


def _least_squares(rows: FloatArray, rhs: FloatArray, size: FloatArray) -> FloatArray:
    return np.linalg.lstsq(rows / size, rhs, rcond=None)[0] / size


def map_fit(model: Model, prior_factor: FloatArray, start: FloatArray) -> MapFit:
    """Minimise ``|e(xi)|^2 + |R xi|^2`` by Levenberg-Marquardt, from ``start``.

    ``model(xi)`` returns the whitened residual and the whitened design. A step is taken
    only when the cost falls. The fit has converged when the undamped correction is at most
    STEP_TOL_SIGMA, or when a step is rejected and that correction is already at most
    ``estimators.STATIONARITY_DECREMENT_TOL`` (HARDEN-D27): the cost noise of the
    integration then hides the rest.
    """
    r, n = prior_factor, prior_factor.shape[1]

    def linearise(xi: FloatArray) -> tuple[FloatArray, FloatArray, float]:
        e, design = model(xi)
        rhs = np.concatenate([e, -r @ xi])
        return np.vstack([design, r]), rhs, float(rhs @ rhs)

    xi, damping, rejected, detail = np.array(start, dtype=float), 0.0, 0, ""
    rows, rhs, cost = linearise(xi)
    for iteration in range(1, MAX_ITERATIONS + 1):
        size = np.linalg.norm(rows, axis=0)
        full = _least_squares(rows, rhs, size)
        decrement = float(np.linalg.norm(rows @ full))
        if decrement <= STEP_TOL_SIGMA:
            detail = "DECREMENT"
            break
        step = full if damping == 0.0 else _least_squares(
            np.vstack([rows, np.diag(np.sqrt(damping) * size)]), np.concatenate([rhs, np.zeros(n)]), size)
        trial = linearise(xi + step)
        if trial[2] < cost:
            xi, (rows, rhs, cost) = xi + step, trial
            damping = damping / LAMBDA_FACTOR if damping > LAMBDA_FIRST else 0.0
            continue
        rejected += 1
        if decrement <= est.STATIONARITY_DECREMENT_TOL:
            detail = "STATIONARY_AT_REJECTED_STEP"
            break
        damping = max(LAMBDA_FIRST, damping * LAMBDA_FACTOR)
        if damping > est.LM_LAMBDA_LIMIT:
            break
    return MapFit(xi, rows, full, cost, bool(detail), iteration, rejected, decrement, detail)


def _position_rows(arc: HandoffArc, dynamics: HandoffDynamics, x: FloatArray, bias: FloatArray):
    history = dynamics.augmented_history(arc.t_s, x)
    _, h, local = compute_position_residuals_analytic(history[:, :6], arc.obs_data, arc.pass_geo)
    cfg = est._resolve_position_bias_config(6 + bias.size, 6, len(arc.pass_geo.stations), arc.bias_mode)
    design = est._position_initial_state_jacobian(arc.obs_data, history, local, arc.pass_geo)
    residual = est._position_residual_from_h(arc.obs_data, est._apply_position_bias(h, arc.obs_data, bias, cfg))
    return residual, design, est._position_bias_jacobian(arc.obs_data, cfg)


def _range_rate_rows(arc: HandoffArc, dynamics: HandoffDynamics, x: FloatArray, bias: FloatArray):
    history = dynamics.augmented_history(arc.t_s, x)
    cfg = est._resolve_range_rate_bias_config(6 + bias.size, 6, len(arc.pass_geo.stations), arc.bias_mode)
    h, design = est._range_rate_nominal_and_initial_jacobian(
        arc.t_s, arc.obs_data, x, arc.pass_geo, *dynamics.mu, dynamics.get_earth_pos, dynamics.get_sun_pos,
        history, dynamics.rtol, dynamics.atol, **model_options(dynamics.srp, dynamics.propagation_profile))
    residual = est._range_rate_residual_from_h(
        arc.obs_data, est._apply_range_rate_bias(h, arc.obs_data, bias, cfg))
    return residual, design, est._range_rate_bias_jacobian(arc.obs_data, cfg)


def _two_way_projection(arc: HandoffArc, history: FloatArray, residual: FloatArray, design: FloatArray | None):
    """Residual and design with the per-arc range biases projected out, and those biases (F2 WP2.3)."""
    columns = None
    if arc.bias_mode == est.TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
        from lunar_od.relativistic_light_time import two_way_range_clock_columns_ssb
        columns = two_way_range_clock_columns_ssb(history[:, :6], arc.obs_data, arc.pass_geo)
    weights = est._two_way_range_weight_diagonal(arc.obs_data, arc.pass_geo)
    return est._station_bias_projection(arc.obs_data, weights, residual, design, arc.bias_mode, columns=columns)


def _two_way_range_rows(arc: HandoffArc, dynamics: HandoffDynamics, x: FloatArray, bias: FloatArray):
    history = dynamics.augmented_history(arc.t_s, x)
    h, design = est._two_way_nominal_and_jacobian(arc.obs_data, arc.pass_geo, history)
    residual = est._two_way_range_residual_from_h(arc.obs_data, h)
    if arc.bias_mode is not None:
        residual, design, _ = _two_way_projection(arc, history, residual, design)
    return residual, design, np.zeros((residual.size, 0))


_ROWS = {"position": (_position_rows, est._position_weight_diagonal),
         "range_rate": (_range_rate_rows, est._range_rate_weight_diagonal),
         "two_way_range": (_two_way_range_rows, est._two_way_range_weight_diagonal)}


def _validated(arc: HandoffArc, reference: FloatArray) -> HandoffArc:
    arc = replace(arc, t_s=np.asarray(arc.t_s, dtype=float).reshape(-1),
                  obs_data=np.asarray(arc.obs_data, dtype=float))
    if arc.measurement_type == "two_way_range":
        if reference.size != 6:
            raise ValueError("two_way_range solves for the 6-element state only.")
        if arc.bias_mode is not None:
            if arc.bias_mode not in est.TWO_WAY_RANGE_BIAS_MODES:
                raise ValueError(f"two_way_range does not support bias_mode={arc.bias_mode!r}.")
            est._validate_two_way_range_station_bias(
                arc.obs_data, False, arc.robust_outlier_rejection, arc.bias_mode, arc.pass_geo)
    return arc


def _fit_with_outlier_mask(rows: Callable, weights: FloatArray, prior_factor: FloatArray, robust: bool):
    """MAP fits with a fixed rejection mask, renewed between fits until it repeats.

    Returns the last fit with its iteration counts summed, the largest number of rejected
    components and the smallest active fraction.
    """
    xi, current, iterations, rejected = np.zeros(prior_factor.shape[1]), weights, 0, 0
    most_rejected, least_active = 0, 1.0
    for _ in range(MAX_MASK_ROUNDS if robust else 1):
        root_w = np.sqrt(current)

        def model(z: FloatArray, root_w: FloatArray = root_w) -> tuple[FloatArray, FloatArray]:
            residual, design = rows(z)
            return root_w * residual, root_w[:, None] * design

        fit = map_fit(model, prior_factor, xi)
        xi, iterations, rejected = fit.xi, iterations + fit.iterations, rejected + fit.rejected
        fit = replace(fit, iterations=iterations, rejected=rejected)
        if not robust:
            return fit, most_rejected, least_active
        # iteration=3: the estimators' rule is inactive in their first two iterations only
        renewed, count, active = est._robust_weight_diagonal(
            weights, rows(xi)[0], 3, enabled=True, outlier_sigma=OUTLIER_SIGMA,
            max_outlier_fraction=MAX_OUTLIER_FRACTION)
        if np.array_equal(renewed, current):
            return fit, most_rejected, least_active
        current, most_rejected, least_active = renewed, max(most_rejected, count), min(least_active, active)
    return replace(fit, converged=False, detail="OUTLIER_MASK_NOT_STABLE"), most_rejected, least_active


def _two_way_biases(arc: HandoffArc, dynamics: HandoffDynamics, x: FloatArray) -> dict[str, dict]:
    """The eliminated range (m) and time-tag (s) biases at the solution, as the estimators report them."""
    if arc.bias_mode is None or arc.measurement_type != "two_way_range":
        return {}
    history = dynamics.augmented_history(arc.t_s, x)
    raw = est._two_way_residuals(history[:, :6], arc.obs_data, arc.pass_geo)[0]
    biases = _two_way_projection(arc, history, raw, None)[2]
    if arc.bias_mode != est.TWO_WAY_RANGE_TIME_TAG_BIAS_MODE:
        return {"station_range_biases_m": biases}
    return {"station_range_biases_m": {k: v[0] for k, v in biases.items()},
            "station_time_tag_biases_s": {k: v[1] for k, v in biases.items()}}


def _stop_reason(fit: MapFit) -> str:
    if fit.converged:
        return "Converged"
    return "DampingLimit" if fit.iterations < MAX_ITERATIONS and not fit.detail else "MaxIter"


def solve_handoff_arc(
    arc: HandoffArc, dynamics: HandoffDynamics, reference: ArrayLike, prior_covariance: ArrayLike
) -> tuple[FloatArray, str, est.EstimatorStats]:
    """MAP estimate of (state, bias) at the first epoch of ``arc``.

    ``reference`` is the propagated estimate of the previous arc (state, then biases) and
    the mean of the prior; ``prior_covariance`` its covariance, process noise included.
    Returns what the batch estimators return. The posterior carries the prior.
    """
    x0 = np.asarray(reference, dtype=float).reshape(-1)
    arc = _validated(arc, x0)
    factor = prior_sqrt_information(prior_covariance, x0)
    row_function, weight_function = _ROWS[arc.measurement_type]

    def rows(z: FloatArray) -> tuple[FloatArray, FloatArray]:
        residual, design, bias_design = row_function(
            arc, dynamics, orbit_frame_state(z[:6], x0[:6]), x0[6:] + z[6:])
        return residual, np.hstack([design @ orbit_frame_state_jacobian(z[:6], x0[:6]), bias_design])

    fit, outliers, active = _fit_with_outlier_mask(
        rows, weight_function(arc.obs_data, arc.pass_geo), factor, arc.robust_outlier_rejection)
    x = np.concatenate([orbit_frame_state(fit.xi[:6], x0[:6]), x0[6:] + fit.xi[6:]])
    to_state = _to_state(fit.xi, x0)
    inverse = to_state @ np.linalg.inv(_upper_triangular(fit.rows))
    r = _upper_triangular(np.linalg.solve(to_state.T, fit.rows.T).T)
    condition, rank = est._equilibrated_condition(fit.rows, normal=False)
    last = to_state @ fit.correction
    return x, _stop_reason(fit), est.EstimatorStats(
        iterations=fit.iterations, final_cost=fit.cost,
        position_step_norm_m=float(np.linalg.norm(last[:3])),
        velocity_step_norm_mps=float(np.linalg.norm(last[3:6])),
        condition_number=condition, rank=rank, rejected_components=outliers, active_weight_fraction=active,
        posterior_information=r.T @ r, posterior_covariance=inverse @ inverse.T, posterior_sqrt_information=r,
        termination_detail=fit.detail, gauss_newton_decrement=fit.decrement,
        **_two_way_biases(arc, dynamics, x[:6]))
