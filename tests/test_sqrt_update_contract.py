"""Contracts of the opt-in QR covariance update (``UnscentedTransformConfig.covariance_update``, EU M7 stage 2).

* The default ``"downdate"`` path of ``square_root_ukf_update`` is bit for bit the function before the option
  (``filters.py`` identity ``2115361d...``, copied verbatim below apart from its name and the ``F.`` prefixes).
* ``"qr"`` is validated, refused by the standard-form ``ukf_update``, and every refusal of
  ``lunar_od.sqrt_update.qr_measurement_update`` raises :class:`SquareRootUpdateError` (no fallback value), also
  through the filter hook.
"""
from __future__ import annotations

from dataclasses import fields, replace

import numpy as np
import pytest
from numpy.typing import ArrayLike

import lunar_od.filters as F
from lunar_od.filters import SquareRootUKFState, UKFAdaptiveConfig, UKFState, UnscentedTransformConfig
from lunar_od.sqrt_update import SIGMA_POINT_MOMENT_TOLERANCE, SquareRootUpdateError, qr_measurement_update



# --- verbatim copy of filters.square_root_ukf_update at 2115361d (filters.py before the option) ----------


def _update_before_the_option(
    predicted_state: F.SquareRootUKFState,
    predicted_sigma_points: ArrayLike,
    wm: ArrayLike,
    wc: ArrayLike,
    measurement: ArrayLike,
    measurement_fn: F.MeasurementFunction,
    measurement_noise: ArrayLike,
    *,
    state_residual_fn: F.ResidualFunction | None = None,
    measurement_residual_fn: F.ResidualFunction | None = None,
    adaptive_config: F.UKFAdaptiveConfig | None = None,
    config: F.UnscentedTransformConfig | None = None,
) -> tuple[F.SquareRootUKFState, F.UKFUpdateDiagnostics]:
    """Run a square-root UKF measurement update."""
    cfg = config or F.UnscentedTransformConfig()
    adaptive = adaptive_config or F.UKFAdaptiveConfig()
    x_pred = np.asarray(predicted_state.x, dtype=float).reshape(-1)
    sigma_x = np.asarray(predicted_sigma_points, dtype=float)
    z_obs = np.asarray(measurement, dtype=float).reshape(-1)
    r_base = np.asarray(measurement_noise, dtype=float)
    sigma_z = np.asarray([measurement_fn(point) for point in sigma_x], dtype=float)
    z_pred = F._unscented_mean(sigma_z, np.asarray(wm, dtype=float), measurement_residual_fn)
    sqrt_s = F._unscented_sqrt_covariance(
        sigma_z,
        z_pred,
        np.asarray(wc, dtype=float),
        additive_covariance=r_base,
        residual_fn=measurement_residual_fn,
        jitter=cfg.jitter,
    )
    s_cov = F._symmetrize(sqrt_s @ sqrt_s.T)
    innovation = F._residual(z_obs, z_pred, measurement_residual_fn)
    measurement_noise_scale = 1.0
    robust_component_weights = np.ones(z_pred.size, dtype=float)
    r_effective = r_base.copy()
    nis = F.normalized_innovation_squared(innovation, s_cov)
    if adaptive.adaptive_measurement_noise and z_pred.size > 0 and nis > float(z_pred.size):
        measurement_noise_scale = min(adaptive.max_measurement_noise_scale, nis / float(z_pred.size))
        r_effective = measurement_noise_scale * r_base
        sqrt_s = F._unscented_sqrt_covariance(
            sigma_z,
            z_pred,
            np.asarray(wc, dtype=float),
            additive_covariance=r_effective,
            residual_fn=measurement_residual_fn,
            jitter=cfg.jitter,
        )
        s_cov = F._symmetrize(sqrt_s @ sqrt_s.T)
        nis = F.normalized_innovation_squared(innovation, s_cov)
    if adaptive.robust_measurement_update and z_pred.size > 0:
        r_effective, robust_component_weights = F._robust_measurement_covariance(
            innovation,
            s_cov,
            r_effective,
            adaptive,
            cfg.jitter,
        )
        sqrt_s = F._unscented_sqrt_covariance(
            sigma_z,
            z_pred,
            np.asarray(wc, dtype=float),
            additive_covariance=r_effective,
            residual_fn=measurement_residual_fn,
            jitter=cfg.jitter,
        )
        s_cov = F._symmetrize(sqrt_s @ sqrt_s.T)
        measurement_noise_scale = max(
            measurement_noise_scale,
            F._relative_covariance_scale(r_base, r_effective, cfg.jitter),
        )
        nis = F.normalized_innovation_squared(innovation, s_cov)

    cov_weights_sr = np.asarray(wc, dtype=float).reshape(-1)
    if state_residual_fn is None and measurement_residual_fn is None:
        dx_all = sigma_x - x_pred[None, :]
        dz_all = sigma_z - z_pred[None, :]
    else:
        n = sigma_x.shape[0]
        dx_all = np.array([F._residual(sigma_x[i], x_pred, state_residual_fn) for i in range(n)])
        dz_all = np.array([F._residual(sigma_z[i], z_pred, measurement_residual_fn) for i in range(n)])
    pxz = np.einsum("n,ni,nj->ij", cov_weights_sr, dx_all, dz_all)

    accepted_components = F._component_gate_mask(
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
        diagnostics = F.UKFUpdateDiagnostics(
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
    update_root = gain_active @ F._cholesky_psd(s_active, cfg.jitter)
    sqrt_upd = predicted_state.sqrt_p.copy()
    try:
        for col in range(update_root.shape[1]):
            sqrt_upd = F._cholupdate_lower(sqrt_upd, update_root[:, col], sign=-1)
    except np.linalg.LinAlgError:
        F._LOGGER.warning("SR-UKF measurement-update downdate failed; covariance re-factored "
                        "from P - K S K^T with the relative eigenvalue floor.")
        p_upd = predicted_state.p - gain_active @ s_active @ gain_active.T
        sqrt_upd = F._cholesky_psd(F._ensure_psd(p_upd, cfg.jitter), cfg.jitter)
    diagnostics = F.UKFUpdateDiagnostics(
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
    return F.SquareRootUKFState(x_upd, sqrt_upd), diagnostics


STATION_M = np.array([3.0e8, 2.0e8, 1.0e7])
LUNAR_STATE = np.array([1.2e6, -1.1e6, 0.9e6, 900.0, 1000.0, -400.0])


def _range_rate_angle(x):
    """Range [m], range rate [m/s] and an azimuth-like angle [rad] (wrapped residual) of a far station."""
    d = x[:3] - STATION_M
    rho = np.linalg.norm(d)
    return np.array([rho, d @ x[3:6] / rho, np.arctan2(d[1], d[0])])


def _angle_residual(value, reference):
    out = np.asarray(value, dtype=float) - np.asarray(reference, dtype=float)
    out[2] = (out[2] + np.pi) % (2.0 * np.pi) - np.pi
    return out


RULES = (
    UnscentedTransformConfig(),
    UnscentedTransformConfig(alpha=1e-3),
    UnscentedTransformConfig(point_rule="cubature3"),
    UnscentedTransformConfig(point_rule="cubature5"),
)
ADAPTIVE = (
    None,
    UKFAdaptiveConfig(adaptive_measurement_noise=True),
    UKFAdaptiveConfig(robust_measurement_update=True),
    UKFAdaptiveConfig(robust_measurement_update=True, robust_loss="huber"),
    UKFAdaptiveConfig(robust_measurement_update=True, robust_weight_covariance="measurement"),
    UKFAdaptiveConfig(component_nis_gate=9.0),
    UKFAdaptiveConfig(component_nis_gate=9.0, component_gate_mode="marginal"),
    UKFAdaptiveConfig(nis_gate=F.chi_square_nis_gate(3)),
)


def _assert_same(new, old):
    (state, diag), (state_old, diag_old) = new, old
    assert np.array_equal(state.x, state_old.x) and np.array_equal(state.sqrt_p, state_old.sqrt_p)
    for field in fields(diag):
        assert np.array_equal(getattr(diag, field.name), getattr(diag_old, field.name)), field.name


def test_config_default_validation_and_standard_form_refusal():
    assert UnscentedTransformConfig().covariance_update == "downdate"
    assert UnscentedTransformConfig(covariance_update="qr").covariance_update == "qr"
    with pytest.raises(ValueError, match="covariance_update"):
        UnscentedTransformConfig(covariance_update="cholesky")
    x, p = np.zeros(2), np.eye(2)
    points, wm, wc = F.sigma_points(x, p, None)
    with pytest.raises(ValueError, match="square-root update only"):
        F.ukf_update(UKFState(x, p), points, wm, wc, np.zeros(1), lambda v: v[:1], np.eye(1),
                     config=UnscentedTransformConfig(covariance_update="qr"))


def test_default_update_is_bitwise_the_update_before_the_option(caplog):
    """400 random cases: four point rules, eight adaptive settings, a wrapped-angle residual, accepted, partly
    accepted and rejected updates, and downdates that fail and take the re-factoring branch."""
    rng = np.random.default_rng(20261212)
    branches = {"rejected": 0, "partial": 0, "accepted": 0}
    caplog.set_level("WARNING", logger="lunar_od.filters")
    for case in range(400):
        cfg, adaptive = RULES[case % len(RULES)], ADAPTIVE[(case // len(RULES)) % len(ADAPTIVE)]
        sigma_r = 10.0 ** rng.uniform(0.0, 6.0)
        a = (rng.standard_normal((6, 6)) * 0.2 + np.eye(6)) * np.r_[[sigma_r] * 3, [1e-3 * sigma_r] * 3]
        lower = np.linalg.cholesky(a @ a.T)
        state = SquareRootUKFState(LUNAR_STATE + sigma_r * rng.standard_normal(6) * 0.1, lower)
        points, wm, wc = F._sigma_points_from_sqrt(state.x, state.sqrt_p, cfg)
        # angle variance down to 1e-26 rad^2: rho up to about 1e38, where downdates fail and re-factor
        r = np.diag([10.0 ** rng.uniform(-2.0, 2.0), 10.0 ** rng.uniform(-8.0, -4.0), 10.0 ** rng.uniform(-26, -8)])
        z = _range_rate_angle(LUNAR_STATE) + rng.standard_normal(3) * np.sqrt(np.diag(r)) * rng.choice([1.0, 30.0])
        kwargs = dict(measurement_residual_fn=_angle_residual, adaptive_config=adaptive)
        new = F.square_root_ukf_update(state, points, wm, wc, z, _range_rate_angle, r, config=cfg, **kwargs)
        explicit = F.square_root_ukf_update(state, points, wm, wc, z, _range_rate_angle, r,
                                            config=replace(cfg, covariance_update="downdate"), **kwargs)
        old = _update_before_the_option(state, points, wm, wc, z, _range_rate_angle, r, config=cfg, **kwargs)
        _assert_same(new, old)
        _assert_same(explicit, old)
        accepted = new[1].accepted_components
        branches["rejected" if not accepted.any() else "partial" if not accepted.all() else "accepted"] += 1
    assert all(count > 0 for count in branches.values()), branches
    assert any("measurement-update downdate failed" in rec.getMessage() for rec in caplog.records)


def test_default_without_config_is_bitwise_the_update_before_the_option():
    lower = np.diag([1e3] * 3 + [1.0] * 3)
    state = SquareRootUKFState(LUNAR_STATE, lower)
    points, wm, wc = F._sigma_points_from_sqrt(state.x, lower, UnscentedTransformConfig())
    z = _range_rate_angle(LUNAR_STATE) + np.array([3.0, 1e-3, 1e-6])
    r = np.diag([1.0, 1e-6, 1e-10])
    _assert_same(F.square_root_ukf_update(state, points, wm, wc, z, _range_rate_angle, r),
                 _update_before_the_option(state, points, wm, wc, z, _range_rate_angle, r))


# --- refusals of the QR update -----------------------------------------------------------------------------


def _linear_case(n=4, m=2):
    lower = np.linalg.cholesky(np.eye(n) + 0.2 * np.ones((n, n)))
    points, _, wc = F._sigma_points_from_sqrt(np.zeros(n), lower, UnscentedTransformConfig())
    h = np.arange(1.0, 1.0 + m * n).reshape(m, n) / (m * n)
    return lower, points, points @ h.T, wc, np.eye(m)


def test_qr_update_accepts_the_linear_case():
    lower, dx, dz, wc, r = _linear_case()
    factor = qr_measurement_update(lower, dx, dz, wc, r)
    assert factor.shape == lower.shape and np.all(np.diag(factor) > 0.0)


@pytest.mark.parametrize("target", ["sqrt_p", "dx", "dz", "wc", "r"])
@pytest.mark.parametrize("value", [np.nan, np.inf])
def test_qr_update_refuses_non_finite_input(target, value):
    args = dict(zip(["sqrt_p", "dx", "dz", "wc", "r"], (a.copy() for a in _linear_case())))
    args[target].flat[-1] = value
    with pytest.raises(SquareRootUpdateError, match="not finite"):
        qr_measurement_update(*args.values())


def test_qr_update_refuses_a_factor_that_is_not_lower_triangular_with_non_zero_diagonal():
    lower, dx, dz, wc, r = _linear_case()
    with pytest.raises(SquareRootUpdateError, match="lower triangular"):
        qr_measurement_update(lower.T, dx, dz, wc, r)
    singular = lower.copy()
    singular[1, 1] = 0.0
    with pytest.raises(SquareRootUpdateError, match="non-zero diagonal"):
        qr_measurement_update(singular, dx, dz, wc, r)


def test_qr_update_refuses_a_measurement_noise_that_is_not_positive_definite():
    lower, dx, dz, wc, _ = _linear_case()
    with pytest.raises(SquareRootUpdateError, match="positive definite"):
        qr_measurement_update(lower, dx, dz, wc, np.diag([1.0, -1.0]))


def test_qr_update_refuses_sigma_points_of_another_covariance():
    lower, dx, dz, wc, r = _linear_case()
    with pytest.raises(SquareRootUpdateError, match="do not reproduce sqrt_p"):
        qr_measurement_update(lower, 1.001 * dx, dz, wc, r)  # W = 1.002 I: ||W - I|| = 2e-3 > tolerance
    qr_measurement_update(lower, (1.0 + 0.4 * SIGMA_POINT_MOMENT_TOLERANCE) * dx, dz, wc, r)  # inside: accepted


def test_qr_update_refuses_a_joint_covariance_that_is_not_positive_definite():
    """A centre point (dx = 0) with a large negative weight and a large measurement deviation makes ``S`` < 0."""
    lower, dx, dz, wc, r = _linear_case()
    assert wc[0] < 0.0 and np.all(dx[0] == 0.0)
    dz = dz.copy()
    dz[0] = [1e3, 0.0]
    with pytest.raises(SquareRootUpdateError, match="not positive definite"):
        qr_measurement_update(lower, dx, dz, wc, r)


def test_qr_update_refuses_inconsistent_shapes():
    lower, dx, dz, wc, r = _linear_case()
    with pytest.raises(ValueError, match="do not agree"):
        qr_measurement_update(lower, dx[:-1], dz, wc, r)
    with pytest.raises(ValueError, match="square"):
        qr_measurement_update(lower[:, :-1], dx, dz, wc, r)


def test_filter_hook_propagates_the_refusal_where_the_downdate_returns_a_value():
    """Points that do not come from ``sqrt_p``: the default downdate returns a factor, ``"qr"`` refuses."""
    lower = np.diag([1e3] * 3 + [1.0] * 3)
    state = SquareRootUKFState(LUNAR_STATE, lower)
    cfg = UnscentedTransformConfig(point_rule="cubature3")
    points, wm, wc = F._sigma_points_from_sqrt(state.x, 2.0 * lower, cfg)
    z = _range_rate_angle(LUNAR_STATE)
    r = np.diag([1.0, 1e-6, 1e-10])
    F.square_root_ukf_update(state, points, wm, wc, z, _range_rate_angle, r, config=cfg,
                             measurement_residual_fn=_angle_residual)
    with pytest.raises(SquareRootUpdateError, match="do not reproduce sqrt_p"):
        F.square_root_ukf_update(state, points, wm, wc, z, _range_rate_angle, r,
                                 config=replace(cfg, covariance_update="qr"), measurement_residual_fn=_angle_residual)
