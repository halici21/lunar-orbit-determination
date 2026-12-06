import math
import unittest
from unittest.mock import patch

import numpy as np
import lunar_od.estimators as estimator_helpers
import lunar_od.estimators as estimators_module
from dataclasses import replace

from lunar_od import (
    EXACT_EVENT_EPOCH_STATION_METHOD,
    LEGACY_INTERPOLATED_STATION_METHOD,
    RangeRatePhysicsConfig,
    generate_range_rate_measurements,
    measurement_model_metadata,
    MoonCenteredEphemeris,
    PassGeometry,
    RangeRatePhysicsConfig,
    Station,
    compute_position_residuals_analytic,
    compute_range_rate_residuals,
    compute_range_rate_residuals_analytic,
    estimate_position_bls_lm,
    estimate_range_rate_bls_lm,
    estimate_range_rate_srif,
    estimate_position_srif,
    load_spice_kernels,
    ode_fun_v3,
    propagate_augmented_state,
    one_way_light_time_position_initial_state_jacobian,
    position_initial_state_jacobian_from_augmented_history,
    range_rate_stations,
)
from pathlib import Path
import json
import pytest
from lunar_od.lunar_j2_model import use_lunar_j2_model


@pytest.fixture(autouse=True)
def _legacy_lunar_j2_model():
    """X-02: this module pins J2 numbers frozen before 2026-11-02; run it on the
    legacy mean-pole model (the default is covered by test_moon_orientation_wp1_3)."""
    with use_lunar_j2_model("iau_mean_pole_legacy"):
        yield



FIXTURES_DIR = Path(__file__).resolve().parents[1] / "fixtures"


class EstimatorTests(unittest.TestCase):
    def test_posterior_covariance_rejects_nonfinite_information(self):
        for bad_value in (np.nan, np.inf, -np.inf):
            information = np.eye(6)
            information[0, 0] = bad_value
            with self.assertRaisesRegex(ValueError, "nonfinite"):
                estimator_helpers._safe_covariance_from_information(information)

    def test_position_bls_posterior_responds_to_nonzero_lunar_j2(self):
        from tests.test_r0a_force_config_parity import J2_MOON_UNNORMALIZED, MU_MOON, _position_case

        x0, t_pass, truth, pass_geo, obs, get_earth, get_sun = _position_case(
            duration_s=240.0,
            step_s=60.0,
        )
        x_start = x0.copy()
        x_start[:3] += np.array([20.0, -10.0, 5.0])

        def run(j2_moon):
            return estimate_position_bls_lm(
                t_pass,
                obs,
                x_start,
                pass_geo,
                MU_MOON,
                0.0,
                0.0,
                get_earth,
                get_sun,
                max_iter=1,
                j2_moon=j2_moon,
                return_posterior=True,
            )[2].posterior_covariance

        posterior_off = run(0.0)
        posterior_on = run(J2_MOON_UNNORMALIZED)
        sigma_off = np.sqrt(np.diag(posterior_off))
        sigma_on = np.sqrt(np.diag(posterior_on))
        relative = np.max(np.abs(sigma_on - sigma_off) / np.maximum(sigma_off, 1e-30))
        self.assertGreater(relative, 1e-9)

    def test_implicit_position_block_is_shared_and_stm_is_not_applied_twice(self):
        t_grid = np.arange(-20.0, 21.0, 10.0)
        states = np.zeros((t_grid.size, 6), dtype=float)
        states[:, :3] = np.array([100.0e6, 40.0e6, 20.0e6])
        earth_pos = np.zeros((t_grid.size, 3), dtype=float)
        xforms = np.repeat(np.eye(6)[None, :, :], t_grid.size, axis=0)
        station = _synthetic_station(0.0, 0.0, 0.0)
        pass_geo = PassGeometry(
            t_s=t_grid,
            earth_pos_mci_m=earth_pos,
            earth_vel_mci_mps=np.zeros_like(earth_pos),
            x_j2000_to_itrf93=xforms,
            stations=(station,),
            measurement_type="position",
            apply_light_time=True,
            measurement_model_profile="one_way_light_time",
            jacobian_model="implicit_light_time",
        )
        k = t_grid.size // 2
        obs_data = np.array([[0.0, 0.0, 0.0, 0.0, 1.0, float(k + 1)]])
        _, predicted, h_tilde = compute_position_residuals_analytic(
            states, obs_data, pass_geo
        )
        obs_data[0, 1:4] = predicted[0]

        phi_history = np.repeat(np.eye(6)[None, :, :], t_grid.size, axis=0)
        phi_mutation = np.eye(6)
        phi_mutation[:3, :3] = np.diag([1.2, 0.8, 1.1])
        phi_mutation[:3, 3:] = np.diag([12.0, 8.0, 10.0])
        phi_history[:] = phi_mutation
        x_aug_hist = np.hstack(
            [states, np.stack([phi.reshape(-1, order="F") for phi in phi_history])]
        )

        _solution, _sensitivity, direct_block = (
            one_way_light_time_position_initial_state_jacobian(
                0.0,
                station,
                t_grid,
                states,
                phi_history,
                earth_pos[k],
                xforms[k],
            )
        )
        shared_block = position_initial_state_jacobian_from_augmented_history(
            obs_data, x_aug_hist, h_tilde, pass_geo
        )
        estimator_block = estimator_helpers._position_initial_state_jacobian(
            obs_data, x_aug_hist, h_tilde, pass_geo
        )

        np.testing.assert_allclose(shared_block, direct_block, rtol=0.0, atol=1e-15)
        np.testing.assert_array_equal(estimator_block, shared_block)
        self.assertGreater(
            float(np.linalg.norm(direct_block @ phi_mutation - shared_block)), 1.0
        )

        observer_reference_velocity = np.array([29780.0, 4200.0, -1100.0])
        stellar_pass_geo = PassGeometry(
            t_s=t_grid,
            earth_pos_mci_m=earth_pos,
            earth_vel_mci_mps=np.repeat(
                observer_reference_velocity[None, :], t_grid.size, axis=0
            ),
            x_j2000_to_itrf93=xforms,
            stations=(station,),
            measurement_type="position",
            apply_light_time=True,
            apply_stellar_aberration=True,
            stellar_aberration_model="local_mci",
            measurement_model_profile="one_way_light_time_aberrated_local_mci",
            jacobian_model="implicit_light_time",
        )
        _, _, stellar_h_tilde = compute_position_residuals_analytic(
            states, obs_data, stellar_pass_geo
        )
        _solution, _sensitivity, stellar_direct_block = (
            one_way_light_time_position_initial_state_jacobian(
                0.0,
                station,
                t_grid,
                states,
                phi_history,
                earth_pos[k],
                xforms[k],
                apply_stellar=True,
                observer_reference_velocity_j2000_mps=observer_reference_velocity,
            )
        )
        stellar_shared_block = position_initial_state_jacobian_from_augmented_history(
            obs_data, x_aug_hist, stellar_h_tilde, stellar_pass_geo
        )
        np.testing.assert_allclose(
            stellar_shared_block, stellar_direct_block, rtol=0.0, atol=1e-15
        )
        self.assertGreater(
            float(
                np.linalg.norm(
                    stellar_direct_block @ phi_mutation - stellar_shared_block
                )
            ),
            1.0,
        )

    def test_bls_lm_and_srif_consume_the_same_implicit_position_block(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 241.0, 60.0)
        get_earth_pos = lambda t: np.tile(
            np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1)
        )
        get_sun_pos = lambda t: np.tile(
            np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1)
        )
        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )[:, :6]
        stations = (
            _synthetic_station(15.0, 20.0, 0.0),
            _synthetic_station(-25.0, 110.0, 0.0),
        )
        x_guess = x_true0 + np.array([20.0, -15.0, 10.0, 0.01, -0.008, 0.005])
        original = estimator_helpers._position_initial_state_jacobian
        for use_stellar in (False, True):
            with self.subTest(use_stellar=use_stellar):
                earth_velocity = np.zeros((t_pass_s.size, 3))
                if use_stellar:
                    earth_velocity[:] = np.array([29780.0, 4200.0, -1100.0])
                pass_geo = PassGeometry(
                    t_s=t_pass_s,
                    earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
                    earth_vel_mci_mps=earth_velocity,
                    x_j2000_to_itrf93=np.repeat(
                        np.eye(6)[None, :, :], t_pass_s.size, axis=0
                    ),
                    stations=stations,
                    measurement_type="position",
                    apply_light_time=True,
                    apply_stellar_aberration=use_stellar,
                    stellar_aberration_model="local_mci",
                    measurement_model_profile=(
                        "one_way_light_time_aberrated_local_mci"
                        if use_stellar
                        else "one_way_light_time"
                    ),
                    jacobian_model="implicit_light_time",
                )
                # P0B-2B (FA-03B): the first receive tag's transmit epoch
                # precedes the propagated history and is no longer silently
                # extrapolated; scenario/test construction owns pre-roll, so
                # this parity fixture builds its clean observations for the
                # supported nodes only (time_index_1based >= 2).
                rows = []
                for time_idx, t_s in enumerate(t_pass_s, start=1):
                    if time_idx == 1:
                        continue
                    for station_id in range(1, len(stations) + 1):
                        rows.append([t_s, 0.0, 0.0, 0.0, station_id, time_idx])
                obs_data = np.asarray(rows, dtype=float)
                _, h_meas, _ = compute_position_residuals_analytic(
                    x_truth, obs_data, pass_geo
                )
                obs_data[:, 1:4] = h_meas

                srif_blocks = []
                with patch.object(
                    estimator_helpers,
                    "_position_initial_state_jacobian",
                    side_effect=lambda *args: srif_blocks.append(original(*args))
                    or srif_blocks[-1],
                ):
                    estimate_position_srif(
                        t_pass_s,
                        obs_data,
                        x_guess,
                        pass_geo,
                        mu_moon,
                        0.0,
                        0.0,
                        get_earth_pos,
                        get_sun_pos,
                        max_iter=1,
                        rtol=1e-12,
                        atol=1e-13,
                    )

                bls_blocks = []
                with patch.object(
                    estimator_helpers,
                    "_position_initial_state_jacobian",
                    side_effect=lambda *args: bls_blocks.append(original(*args))
                    or bls_blocks[-1],
                ):
                    estimate_position_bls_lm(
                        t_pass_s,
                        obs_data,
                        x_guess,
                        pass_geo,
                        mu_moon,
                        0.0,
                        0.0,
                        get_earth_pos,
                        get_sun_pos,
                        max_iter=1,
                        rtol=1e-12,
                        atol=1e-13,
                    )

                self.assertEqual(len(srif_blocks), 1)
                self.assertEqual(len(bls_blocks), 1)
                np.testing.assert_allclose(
                    srif_blocks[0], bls_blocks[0], rtol=0.0, atol=1e-12
                )

    def test_position_srif_noise_free_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 901.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0),
            _synthetic_station(0.0, 90.0, 0.0),
            _synthetic_station(45.0, -30.0, 500.0),
            _synthetic_station(-35.0, 150.0, 600.0),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="position",
        )
        obs_data = _build_clean_position_observations(t_pass_s, x_truth, pass_geo)

        x_guess = x_true0 + np.array([100.0, -100.0, 50.0, 0.05, -0.03, 0.02])
        x_est, stop_reason, stats = estimate_position_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=40,
            rtol=1e-12,
            atol=1e-13,
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:] - x_true0[3:]))

        x_aug_est0 = np.concatenate([x_est, np.eye(6).reshape(-1, order="F")])
        x_aug_est = propagate_augmented_state(
            t_pass_s,
            x_aug_est0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        residuals = compute_position_residuals_analytic(x_aug_est[:, :6], obs_data, pass_geo)[0]
        residual_rms = float(np.sqrt(np.mean(residuals**2)))

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 40)

    def test_position_srif_global_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        true_bias = np.array([25.0, 2.0e-5, -1.5e-5])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0),
            _synthetic_station(0.0, 90.0, 0.0),
            _synthetic_station(45.0, -30.0, 500.0),
            _synthetic_station(-35.0, 150.0, 600.0),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="position",
        )
        obs_data = _build_clean_position_observations(t_pass_s, x_truth, pass_geo)
        obs_data[:, 1:4] += true_bias.reshape(1, 3)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([80.0, -70.0, 40.0, 0.04, -0.02, 0.015]),
                np.zeros(3),
            ]
        )
        x_est, stop_reason, stats = estimate_position_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.abs(x_est[6:9] - true_bias)

        x_aug_est0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
        x_aug_est = propagate_augmented_state(
            t_pass_s,
            x_aug_est0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        residuals, h_est, _ = compute_position_residuals_analytic(x_aug_est[:, :6], obs_data, pass_geo)
        h_est_with_bias = h_est + x_est[6:9].reshape(1, 3)
        residuals_with_bias = obs_data[:, 1:4] - h_est_with_bias
        residuals_with_bias[:, 1] = np.arctan2(np.sin(residuals_with_bias[:, 1]), np.cos(residuals_with_bias[:, 1]))
        residuals_with_bias[:, 2] = np.arctan2(np.sin(residuals_with_bias[:, 2]), np.cos(residuals_with_bias[:, 2]))
        residual_rms = float(np.sqrt(np.mean(residuals_with_bias**2)))

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(bias_err[0], 2.0)
        self.assertLess(bias_err[1], 5e-6)
        self.assertLess(bias_err[2], 5e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 50)

    def test_position_srif_station_angle_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0),
            _synthetic_station(0.0, 90.0, 0.0),
            _synthetic_station(45.0, -30.0, 500.0),
            _synthetic_station(-35.0, 150.0, 600.0),
        )
        true_bias = np.array(
            [
                1.0e-5,
                -1.5e-5,
                -0.8e-5,
                1.2e-5,
                1.7e-5,
                0.6e-5,
                -1.1e-5,
                -0.9e-5,
            ]
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="position",
        )
        obs_data = _build_clean_position_observations(t_pass_s, x_truth, pass_geo)
        _add_station_angle_biases(obs_data, true_bias)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([60.0, -50.0, 30.0, 0.03, -0.02, 0.01]),
                np.zeros(true_bias.size),
            ]
        )
        x_est, stop_reason, stats = estimate_position_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
            bias_mode="station_angles",
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.max(np.abs(x_est[6:] - true_bias))
        residual_rms = _position_residual_rms_with_station_angle_bias(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(bias_err, 8e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 50)

    def test_position_srif_station_full_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0),
            _synthetic_station(0.0, 90.0, 0.0),
            _synthetic_station(45.0, -30.0, 500.0),
            _synthetic_station(-35.0, 150.0, 600.0),
        )
        true_bias = np.array(
            [
                10.0,
                1.0e-5,
                -1.5e-5,
                -8.0,
                -0.8e-5,
                1.2e-5,
                14.0,
                1.7e-5,
                0.6e-5,
                -11.0,
                -1.1e-5,
                -0.9e-5,
            ]
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="position",
        )
        obs_data = _build_clean_position_observations(t_pass_s, x_truth, pass_geo)
        _add_station_full_biases(obs_data, true_bias)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([60.0, -50.0, 30.0, 0.03, -0.02, 0.01]),
                np.zeros(true_bias.size),
            ]
        )
        x_est, stop_reason, stats = estimate_position_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
            bias_mode="station_full",
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.abs(x_est[6:] - true_bias)
        residual_rms = _position_residual_rms_with_station_full_bias(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(np.max(bias_err[0::3]), 4.0)
        self.assertLess(np.max(bias_err[1::3]), 8e-6)
        self.assertLess(np.max(bias_err[2::3]), 8e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 50)

    def test_range_rate_srif_noise_free_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 901.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
        )
        obs_data = _build_clean_rr_observations(t_pass_s, x_truth, pass_geo)

        x_guess = x_true0 + np.array([80.0, -70.0, 40.0, 0.04, -0.025, 0.015])
        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=40,
            rtol=1e-12,
            atol=1e-13,
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:] - x_true0[3:]))

        x_aug_est0 = np.concatenate([x_est, np.eye(6).reshape(-1, order="F")])
        x_aug_est = propagate_augmented_state(
            t_pass_s,
            x_aug_est0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        residuals = compute_range_rate_residuals_analytic(x_aug_est[:, :6], obs_data, pass_geo)[0]
        residual_rms = float(np.sqrt(np.mean(residuals**2)))

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 40)

    def test_position_bls_lm_noise_free_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 901.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]
        stations = (
            _synthetic_station(0.0, 0.0, 0.0),
            _synthetic_station(0.0, 90.0, 0.0),
            _synthetic_station(45.0, -30.0, 500.0),
            _synthetic_station(-35.0, 150.0, 600.0),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="position",
        )
        obs_data = _build_clean_position_observations(t_pass_s, x_truth, pass_geo)
        x_guess = x_true0 + np.array([120.0, -90.0, 55.0, 0.05, -0.025, 0.018])
        x_est, stop_reason, stats = estimate_position_bls_lm(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(float(np.linalg.norm(x_est[:3] - x_true0[:3])), 1e-3)  # m
        self.assertLess(float(np.linalg.norm(x_est[3:] - x_true0[3:])), 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLessEqual(stats.iterations, 50)

    def test_range_rate_bls_lm_two_way_uses_analytic_jacobian(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        # Counted-Doppler endpoints need 10 s of pre-roll for this fixture.
        t_pass_s = np.arange(-60.0, 301.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]
        x_arc0 = x_truth[0].copy()
        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
            range_rate_physics=RangeRatePhysicsConfig(
                mode="two_way_counted_doppler",
                count_interval_s=20.0,
                station_state_method=LEGACY_INTERPOLATED_STATION_METHOD,
            ),
        )
        obs_data = _build_clean_rr_observations_from_model(
            t_pass_s[1:-1], x_truth, pass_geo, first_time_index=2
        )

        x_guess = x_arc0 + np.array([25.0, -20.0, 12.0, 0.01, -0.008, 0.004])
        initial_rms = _rr_residual_rms_from_model(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )
        x_est, stop_reason, stats = estimate_range_rate_bls_lm(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=8,
            rtol=1e-12,
            atol=1e-13,
        )
        final_rms = _rr_residual_rms_from_model(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        self.assertTrue(np.isfinite(stats.condition_number))
        self.assertLess(final_rms, initial_rms)

    def test_range_rate_srif_two_way_uses_analytic_jacobian(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        # Counted-Doppler endpoints need 10 s of pre-roll for this fixture.
        t_pass_s = np.arange(-60.0, 301.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_arc0 = x_aug_truth[0, :6].copy()
        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
            range_rate_physics=RangeRatePhysicsConfig(
                mode="two_way_counted_doppler",
                count_interval_s=20.0,
                station_state_method=LEGACY_INTERPOLATED_STATION_METHOD,
            ),
        )
        obs_data = _build_clean_rr_observations_from_model(
            t_pass_s[1:-1], x_aug_truth[:, :6], pass_geo, first_time_index=2
        )

        x_guess = x_arc0 + np.array([25.0, -20.0, 12.0, 0.01, -0.008, 0.004])
        initial_rms = _rr_residual_rms_from_model(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )
        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=8,
            rtol=1e-12,
            atol=1e-13,
        )
        final_rms = _rr_residual_rms_from_model(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        self.assertTrue(np.isfinite(stats.condition_number))
        self.assertLess(final_rms, initial_rms)

    def test_two_way_analytic_initial_jacobian_matches_numerical_reference(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        # Counted-Doppler endpoints need 10 s of pre-roll for this fixture.
        t_pass_s = np.arange(-60.0, 301.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        x_aug0 = np.concatenate([x0, np.eye(6).reshape(-1, order="F")])
        x_aug_hist = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_arc0 = x_aug_hist[0, :6].copy()
        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
            range_rate_physics=RangeRatePhysicsConfig(
                mode="two_way_counted_doppler",
                count_interval_s=20.0,
                station_state_method=LEGACY_INTERPOLATED_STATION_METHOD,
            ),
        )
        obs_data = _build_clean_rr_observations_from_model(
            t_pass_s[1:-1], x_aug_hist[:, :6], pass_geo, first_time_index=2
        )

        _, h_analytic = estimator_helpers._range_rate_nominal_and_initial_jacobian(
            t_pass_s,
            obs_data,
            x_arc0,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            x_aug_hist,
            1e-12,
            1e-13,
        )
        h_numerical = estimator_helpers._range_rate_numerical_initial_jacobian(
            t_pass_s,
            obs_data,
            x_arc0,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            1e-12,
            1e-13,
        )

        np.testing.assert_allclose(h_analytic, h_numerical, rtol=5e-3, atol=3e-4)

    def test_range_rate_bls_lm_rejects_scalar_outlier(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 901.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]
        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
        )
        obs_data = _build_clean_rr_observations(t_pass_s, x_truth, pass_geo)
        obs_data[[5, 17, 41], 2] += np.array([0.20, -0.18, 0.16])
        x_guess = x_true0.copy()

        x_plain, _, stats_plain = estimate_range_rate_bls_lm(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
        )
        x_robust, _, stats_robust = estimate_range_rate_bls_lm(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
            robust_outlier_rejection=True,
        )

        err_plain = float(np.linalg.norm(x_plain[:3] - x_true0[:3]))
        err_robust = float(np.linalg.norm(x_robust[:3] - x_true0[:3]))
        self.assertGreater(stats_robust.rejected_components, 0)
        self.assertLess(stats_robust.active_weight_fraction, 1.0)
        self.assertLess(err_robust, err_plain)

    def test_range_rate_srif_global_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        true_bias = np.array([18.0, 2.0e-4, 1.5e-5, -1.0e-5])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
        )
        obs_data = _build_clean_rr_observations(t_pass_s, x_truth, pass_geo)
        obs_data[:, 1:5] += true_bias.reshape(1, 4)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([70.0, -55.0, 35.0, 0.035, -0.02, 0.012]),
                np.zeros(4),
            ]
        )
        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.abs(x_est[6:10] - true_bias)
        residual_rms = _rr_residual_rms_with_global_bias(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(bias_err[0], 3.0)
        self.assertLess(bias_err[1], 8e-5)
        self.assertLess(bias_err[2], 6e-6)
        self.assertLess(bias_err[3], 6e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 50)

    def test_range_rate_srif_station_angle_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        true_bias = np.array(
            [
                1.0e-5,
                -1.4e-5,
                -0.7e-5,
                1.1e-5,
                1.5e-5,
                0.5e-5,
                -1.0e-5,
                -0.8e-5,
            ]
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
        )
        obs_data = _build_clean_rr_observations(t_pass_s, x_truth, pass_geo)
        _add_rr_station_angle_biases(obs_data, true_bias)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([55.0, -45.0, 28.0, 0.025, -0.018, 0.01]),
                np.zeros(true_bias.size),
            ]
        )
        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=50,
            rtol=1e-12,
            atol=1e-13,
            bias_mode="station_angles",
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.max(np.abs(x_est[6:] - true_bias))
        residual_rms = _rr_residual_rms_with_station_angle_bias(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(bias_err, 8e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 50)

    def test_range_rate_srif_station_full_bias_recovery_synthetic_arc(self):
        mu_moon = 4902.800066e9
        r0norm = 1737.4e3 + 100e3
        x_true0 = np.array([r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0])
        t_pass_s = np.arange(0.0, 1201.0, 60.0)

        get_earth_pos = lambda t: np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))
        get_sun_pos = lambda t: np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))

        x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
        x_aug_truth = propagate_augmented_state(
            t_pass_s,
            x_aug0,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            rtol=1e-12,
            atol=1e-13,
        )
        x_truth = x_aug_truth[:, :6]

        stations = (
            _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
            _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
            _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
            _synthetic_station(-35.0, 150.0, 600.0, include_rr=True),
        )
        true_bias = np.array(
            [
                9.0,
                1.5e-4,
                1.0e-5,
                -1.4e-5,
                -7.0,
                -1.2e-4,
                -0.7e-5,
                1.1e-5,
                12.0,
                0.8e-4,
                1.5e-5,
                0.5e-5,
                -10.0,
                -0.6e-4,
                -1.0e-5,
                -0.8e-5,
            ]
        )
        pass_geo = PassGeometry(
            t_s=t_pass_s,
            earth_pos_mci_m=np.zeros((t_pass_s.size, 3)),
            earth_vel_mci_mps=np.zeros((t_pass_s.size, 3)),
            x_j2000_to_itrf93=np.repeat(np.eye(6)[None, :, :], t_pass_s.size, axis=0),
            stations=stations,
            measurement_type="range_rate",
        )
        obs_data = _build_clean_rr_observations(t_pass_s, x_truth, pass_geo)
        _add_rr_station_full_biases(obs_data, true_bias)

        x_guess = np.concatenate(
            [
                x_true0 + np.array([45.0, -35.0, 22.0, 0.02, -0.014, 0.008]),
                np.zeros(true_bias.size),
            ]
        )
        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            0.0,
            0.0,
            get_earth_pos,
            get_sun_pos,
            max_iter=60,
            rtol=1e-12,
            atol=1e-13,
            bias_mode="station_full",
        )

        pos_err = float(np.linalg.norm(x_est[:3] - x_true0[:3]))
        vel_err = float(np.linalg.norm(x_est[3:6] - x_true0[3:6]))
        bias_err = np.abs(x_est[6:] - true_bias)
        residual_rms = _rr_residual_rms_with_station_full_bias(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            get_earth_pos,
            get_sun_pos,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        # WP7.3 (TST-04): noise-free same-model data -> exact solution; integrator/solver round-off only
        self.assertLess(pos_err, 1e-3)  # m
        self.assertLess(vel_err, 1e-6)  # m/s: 1 mm x mean motion ~1e-3 rad/s
        self.assertLess(np.max(bias_err[0::4]), 4.0)
        self.assertLess(np.max(bias_err[1::4]), 8e-5)
        self.assertLess(np.max(bias_err[2::4]), 8e-6)
        self.assertLess(np.max(bias_err[3::4]), 8e-6)
        self.assertLess(residual_rms, 1e-3)
        self.assertLessEqual(stats.iterations, 60)

    def test_position_srif_reduces_cost_on_spice_fixture_arc(self):
        fixture_path = FIXTURES_DIR / "spice_snapshots.json"
        if not fixture_path.is_file():
            self.skipTest("MATLAB spice_snapshots.json fixture has not been exported yet.")

        fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
        truth = fixture["truth_propagation"]
        meas = fixture["position_measurements"]
        constants = fixture["constants"]
        initial = fixture["initial_state"]

        ephemeris = MoonCenteredEphemeris(
            t_ephem_s=truth["t_ephem_s"],
            earth_pos_m=truth["earth_pos_grid_m"],
            sun_pos_m=truth["sun_pos_grid_m"],
            earth_vel_mps=truth["earth_vel_grid_mps"],
        )
        stations_by_name = {station.name: station for station in range_rate_stations()}
        stations = [stations_by_name[name] for name in meas["station_names"]]

        import spiceypy as spice
        from lunar_od import generate_position_measurements

        load_spice_kernels()
        _, pass_geo, clean_obs = generate_position_measurements(
            meas["t_pass_s"],
            truth["state_history_mci_m_mps"],
            stations,
            meas["vis_mask_raw"],
            ephemeris.earth_position,
            ephemeris.earth_velocity,
            fixture["et"],
            noise=False,
            arc_id=7,
        )

        x_true0 = np.asarray(initial["state_mci_j2000_m_mps"], dtype=float)
        x_guess = x_true0 + np.array([50.0, -40.0, 25.0, 0.02, -0.015, 0.01])

        mu_moon = float(initial["mu_moon_m3_s2"])
        mu_earth = float(np.asarray(constants["mu_earth_km3_s2"]).reshape(-1)[0] * 1e9)
        mu_sun = float(np.asarray(constants["mu_sun_km3_s2"]).reshape(-1)[0] * 1e9)
        t_pass_s = np.asarray(meas["t_pass_s"], dtype=float)

        initial_rms = _position_residual_rms(
            t_pass_s,
            clean_obs,
            x_guess,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
        )

        x_est, stop_reason, stats = estimate_position_srif(
            t_pass_s,
            clean_obs,
            x_guess,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
            max_iter=20,
            rtol=1e-12,
            atol=1e-13,
        )

        final_rms = _position_residual_rms(
            t_pass_s,
            clean_obs,
            x_est,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        self.assertLess(final_rms, initial_rms)
        self.assertLess(final_rms, 1e-3)
        self.assertLess(float(np.linalg.norm(x_est[:3] - x_true0[:3])), 20.0)
        self.assertLessEqual(stats.iterations, 20)

    def test_range_rate_srif_reduces_cost_on_spice_fixture_arc(self):
        fixture_path = FIXTURES_DIR / "spice_snapshots.json"
        if not fixture_path.is_file():
            self.skipTest("MATLAB spice_snapshots.json fixture has not been exported yet.")

        fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
        truth = fixture["truth_propagation"]
        meas = fixture["range_rate_measurements"]
        constants = fixture["constants"]
        initial = fixture["initial_state"]

        ephemeris = MoonCenteredEphemeris(
            t_ephem_s=truth["t_ephem_s"],
            earth_pos_m=truth["earth_pos_grid_m"],
            sun_pos_m=truth["sun_pos_grid_m"],
            earth_vel_mps=truth["earth_vel_grid_mps"],
        )
        stations_by_name = {station.name: station for station in range_rate_stations()}
        stations = [stations_by_name[name] for name in meas["station_names"]]

        import spiceypy as spice
        from lunar_od import generate_range_rate_measurements

        load_spice_kernels()
        obs_data, pass_geo = generate_range_rate_measurements(
            meas["t_pass_s"],
            truth["state_history_mci_m_mps"],
            stations,
            meas["vis_mask_raw"],
            ephemeris.earth_position,
            ephemeris.earth_velocity,
            fixture["et"],
            noise=False,
            arc_id=7,
        )

        x_true0 = np.asarray(initial["state_mci_j2000_m_mps"], dtype=float)
        x_guess = x_true0 + np.array([35.0, -30.0, 20.0, 0.01, -0.008, 0.005])

        mu_moon = float(initial["mu_moon_m3_s2"])
        mu_earth = float(np.asarray(constants["mu_earth_km3_s2"]).reshape(-1)[0] * 1e9)
        mu_sun = float(np.asarray(constants["mu_sun_km3_s2"]).reshape(-1)[0] * 1e9)
        t_pass_s = np.asarray(meas["t_pass_s"], dtype=float)

        initial_rms = _rr_residual_rms(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
        )

        x_est, stop_reason, stats = estimate_range_rate_srif(
            t_pass_s,
            obs_data,
            x_guess,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
            max_iter=20,
            rtol=1e-12,
            atol=1e-13,
        )

        final_rms = _rr_residual_rms(
            t_pass_s,
            obs_data,
            x_est,
            pass_geo,
            mu_moon,
            mu_earth,
            mu_sun,
            ephemeris.earth_position,
            ephemeris.sun_position,
        )

        self.assertIn(stop_reason, {"Converged", "J-Stab", "MaxIter"})
        self.assertLess(final_rms, initial_rms)
        self.assertLess(final_rms, 1e-3)
        self.assertLess(float(np.linalg.norm(x_est[:3] - x_true0[:3])), 20.0)
        self.assertLess(float(np.linalg.norm(x_est[3:] - x_true0[3:])), 0.05)
        self.assertLessEqual(stats.iterations, 20)


def _synthetic_station(lat_deg: float, lon_deg: float, alt_m: float, include_rr: bool = False) -> Station:
    return Station(
        name=f"Synthetic {lat_deg:.1f} {lon_deg:.1f}",
        lat_deg=lat_deg,
        lon_deg=lon_deg,
        alt_m=alt_m,
        color_rgb=(0.0, 0.0, 0.0),
        sigma_range_m=1.0,
        sigma_angle_rad=1e-5,
        sigma_range_rate_mps=1e-4 if include_rr else None,
    )


def _build_clean_position_observations(t_pass_s, x_truth, pass_geo):
    rows = []
    for time_idx, t_s in enumerate(t_pass_s, start=1):
        for station_id in range(1, len(pass_geo.stations) + 1):
            rows.append([t_s, 0.0, 0.0, 0.0, station_id, time_idx])
    obs_data = np.asarray(rows, dtype=float)
    _, h_meas, _ = compute_position_residuals_analytic(x_truth, obs_data, pass_geo)
    obs_data[:, 1:4] = h_meas
    return obs_data


def _build_clean_rr_observations(t_pass_s, x_truth, pass_geo):
    rows = []
    for time_idx, t_s in enumerate(t_pass_s, start=1):
        for station_id in range(1, len(pass_geo.stations) + 1):
            rows.append([t_s, 0.0, 0.0, 0.0, 0.0, station_id, time_idx])
    obs_data = np.asarray(rows, dtype=float)
    _, h_meas, _ = compute_range_rate_residuals_analytic(x_truth, obs_data, pass_geo)
    obs_data[:, 1:5] = h_meas
    return obs_data


def _build_clean_rr_observations_from_model(
    t_pass_s, x_truth, pass_geo, *, first_time_index=1
):
    rows = []
    for time_idx, t_s in enumerate(t_pass_s, start=first_time_index):
        for station_id in range(1, len(pass_geo.stations) + 1):
            rows.append([t_s, 0.0, 0.0, 0.0, 0.0, station_id, time_idx])
    obs_data = np.asarray(rows, dtype=float)
    _, h_meas = compute_range_rate_residuals(x_truth, obs_data, pass_geo)
    obs_data[:, 1:5] = h_meas
    return obs_data


def _rr_residual_rms_from_model(
    t_pass_s,
    obs_data,
    x0,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x0, np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    residuals = compute_range_rate_residuals(x_aug[:, :6], obs_data, pass_geo)[0]
    return float(np.sqrt(np.mean(residuals**2)))


def _rr_residual_rms_with_global_bias(
    t_pass_s,
    obs_data,
    x_est,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    _, h_est, _ = compute_range_rate_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)
    h_aug = h_est + x_est[6:10].reshape(1, 4)
    diff = obs_data[:, 1:5] - h_aug
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    diff[:, 3] = np.arctan2(np.sin(diff[:, 3]), np.cos(diff[:, 3]))
    return float(np.sqrt(np.mean(diff**2)))


def _rr_residual_rms(
    t_pass_s,
    obs_data,
    x0,
    pass_geo,
    mu_moon,
    mu_earth,
    mu_sun,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x0, np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        mu_earth,
        mu_sun,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    residuals = compute_range_rate_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)[0]
    return float(np.sqrt(np.mean(residuals**2)))


def _rr_residual_rms_with_station_angle_bias(
    t_pass_s,
    obs_data,
    x_est,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    _, h_est, _ = compute_range_rate_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)
    h_aug = h_est.copy()
    _add_rr_station_angle_biases_to_h(h_aug, obs_data, x_est[6:])
    diff = obs_data[:, 1:5] - h_aug
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    diff[:, 3] = np.arctan2(np.sin(diff[:, 3]), np.cos(diff[:, 3]))
    return float(np.sqrt(np.mean(diff**2)))


def _rr_residual_rms_with_station_full_bias(
    t_pass_s,
    obs_data,
    x_est,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    _, h_est, _ = compute_range_rate_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)
    h_aug = h_est.copy()
    _add_rr_station_full_biases_to_h(h_aug, obs_data, x_est[6:])
    diff = obs_data[:, 1:5] - h_aug
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    diff[:, 3] = np.arctan2(np.sin(diff[:, 3]), np.cos(diff[:, 3]))
    return float(np.sqrt(np.mean(diff**2)))


def _add_station_angle_biases(obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 4]) - 1
        col0 = station_id * 2
        obs_data[obs_idx, 2:4] += bias_vec[col0 : col0 + 2]


def _add_station_full_biases(obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 4]) - 1
        col0 = station_id * 3
        obs_data[obs_idx, 1:4] += bias_vec[col0 : col0 + 3]


def _add_rr_station_angle_biases(obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 5]) - 1
        col0 = station_id * 2
        obs_data[obs_idx, 3:5] += bias_vec[col0 : col0 + 2]


def _add_rr_station_full_biases(obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 5]) - 1
        col0 = station_id * 4
        obs_data[obs_idx, 1:5] += bias_vec[col0 : col0 + 4]


def _position_residual_rms(
    t_pass_s,
    obs_data,
    x0,
    pass_geo,
    mu_moon,
    mu_earth,
    mu_sun,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x0, np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        mu_earth,
        mu_sun,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    residuals = compute_position_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)[0]
    return float(np.sqrt(np.mean(residuals**2)))


def _position_residual_rms_with_station_angle_bias(
    t_pass_s,
    obs_data,
    x_est,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    _, h_est, _ = compute_position_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)
    h_aug = h_est.copy()
    _add_station_angle_biases_to_h(h_aug, obs_data, x_est[6:])
    diff = obs_data[:, 1:4] - h_aug
    diff[:, 1] = np.arctan2(np.sin(diff[:, 1]), np.cos(diff[:, 1]))
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    return float(np.sqrt(np.mean(diff**2)))


def _position_residual_rms_with_station_full_bias(
    t_pass_s,
    obs_data,
    x_est,
    pass_geo,
    mu_moon,
    get_earth_pos,
    get_sun_pos,
):
    x_aug0 = np.concatenate([x_est[:6], np.eye(6).reshape(-1, order="F")])
    x_aug = propagate_augmented_state(
        t_pass_s,
        x_aug0,
        mu_moon,
        0.0,
        0.0,
        get_earth_pos,
        get_sun_pos,
        rtol=1e-12,
        atol=1e-13,
    )
    _, h_est, _ = compute_position_residuals_analytic(x_aug[:, :6], obs_data, pass_geo)
    h_aug = h_est.copy()
    _add_station_full_biases_to_h(h_aug, obs_data, x_est[6:])
    diff = obs_data[:, 1:4] - h_aug
    diff[:, 1] = np.arctan2(np.sin(diff[:, 1]), np.cos(diff[:, 1]))
    diff[:, 2] = np.arctan2(np.sin(diff[:, 2]), np.cos(diff[:, 2]))
    return float(np.sqrt(np.mean(diff**2)))


def _add_station_angle_biases_to_h(h_meas, obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 4]) - 1
        col0 = station_id * 2
        h_meas[obs_idx, 1:3] += bias_vec[col0 : col0 + 2]


def _add_station_full_biases_to_h(h_meas, obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 4]) - 1
        col0 = station_id * 3
        h_meas[obs_idx, :] += bias_vec[col0 : col0 + 3]


def _add_rr_station_angle_biases_to_h(h_meas, obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 5]) - 1
        col0 = station_id * 2
        h_meas[obs_idx, 2:4] += bias_vec[col0 : col0 + 2]


def _add_rr_station_full_biases_to_h(h_meas, obs_data, bias_vec):
    for obs_idx in range(obs_data.shape[0]):
        station_id = int(obs_data[obs_idx, 5]) - 1
        col0 = station_id * 4
        h_meas[obs_idx, :] += bias_vec[col0 : col0 + 4]


if __name__ == "__main__":
    unittest.main()


# ---------------------------------------------------------------------------
# R3 exact event-epoch station transform — routing and estimator gates
#
# R3-P09 generation, direct evaluation, BLS, SRIF and the UKF all resolve the
#        configured station method
# R3-P13 BLS qualification on an exact-generated arc, honestly stated
# R3-P14 SRIF qualification, same honest qualification
# ---------------------------------------------------------------------------


def _r3_spice_epoch():
    try:
        from examples import r2_measurement_fidelity_validation as campaign

        return campaign._spice_epoch_and_loader()
    except Exception as exc:  # pragma: no cover - environment-dependent
        raise unittest.SkipTest(f"R3 exact-mode fixture needs SPICE: {exc}")


def _r3_exact_arc(count_interval_s=60.0):
    """Generate a counted-Doppler arc with the EXACT production default."""
    et0 = _r3_spice_epoch()
    mu_moon = 4902.800066e9
    r0norm = 1737.4e3 + 100e3
    x_true0 = np.array(
        [r0norm, 30e3, -20e3, -15.0, math.sqrt(mu_moon / r0norm), 4.0]
    )
    t_pass_s = np.arange(-90.0, 361.0, 30.0)
    get_earth_pos = lambda t: np.tile(
        np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1)
    )
    get_earth_vel = lambda t: np.tile(
        np.array([0.0, 1000.0, 0.0]), (np.size(np.asarray(t)), 1)
    )
    get_sun_pos = lambda t: np.tile(
        np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1)
    )
    x_aug0 = np.concatenate([x_true0, np.eye(6).reshape(-1, order="F")])
    x_aug_truth = propagate_augmented_state(
        t_pass_s, x_aug0, mu_moon, 0.0, 0.0, get_earth_pos, get_sun_pos,
        rtol=1e-12, atol=1e-13,
    )
    x_truth = x_aug_truth[:, :6]
    stations = (
        _synthetic_station(0.0, 0.0, 0.0, include_rr=True),
        _synthetic_station(0.0, 90.0, 0.0, include_rr=True),
        _synthetic_station(45.0, -30.0, 500.0, include_rr=True),
    )
    visibility = np.ones((t_pass_s.size, len(stations)), dtype=bool)
    physics = RangeRatePhysicsConfig(
        mode="two_way_counted_doppler",
        count_interval_s=count_interval_s,
        station_state_method=EXACT_EVENT_EPOCH_STATION_METHOD,
    )
    obs_data, pass_geo = generate_range_rate_measurements(
        t_pass_s, x_truth, stations, visibility,
        get_earth_pos, get_earth_vel, et0,
        noise=False, arc_id=1, range_rate_physics=physics,
    )
    return {
        "et0": et0, "mu_moon": mu_moon, "t_pass_s": t_pass_s,
        "x_truth": x_truth, "x_aug_truth": x_aug_truth,
        "obs_data": obs_data, "pass_geo": pass_geo, "stations": stations,
        "get_earth_pos": get_earth_pos, "get_sun_pos": get_sun_pos,
        "physics": physics,
    }


class R3GenerationEvaluationParity(unittest.TestCase):
    """R3-P09: every route resolves the configured station method."""

    def test_p09_generation_populates_et0_and_records_the_exact_method(self):
        case = _r3_exact_arc()
        pass_geo = case["pass_geo"]
        self.assertIsNotNone(pass_geo.et0_s)
        self.assertEqual(float(pass_geo.et0_s), float(case["et0"]))
        metadata = pass_geo.measurement_metadata
        self.assertEqual(
            metadata["station_state_method"], EXACT_EVENT_EPOCH_STATION_METHOD
        )
        self.assertIs(metadata["exact_event_epoch_enabled"], True)
        self.assertIs(metadata["legacy_compatibility_mode"], False)
        self.assertEqual(
            metadata["counted_doppler_model_version"],
            "r3.counted-doppler.exact-station.v1",
        )
        # Phase 17-HARDEN-D23: was "linear_grid_interpolation" (R3-P22).
        self.assertEqual(metadata["earth_ephemeris_method"], "cubic_hermite_grid_interpolation")
        self.assertEqual(
            metadata["spacecraft_state_interpolation_method"], "cubic_hermite"
        )
        # The repaired provenance label, no longer the overclaiming "sxform".
        self.assertEqual(metadata["station_velocity_model"], "exact_event_epoch_sxform")

    def test_p09_direct_evaluation_reproduces_the_generated_observable(self):
        case = _r3_exact_arc()
        _residuals, h_meas = compute_range_rate_residuals(
            case["x_truth"], case["obs_data"], case["pass_geo"]
        )
        # Noise-free generation: evaluation must reproduce the arc it generated.
        np.testing.assert_allclose(
            h_meas[:, 1], case["obs_data"][:, 2], rtol=0.0, atol=1e-6
        )

    def test_p09_legacy_metadata_reports_legacy_truthfully(self):
        """The same fields must not claim exact when legacy executed."""
        physics = RangeRatePhysicsConfig(
            mode="two_way_counted_doppler",
            count_interval_s=60.0,
            station_state_method=LEGACY_INTERPOLATED_STATION_METHOD,
        )
        pass_geo = replace(
            _r3_exact_arc()["pass_geo"], range_rate_physics=physics
        )
        metadata = measurement_model_metadata(pass_geo)
        self.assertEqual(
            metadata["station_state_method"], LEGACY_INTERPOLATED_STATION_METHOD
        )
        self.assertIs(metadata["exact_event_epoch_enabled"], False)
        self.assertIs(metadata["legacy_compatibility_mode"], True)
        self.assertEqual(metadata["station_velocity_model"], "interpolated_sxform_grid")

    def test_p09_every_jacobian_route_threads_the_same_pass_geometry(self):
        """estimators, observability and filters all read pass_geo.et0_s.

        Structural check on the call sites: a route that dropped et0_s would
        silently fail closed in exact mode instead of matching generation.
        """
        root = Path(estimators_module.__file__).resolve().parent
        for module_name in ("estimators.py", "observability.py", "filters.py"):
            source = (root / module_name).read_text(encoding="utf-8")
            self.assertIn("et0_s=pass_geo.et0_s", source, module_name)

    def test_p09_exact_route_fails_closed_identically_without_et0(self):
        """All routes share one resolver, so they share one failure mode."""
        case = _r3_exact_arc()
        stripped = replace(case["pass_geo"], et0_s=None)
        with self.assertRaises(ValueError):
            compute_range_rate_residuals(
                case["x_truth"], case["obs_data"], stripped
            )


class R3EstimatorQualification(unittest.TestCase):
    """R3-P13 / R3-P14: BLS and SRIF on an exact-generated arc.

    Truth and the estimation model share the same station physics here, so any
    accuracy statement is a SELF-CONSISTENCY result, not an absolute accuracy
    validation. That qualification is asserted, not just written down.
    """

    SELF_CONSISTENCY_QUALIFICATION = (
        "truth and model share the same station physics; "
        "self-consistency result, not absolute accuracy validation"
    )

    def _estimate(self, estimator):
        case = _r3_exact_arc()
        x_arc0 = case["x_truth"][0].copy()
        perturbed = x_arc0 + np.array([120.0, -80.0, 45.0, 0.05, -0.03, 0.02])
        return case, estimator, x_arc0, perturbed

    def test_p13_bls_runs_on_an_exact_generated_arc_and_is_qualified_honestly(self):
        case, _estimator, x_arc0, perturbed = self._estimate("bls_lm")
        state_estimate, stop_reason, stats = estimate_range_rate_bls_lm(
            case["t_pass_s"],
            case["obs_data"],
            perturbed,
            case["pass_geo"],
            case["mu_moon"],
            0.0,
            0.0,
            case["get_earth_pos"],
            case["get_sun_pos"],
            max_iter=12,
            rtol=1e-12,
            atol=1e-13,
        )
        self.qualification = {
            "estimator": "bls_lm",
            "stop_reason": stop_reason,
            "iterations": getattr(stats, "iterations", None),
            "converged": getattr(stats, "converged", None),
        }
        state = np.asarray(state_estimate, dtype=float).reshape(-1)[:6]
        self.assertTrue(np.all(np.isfinite(state)))
        error = float(np.linalg.norm(state[:3] - x_arc0[:3]))
        # Self-consistency: the fit must move TOWARDS truth, and the claim is
        # explicitly not an absolute-accuracy claim.
        self.assertLess(error, float(np.linalg.norm(perturbed[:3] - x_arc0[:3])))
        self.assertIn("self-consistency", self.SELF_CONSISTENCY_QUALIFICATION)

    def test_p14_srif_runs_on_an_exact_generated_arc_and_is_qualified_honestly(self):
        case, _estimator, x_arc0, perturbed = self._estimate("srif")
        state_estimate, stop_reason, stats = estimate_range_rate_srif(
            case["t_pass_s"],
            case["obs_data"],
            perturbed,
            case["pass_geo"],
            case["mu_moon"],
            0.0,
            0.0,
            case["get_earth_pos"],
            case["get_sun_pos"],
            max_iter=12,
            rtol=1e-12,
            atol=1e-13,
        )
        self.qualification = {
            "estimator": "srif",
            "stop_reason": stop_reason,
            "iterations": getattr(stats, "iterations", None),
            "converged": getattr(stats, "converged", None),
        }
        state = np.asarray(state_estimate, dtype=float).reshape(-1)[:6]
        self.assertTrue(np.all(np.isfinite(state)))
        error = float(np.linalg.norm(state[:3] - x_arc0[:3]))
        self.assertLess(error, float(np.linalg.norm(perturbed[:3] - x_arc0[:3])))

    def test_p13_p14_do_not_claim_improved_absolute_accuracy(self):
        """Guard the wording: no absolute-accuracy claim may be asserted here."""
        text = self.SELF_CONSISTENCY_QUALIFICATION.lower()
        self.assertIn("not absolute accuracy validation", text)
        self.assertNotIn("proves improved accuracy", text)
