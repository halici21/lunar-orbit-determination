"""Run one Lunar OD scenario JSON config end-to-end.

Run from the project root:

    python python_port/examples/run_scenario_config.py python_port/results/my.scenario.json
    python python_port/examples/run_scenario_config.py config.json --dry-run
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from lunar_od.propagation_contract import model_options, truth_numerical_metadata
from lunar_od.scenario_config import force_runtime_kwargs

from lunar_od import (  # noqa: E402
    VisibilityConfig,
    build_measurement_arcs,
    load_scenario_config_json,
    load_spice_kernels,
    make_cold_start_bank,
    plot_scenario_comparison,
    perturb_moon_centered_ephemeris,
    propagate_truth_with_ephemeris,
    range_rate_stations,
    sample_j2000_to_itrf93_transforms,
    sample_moon_centered_ephemeris,
    scenario_config_summary,
    scenario_range_rate_physics_config,
    scenario_two_way_range_config,
    scenario_ukf_configs,
    thesis_network_by_name,
    thesis_seed_for,
    write_scenario_summary_csv,
)
from lunar_od.force_contract import scenario_result_force_fields  # noqa: E402
from lunar_od.reporting import write_force_model_manifest, write_numerical_profile_manifest  # noqa: E402
from lunar_od.force_contract import ephemeris_execution_contract  # noqa: E402
from lunar_od.ephemeris import MoonCenteredEphemeris  # noqa: E402
from lunar_od.run_provenance import (  # noqa: E402
    earth_orientation_record,
    furnished_kernels,
    run_provenance_record,
    write_run_provenance,
)
from lunar_od.scenario_config import scenario_earth_orientation_profile  # noqa: E402
from lunar_od.initial_orbit import (  # noqa: E402
    initial_state_mci_j2000,
    require_complete_initial_conditions,
)
from lunar_od.station_frames import require_measured_earth_orientation  # noqa: E402
from lunar_od.thesis_matrix import (  # noqa: E402
    THESIS_COLD_START_SIGMA_POS_M,
    THESIS_COLD_START_SIGMA_VEL_MPS,
    THESIS_EPHEMERIS_STEP_S,
    THESIS_MAX_GAP_S,
    THESIS_MIN_ELEVATION_DEG,
)

#: Ephemeris table length past the last truth epoch [s]. The estimators propagate with VODE Adams,
#: which steps past the requested epoch and interpolates back (up to 78 s past it, measured on the
#: default 4 h SRIF scenario on 2026-12-11), and MoonCenteredEphemeris refuses queries more than
#: 10 s outside its table. Same tail as the example reports of PR #154.
EPHEMERIS_TAIL_S = 3600.0


def main(argv=None) -> int:
    args = _parse_args(argv)
    config = load_scenario_config_json(args.config)
    # Single output-bundle owner for this CLI run: the override wins, otherwise
    # the config's own directory. The summary CSV, comparison PNG, AND the
    # force-model manifest all live here — the manifest owner is passed
    # explicitly so it can never split off into config.output_dir (R0B-F2/V03).
    output_dir = Path(args.output_dir or config.output_dir)
    summary_csv = output_dir / f"{config.name}_summary.csv"
    comparison_png = output_dir / f"{config.name}_comparison.png"

    print(scenario_config_summary(config))
    if args.dry_run:
        print(f"Would write {summary_csv}")
        print(f"Would write {comparison_png}")
        return 0

    scenario = run_configured_scenario(config, manifest_dir=output_dir)
    summary_csv = write_scenario_summary_csv([scenario], summary_csv)
    comparison_png = plot_scenario_comparison([scenario], comparison_png, title=config.name)
    print(f"Wrote {summary_csv}")
    print(f"Wrote {comparison_png}")
    return 0


def run_configured_scenario(
    config,
    *,
    earth_position_bias_m=(0.0, 0.0, 0.0),
    earth_velocity_bias_mps=(0.0, 0.0, 0.0),
    sun_position_bias_m=(0.0, 0.0, 0.0),
    measurement_seed: int | None = None,
    cold_start_seed: int | None = None,
    cold_start_scale: float = 1.0,
    truth_j2_moon: float | None = None,
    estimator_j2_moon: float | None = None,
    manifest_dir=None,
    desktop_options=None,
    artifact_callback=None,
    stage_callback=None,
    arc_callback=None,
    measurement_callback=None,
):
    # D4: stage_callback(stage, arc_count) marks the kernel, measurement, solve
    # and report stages; arc_callback goes to run_batch_arc_sequence. Both only
    # observe the run (desktop Koşu page); None leaves it unchanged.
    # D5b: measurement_callback(**geometry) sees the truth, the visibility mask and the
    # measurement arcs before the solve (desktop Senaryo geometry preview); it may stop
    # the run by raising. None leaves the run unchanged.
    # R0A runtime defense-in-depth: directly constructed ScenarioConfig objects
    # bypass loader validation, so the Earth-J2 fail-closed gate must also fire
    # here, before any file access, SPICE load, or propagation call.
    from lunar_od.scenario_config import (
        force_execution_spec_from_scenario_config,
        scenario_force_model_preflight,
        validate_official_earth_j2_support,
    )
    from lunar_od.force_contract import bind_spec_to_runtime

    validate_official_earth_j2_support(
        config.enable_earth_j2, context="run_configured_scenario"
    )
    # D5b: a scenario names its epoch and initial orbit together or not at all.
    require_complete_initial_conditions(config.epoch_utc, config.initial_orbit_moon_pa)
    # Stage A — configuration + accidental-mismatch parity, using config-derived
    # specs (default GM). Raises here (fixture read 0, SPICE 0, propagation 0)
    # on Earth-J2, unsupported harmonics, a missing mismatch reason, or an
    # undeclared truth/estimator physics difference.
    _stage_a_truth = force_execution_spec_from_scenario_config(config, j2_moon=truth_j2_moon)
    _stage_a_estimator = force_execution_spec_from_scenario_config(
        config, j2_moon=estimator_j2_moon
    )
    scenario_force_model_preflight(
        config,
        truth_spec=_stage_a_truth,
        estimator_spec=_stage_a_estimator,
        context="run_configured_scenario Stage A force-model preflight",
    )
    fixture_path = Path(__file__).resolve().parents[1] / "fixtures" / "spice_snapshots.json"
    if not fixture_path.is_file():
        raise FileNotFoundError(f"Fixture not found: {fixture_path}")

    fixture = json.loads(fixture_path.read_text(encoding="utf-8"))
    initial = fixture["initial_state"]
    epoch_utc = fixture["epoch_utc"] if config.epoch_utc is None else config.epoch_utc

    x0_mci = np.asarray(initial["state_mci_j2000_m_mps"], dtype=float)
    # WP1.2: GMs of the selected ephemeris generation, not the snapshot's gm_de431
    # (identical to it under the DE421 historical profile).
    from lunar_od.ephemeris_generation import gravitational_parameters

    mu_moon, mu_earth, mu_sun = gravitational_parameters()

    # Stage B — effective runtime binding. Rebuild the truth/estimator specs
    # from the EFFECTIVE generation GM (WP1.2; was the fixture's), finalize the
    # parity decision, and bit-bind each spec to the exact primitives handed to
    # the propagator. Runs after fixture read but before SPICE and any
    # propagation (R0B-V01).
    truth_spec = force_execution_spec_from_scenario_config(
        config,
        mu_moon_m3_s2=mu_moon,
        mu_earth_m3_s2=mu_earth,
        mu_sun_m3_s2=mu_sun,
        j2_moon=truth_j2_moon,
    )
    estimator_spec = force_execution_spec_from_scenario_config(
        config,
        mu_moon_m3_s2=mu_moon,
        mu_earth_m3_s2=mu_earth,
        mu_sun_m3_s2=mu_sun,
        j2_moon=estimator_j2_moon,
    )
    force_parity = scenario_force_model_preflight(
        config,
        mu_moon_m3_s2=mu_moon,
        mu_earth_m3_s2=mu_earth,
        mu_sun_m3_s2=mu_sun,
        truth_spec=truth_spec,
        estimator_spec=estimator_spec,
        context="run_configured_scenario Stage B force-model binding",
    )
    _truth_runtime = force_runtime_kwargs(truth_spec)
    _estimator_runtime = force_runtime_kwargs(estimator_spec)
    bind_spec_to_runtime(truth_spec, _truth_runtime, context="run_configured_scenario truth binding")
    bind_spec_to_runtime(
        estimator_spec, _estimator_runtime, context="run_configured_scenario estimator binding"
    )

    # WP1.6 (CFG-02): explicit keyword seeds (desktop, campaigns) win; otherwise
    # the scenario file's seeds are used, so a JSON file defines its noise draw.
    if measurement_seed is None:
        measurement_seed = config.measurement_seed
    if cold_start_seed is None:
        cold_start_seed = config.cold_start_seed
    effective_cold_start_seed = (
        int(cold_start_seed)
        if cold_start_seed is not None
        else thesis_seed_for(config.network, config.measurement_type)
    )
    t_eval_s = np.arange(0.0, config.duration_h * 3600.0 + config.sample_step_s, config.sample_step_s)
    options = desktop_options or {}
    ephem_step = options.get("ephemeris_step_s", THESIS_EPHEMERIS_STEP_S)
    t_ephem_s = np.arange(0.0, config.duration_h * 3600.0 + EPHEMERIS_TAIL_S + ephem_step, ephem_step)
    all_stations_by_name = {station.name: station for station in range_rate_stations()}
    network = thesis_network_by_name(config.network)
    stations = [all_stations_by_name[name] for name in network.station_names]

    import spiceypy as spice

    # F2 WP2.4: the scenario's Earth-orientation profile (None keeps the process default).
    earth_profile = scenario_earth_orientation_profile(config)
    _report_stage(stage_callback, "kernels", None)
    load_spice_kernels(earth_orientation=earth_profile)
    try:
        _report_stage(stage_callback, "measurements", None)
        et0 = float(spice.str2et(epoch_utc))
        if config.initial_orbit_moon_pa is not None:
            # D5b: elements in the rotating lunar PA frame at et0, turned into MCI J2000
            # with sxform and the truth GM (lunar_od.initial_orbit).
            x0_mci = initial_state_mci_j2000(
                config.initial_orbit_moon_pa, et0, _truth_runtime["mu_moon_m3_s2"]
            )
        earth_span = (et0, et0 + float(t_eval_s[-1]))
        if config.earth_orientation == "measured_only":
            require_measured_earth_orientation(earth_span)
        ephemeris = sample_moon_centered_ephemeris(et0, t_ephem_s)
        estimator_ephemeris = perturb_moon_centered_ephemeris(
            ephemeris,
            earth_position_bias_m=earth_position_bias_m,
            earth_velocity_bias_mps=earth_velocity_bias_mps,
            sun_position_bias_m=sun_position_bias_m,
        )
        x_j2000_to_itrf93 = sample_j2000_to_itrf93_transforms(et0, t_eval_s)
        truth = propagate_truth_with_ephemeris(
            t_eval_s,
            x0_mci,
            _truth_runtime["mu_moon_m3_s2"],
            _truth_runtime["mu_earth_m3_s2"],
            _truth_runtime["mu_sun_m3_s2"],
            ephemeris,
            rtol=config.rtol,
            atol=config.atol,
            j2_moon=_truth_runtime["j2_moon"],
            **model_options(_truth_runtime.get('srp'), config.propagation_profile),
        )
        visibility_config = VisibilityConfig(
            r_moon_mean_m=float(initial["r_moon_mean_m"]),
            earth_rotation_rad_s=7.292115e-5,
            epoch_utc=epoch_utc,
            min_elevation_deg=options.get("elevation_mask_deg", THESIS_MIN_ELEVATION_DEG),
        )
        from lunar_od import analyze_visibility_gap_with_transforms, run_batch_arc_sequence

        seg_starts, seg_ends, vis_mask_raw, _ = analyze_visibility_gap_with_transforms(
            t_eval_s,
            truth,
            stations,
            ephemeris.earth_position,
            x_j2000_to_itrf93,
            options.get("gap_threshold_s", THESIS_MAX_GAP_S),
            visibility_config,
        )
        if options.get("arc_mode") == "prescribed":
            from desktop_app.services.scenario_execution import planned_segments
            seg_starts, seg_ends = planned_segments(
                t_eval_s, options["arc_duration_h"], options["arc_stride_h"]
            )
        arcs = build_measurement_arcs(
            config.measurement_type,
            t_eval_s,
            truth,
            seg_starts,
            seg_ends,
            vis_mask_raw,
            stations,
            ephemeris.earth_position,
            ephemeris.earth_velocity,
            et0,
            noise=config.noise,
            rng=None if measurement_seed is None else np.random.default_rng(int(measurement_seed)),
            min_samples=options.get("min_visibility_samples", 4),
            range_rate_physics=scenario_range_rate_physics_config(config),
            two_way_range=(
                scenario_two_way_range_config(config)
                if config.measurement_type == "two_way_range"
                else None
            ),
            apply_light_time=config.apply_light_time,
            apply_stellar_aberration=config.apply_stellar_aberration,
            stellar_aberration_model=config.stellar_aberration_model,
            measurement_model_profile=config.measurement_model_profile,
            media_model=getattr(config, "media_model", "none"),
            companion_geometry=config.companion_geometry,
            jacobian_model=config.jacobian_model,
        )
        arcs = tuple(_with_estimator_ephemeris(arc, estimator_ephemeris) for arc in arcs)
        if options.get("max_arcs") is not None:
            arcs = arcs[:options["max_arcs"]]
        if measurement_callback is not None:
            measurement_callback(
                t_eval_s=t_eval_s, truth=truth, stations=tuple(stations),
                visibility_mask=vis_mask_raw, segments=(seg_starts, seg_ends),
                arcs=arcs, measurement_type=config.measurement_type, epoch_utc=epoch_utc,
            )
        if desktop_options is not None and not arcs:
            raise ValueError("Seçilen zaman, ağ ve yay ayarlarıyla ölçüm yayı oluşmadı.")
        _report_stage(stage_callback, "solve", len(arcs))
        cold_bank = make_cold_start_bank(
            len(arcs),
            THESIS_COLD_START_SIGMA_POS_M * float(cold_start_scale),
            THESIS_COLD_START_SIGMA_VEL_MPS * float(cold_start_scale),
            seed=effective_cold_start_seed,
        )
        ukf_transform_config, ukf_adaptive_config = scenario_ukf_configs(config)
        scenario_result = run_batch_arc_sequence(
            arcs,
            config.measurement_type,
            config.start_mode,
            config.estimator_type,
            _estimator_runtime["mu_moon_m3_s2"],
            _estimator_runtime["mu_earth_m3_s2"],
            _estimator_runtime["mu_sun_m3_s2"],
            estimator_ephemeris.earth_position,
            estimator_ephemeris.sun_position,
            cold_start_bank=cold_bank,
            bias_mode=config.bias_mode,
            initial_bias=_initial_bias(config, len(stations)),
            label=config.name,
            process_noise_covariance=config.ukf_acceleration_psd_m2_s3,
            max_iter=config.max_iter,
            # WP1.6 (CFG-05): the JSON values are honoured on every path (the
            # ScenarioConfig defaults equal the run_batch_arc_sequence defaults).
            bls_lambda0=config.bls_lambda0,
            tol_cost_stability=config.tol_cost_stability,
            rtol=config.rtol,
            atol=config.atol,
            ukf_transform_config=ukf_transform_config,
            ukf_adaptive_config=ukf_adaptive_config,
            ukf_covariance_form=config.ukf_covariance_form,
            ukf_process_noise_model=config.ukf_process_noise_model,
            ukf_auto_bias_constraints=config.ukf_auto_bias_constraints,
            ukf_bias_freeze_relative_information=config.ukf_bias_freeze_relative_information,
            ukf_bias_regularize_relative_information=config.ukf_bias_regularize_relative_information,
            ukf_bias_regularization_std=config.ukf_bias_regularization_std,
            ukf_initial_state_sigma=(THESIS_COLD_START_SIGMA_POS_M * float(cold_start_scale),
                                     THESIS_COLD_START_SIGMA_VEL_MPS * float(cold_start_scale)),
            j2_moon=_estimator_runtime["j2_moon"],
            **model_options(_estimator_runtime.get('srp'), config.propagation_profile),
            arc_callback=arc_callback,
        )
        _report_stage(stage_callback, "report", len(arcs))
        # Persist the canonical side manifest into the scenario output bundle and
        # attach the SAME provenance (fingerprints, manifest SHA from the actual
        # file bytes) to the result. The CSV never carries a manifest SHA that
        # was not written to disk (R0B-V03).
        manifest_output_dir = Path(manifest_dir) if manifest_dir is not None else Path(config.output_dir)
        manifest_path = manifest_output_dir / f"{config.name}_force_model_manifest.json"
        written_path = write_force_model_manifest(force_parity.manifest, manifest_path)
        written_sha = "sha256:" + hashlib.sha256(written_path.read_bytes()).hexdigest()
        if written_sha != force_parity.manifest_sha256:
            raise RuntimeError(
                "persisted force manifest SHA does not match the decision SHA "
                f"({written_sha} vs {force_parity.manifest_sha256})."
            )
        final_result = replace(scenario_result, **scenario_result_force_fields(force_parity))
        write_numerical_profile_manifest(
            truth_numerical_metadata(_truth_runtime.get('srp'),config.propagation_profile,config.rtol,config.atol),
            final_result,manifest_output_dir/f'{config.name}_numerical_profile.json')
        # WP1.6 (CFG-04/CFG-10): one provenance record per run, written while
        # the kernel pool is still furnished.
        write_run_provenance(
            run_provenance_record(
                config,
                measurement_seed=None if measurement_seed is None else int(measurement_seed),
                cold_start_seed=effective_cold_start_seed,
                kernels=furnished_kernels(),
                ephemeris_identities={
                    "truth": _ephemeris_identity(ephemeris),
                    "estimator": _ephemeris_identity(estimator_ephemeris),
                },
                run_options={
                    "ephemeris_step_s": float(ephem_step),
                    "ephemeris_tail_s": EPHEMERIS_TAIL_S,
                    "cold_start_scale": float(cold_start_scale),
                    "desktop_options": dict(options),
                    "epoch_utc": epoch_utc,
                    "initial_state_mci_j2000_m_mps": [float(value) for value in x0_mci],
                    "initial_state_source": (
                        "fixtures/spice_snapshots.json" if config.initial_orbit_moon_pa is None
                        else "initial_orbit_moon_pa"
                    ),
                },
                earth_orientation=earth_orientation_record(earth_profile, config.earth_orientation, earth_span),
            ),
            manifest_output_dir / f"{config.name}_run_provenance.json",
        )
        if artifact_callback is not None:
            artifact_callback(final_result, arcs, t_eval_s, truth, epoch_utc)
        return final_result
    finally:
        spice.kclear()


def _report_stage(stage_callback, stage: str, arc_count: int | None) -> None:
    if stage_callback is not None:
        stage_callback(stage, arc_count)


def _ephemeris_identity(ephemeris):
    """Sampled-ephemeris identity for the run provenance (DYN-10/CFG-04)."""
    if isinstance(ephemeris, MoonCenteredEphemeris):
        return ephemeris_execution_contract(ephemeris)
    return {"provider": f"unrecorded:{type(ephemeris).__name__}"}


def _with_estimator_ephemeris(arc, ephemeris):
    pass_geo = replace(
        arc.pass_geo,
        earth_pos_mci_m=np.asarray(ephemeris.earth_position(arc.pass_geo.t_s), dtype=float),
        earth_vel_mci_mps=np.asarray(ephemeris.earth_velocity(arc.pass_geo.t_s), dtype=float),
    )
    return replace(arc, pass_geo=pass_geo)


def _initial_bias(config, num_stations: int) -> np.ndarray:
    if config.bias_mode is None:
        return np.zeros(0, dtype=float)
    measurement_dim = 3 if config.measurement_type == "position" else 4
    if config.bias_mode == "global":
        return np.zeros(measurement_dim, dtype=float)
    if config.bias_mode == "station_angles":
        return np.zeros(2 * num_stations, dtype=float)
    if config.bias_mode == "station_full":
        return np.zeros(measurement_dim * num_stations, dtype=float)
    raise ValueError(f"Unsupported bias_mode: {config.bias_mode}")


def _parse_args(argv) -> argparse.Namespace:
    parser = argparse.ArgumentParser(description="Run one normalized Lunar OD scenario config.")
    parser.add_argument("config", help="Scenario JSON path.")
    parser.add_argument("--dry-run", action="store_true", help="Validate and print expected outputs without running OD.")
    parser.add_argument("--output-dir", help="Override the config output_dir.")
    return parser.parse_args(argv)


if __name__ == "__main__":
    raise SystemExit(main())
