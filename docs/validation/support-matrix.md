# Support and qualification matrix

Implementation support is narrower than a universal accuracy claim. Follow the
linked evidence for exact assumptions, profiles and external inputs. The
[project status](project-status.md) page lists the verdicts, the failed ones included.

A scenario file accepts three observation types (position, range-rate, two-way range) and three
estimators (BLS-LM, SRIF, SR-UKF). The desktop form offers the same estimators with position or
range-rate. *Library only* means that a Python program must call the module.

## Scenario and desktop paths

| Capability | Estimator / entry point | Inputs | Evidence and boundary |
|---|---|---|---|
| Geometric range / azimuth / elevation | BLS-LM, SRIF, SR-UKF | Synthetic geometry or configured ephemeris | [Batch tests](../../tests/test_estimators.py), [filter tests](../../tests/test_filters.py); [quickstart](../tutorials/quickstart.md) covers BLS-LM/SRIF only |
| One-way light time and stellar aberration for position observables | BLS-LM / SRIF; UKF position profiles rejected | Consistent receive/transmit history and frame/ephemeris inputs | [Jacobian model](../theory/one_way_light_time_jacobians.md), [runtime support gate](../../src/lunar_od/filters.py); profile-specific analytic/hybrid limits apply |
| Range-rate and counted Doppler | Batch / sequential paths subject to selected radiometric model | Matched count interval, event model, history and station-state method | [Counted-Doppler contract](../theory/two_way_counted_doppler.md), [filter implementation](../../src/lunar_od/filters.py); geometric rate and counted Doppler are different observables |
| Converged two-way range | BLS-LM / SRIF; UKF rejected | Pre/post-roll history, event-epoch station states, fixed delay | [Two-way range contract](../theory/two_way_range.md), [integration tests](../../tests/test_two_way_range_integration.py); not a complete operational DSN calibration model |
| Batch formal handoff (`formal`, `sqrt_formal`) | `formal`: BLS-LM / SRIF; `sqrt_formal`: SRIF only | The selected estimator solves the first arc; arcs 1 and 2 are handed over as one joint fit and one orbit-frame MAP fit solves every later arc. Process noise between arcs defaults to 0.01 m and 1e-6 m/s (1 sigma). Outlier rejection together with `two_way_range` or a measurement bias runs with a warning and is not qualified | [WP4.10-I3](../../studies/phase17/reports/wp4_10i3_formal_handoff.md): `QUALIFIED_FOR_PRODUCTION` on synthetic data with matched force models; single trials can still be overconfident. [Implementation](../../src/lunar_od/arc_handoff.py), [tests](../../tests/test_arc_handoff.py), [ADR 0002](../adr/0002-batch-formal-handoff-map-fit.md); the SR-UKF keeps its own `formal` handoff and rejects `sqrt_formal` |
| Barycentric two-way range and counted Doppler (light time, Shapiro delay, station interval time) | BLS-LM / SRIF; UKF rejected | `measurement_model_profile: two_way_light_time_ssb` or the `barycentric_dsn` Doppler model | [Light-time implementation](../../studies/phase17/reports/phase_c1i_light_time_implementation.md), [Orekit comparison](external_cross_validation.md): range passes, barycentric counted Doppler **fails** its limit |
| Media: delay of the barycentric two-way range, refraction of position elevations | BLS-LM / SRIF; UKF rejected | `media_model: default_climatology`; other values through the library | [Implementation](../../studies/phase17/reports/phase_c5i_media_implementation.md), [tests](../../tests/test_wp2_2_media_production.py); the climatology serves synthetic work, not real calibration |
| SPICE geometry, visibility and frames | Ephemeris / station pipeline | External documented SPICE kernels | [Windows data setup](../windows-quickstart.md), [frame tests](../../tests/test_frame_spice_validation.py); public data-free CI does not qualify every kernel-backed campaign |
| Solar radiation pressure and the propagation profile with shadow events | BLS-LM, SRIF, SR-UKF; off by default | `srp` and `propagation_profile` blocks of the scenario | [D2 report](../../studies/phase17/reports/phase_d2_propagation_consistency.md); cannonball model with a fixed coefficient |
| SRP solve-for and field-error studies | Study-specific paths | External gravity data plus each study's saved configuration | [Authoritative status](../../studies/phase17/reports/phase17_authoritative_status.md), [defect ledger](../../studies/phase17/reports/phase17_harden_defect_ledger.md); uncertainty values and superseded results must be checked there |
| Native desktop workspace | PyQt5 / Windows reference | Python 3.13.2, validated dependencies; kernels for scientific runs | [Public verification](verification.md), [desktop workflow](../../desktop_app/RESULT_WORKFLOW.md); process completion and estimator convergence are separate |
| Orbit files: CCSDS OEM, OPM and OCM (KVN) output with covariance | Library and desktop export | Moon-centred J2000 arc solutions with a recorded epoch | [Contract and limits](../tutorials/ccsds-odm.md); the reader covers only the written subset |
| Windows portable desktop | Bundled CPython / PyQt5 / scientific backend | Windows x64; writable extracted directory | [Portable qualification](../../tools/qualify_windows_portable.py), [release gate](../development/releases.md); imports, child processes, cancellation, tutorial and shutdown; external kernels remain separate |

## Library-only modules

| Capability | Module | Evidence and boundary |
|---|---|---|
| Extended Kalman filter, RTS smoother and iterated smoother | [`ekf`](../../src/lunar_od/ekf.py) | Position and range-rate only. [D3](../../studies/phase17/reports/phase_d3_ekf_rts_smoother.md), [D4-R](../../studies/phase17/reports/phase_d4_iterated_smoother.md), [stress matrix](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md) (Turkish): the single pass fails from a large prior; the iterated smoother holds up to 2 km on 4-hour arcs |
| Smoother for a finished SR-UKF run | [`sigma_point_smoother`](../../src/lunar_od/sigma_point_smoother.py) | [EU M6](eu-m6-sigma-point-smoother-2026-12-11.md) passes; the iterated smoother remains the recommended one |
| Dynamic model compensation | [`dmc`](../../src/lunar_od/dmc.py), [`dmc_batch`](../../src/lunar_od/dmc_batch.py) | [D5](../../studies/phase17/reports/phase_d5_dmc.md) not qualified, D5-R qualified at one noise level; no gain on the [real LRO arc](../../studies/phase17/reports/phase_f3_lro_dmc_smoother.md); no spherical harmonics |
| Noise estimation | [`noise_mle`](../../src/lunar_od/noise_mle.py), [`bias_process_fit`](../../src/lunar_od/bias_process_fit.py), [`student_t_dof`](../../src/lunar_od/student_t_dof.py) | Each passes or fails alone as the [studies index](../../studies/README.md) says; together they [fail](eu-noise-identification-2026-12-14.md) (Turkish) |
| GRAIL spherical harmonics | [`gravity_harmonics`](../../src/lunar_od/gravity_harmonics.py), [`gravity_model_loader`](../../src/lunar_od/gravity_model_loader.py) | Propagation and the two-way range BLS-LM; a scenario file that asks for them is rejected. [SHTOOLS comparison](../../studies/phase17/reports/wp5_2_external_l2.md) passes at degree 100 |
| Lunar tide, lunar radiation, Earth shadow, SRP light time | [`lunar_tide`](../../src/lunar_od/lunar_tide.py), [`lunar_radiation`](../../src/lunar_od/lunar_radiation.py), [`earth_shadow`](../../src/lunar_od/earth_shadow.py), [`srp_light_time`](../../src/lunar_od/srp_light_time.py) | Off by default. The tide and the current lunar radiation quadrature are qualified; the other two are not ([status](project-status.md#force-model-and-propagation)) |
| ΔDOR | [`delta_dor`](../../src/lunar_od/delta_dor.py) | [Tests](../../tests/test_delta_dor.py), [study](../../studies/phase17/reports/phase17_r1od_production_ddor_qualification.md); synthetic data only, no instrument calibration |
| Lunar landmarks in camera images | [`lunar_landmark_optical`](../../src/lunar_od/lunar_landmark_optical.py) | [Tests](../../tests/test_lunar_landmark_optical.py), [study](../../studies/phase17/reports/phase17_r1o_opt_production_optical_qualification.md); landmark identity and camera attitude are inputs, no lens distortion, spherical Moon |
| Tracking files: UTDF (LRO), DSN TRK-2-34 (Doppler phase and ramps), CCSDS TDM (KVN) | [`utdf`](../../src/lunar_od/utdf.py), [`trk234`](../../src/lunar_od/trk234.py), [`ccsds_tdm`](../../src/lunar_od/ccsds_tdm.py) | [UTDF](../../studies/phase17/reports/wp5_6_utdf_hardening.md) and [TRK-2-34](../../studies/phase17/reports/wp5_5_second_dataset.md): the reports name the failed reader gates; [TDM contract](../interfaces/ccsds-tdm.md) |

## Verification levels

- **Tutorial:** seeded, same-model synthetic recovery; no operational claim.
- **Public CI:** bounded regressions using committed fixtures with external data isolated.
- **Scientific tiers:** the [commit, pull-request and nightly tiers](../assurance/test-levels.md);
  the last two use SPICE kernels and gravity fields.
- **Research qualification:** the exact assumptions and recorded outcomes of each study.
- **External / operational validation:** not established by passing the above checks.

## Library platform matrix

[Library qualification](../../.github/workflows/library.yml) builds a wheel,
checks every package import outside the checkout, compares propagation with an
analytic circular orbit, checks dependency consistency and runs the
[kernel-independent regression tier](../../tools/run_library_checks.py).

| OS runner | Python versions | Scope |
|---|---|---|
| Ubuntu 24.04 x64 | 3.10, 3.11, 3.12, 3.13 | Scientific library wheel and data-free regressions |
| Windows Server 2022 x64 | 3.10, 3.11, 3.12, 3.13 | Scientific library wheel and data-free regressions |
| Windows desktop reference | 3.13.2 x64 | Pinned source/portable desktop checks |

The library matrix resolves dependencies compatible with each Python version;
it does not assert identical floating-point outputs across different dependency
versions. Four explicitly named integration cases that unconditionally load
external kernels belong to the `--with-kernels` tier, not the data-free matrix.
Other existing kernel-dependent cases may report explicit skips.
macOS and Python 3.14+ remain unqualified here. Package metadata's Python 3.10+
range does not expand this tested matrix or desktop qualification.

The [paired estimator experiment](../research/paired-benchmark.md) supplies a
separate bounded scientific comparison: 32 seeds per noise block, Level-0 truth,
matched priors and full failure/termination reporting. It does not qualify
external frames, real visibility or mission performance.
