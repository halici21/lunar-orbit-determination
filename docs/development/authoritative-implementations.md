# Authoritative implementations (WP7.7)

Status: 2026-12-12, `origin/main` at `b74129a` plus this change. Every claim below
cites the code (`file:line` under `src/lunar_od/` unless another root is named).
Line numbers drift; the function or constant name is the stable anchor. Anything
the code does not settle is marked **UNKNOWN**.

"Authoritative" means: the implementation that the production scenario path
(`scenarios.py`) and the estimators dispatch to. "Opt-in" means production code
that a configuration value must select. "Reference" and "study-only" code is never
reached from `scenarios.py`.

## Physical constants

| quantity | authoritative | other copies |
|---|---|---|
| speed of light, 299 792 458 m/s (SI, exact) | `constants.py:100` `SPEED_OF_LIGHT_M_S` | byte-frozen copies with the same value: `measurements.py:32`, `radiometrics.py:14`, `media.py:41`, `relativistic_light_time.py:44` (all `C_LIGHT_MPS`), `rf/link_budget.py:47`, `visibility.py:19` (`_SPEED_OF_LIGHT_MPS`), default argument `lunar_landmark_optical.py:456`. `tests/test_constants.py` asserts each equals the constant and that no new copy appears. |

The copies stay because their modules are protected (see
[repository-size-2026-12.md](repository-size-2026-12.md), section "Owner decisions").
`lunar_od.C_LIGHT_MPS` (`__init__.py:62`) re-exports the `measurements.py` copy.

## Measurement models

| observable | authoritative (default) | opt-in production alternatives | reference / study-only |
|---|---|---|---|
| Position (range, azimuth, elevation) | `measurements.generate_position_measurements` (`measurements.py:1627`), selected at `scenarios.py:365`. Profiles are listed at `measurements.py:36-46`. | One-way light time `measurements.solve_one_way_light_time` (`measurements.py:500`); stellar aberration `apply_stellar_aberration` (`measurements.py:1247`); SSB light-time profiles `one_way_light_time_ssb[_aberrated]` (`measurements.py:44-45`) through `_ssb_apparent_position_observable` (`measurements.py:1516`). | Numba twin `accelerated.position_observables` (`accelerated.py:373`) is called by `measurements.py` (import at `measurements.py:9`); it is an implementation detail, not a second model. |
| Range rate, instantaneous (one-way geometric) | `radiometrics.instantaneous_geometric_range_rate` (`radiometrics.py:752`); `RangeRatePhysicsConfig.mode` defaults to `"geometric_instantaneous"` (`radiometrics.py:138`). Generation: `measurements.generate_range_rate_measurements` (`measurements.py:1977`), selected at `scenarios.py:384`. | none | `accelerated.geometric_range_rate_observables` (`accelerated.py:392`), Numba twin. |
| One-way Doppler (light-time, counted) | **UNKNOWN / not implemented**: no `src/lunar_od` function models a one-way counted Doppler observable (grep for "one-way Doppler" finds none). | none | none |
| Two-way counted Doppler | `radiometrics.two_way_counted_doppler_observable` (`radiometrics.py:762`) with `counted_doppler_model = "single_bounce_exact_station"` (default, `radiometrics.py:71,89`); light time `solve_two_way_light_time` (`radiometrics.py:1109`); Jacobian `two_way_counted_doppler_initial_state_jacobian` (`radiometrics.py:879`). | `four_event_delay` (R4) dispatched at `radiometrics.py:805` to `two_way_counted_doppler.four_event_counted_doppler_observable` (`two_way_counted_doppler.py:316`); `barycentric_dsn` / `barycentric_dsn_media` (F2 WP2.1/2.2) dispatched at `radiometrics.py:790` to `counted_doppler_ssb.barycentric_counted_doppler_observable` (`counted_doppler_ssb.py:108`), whose physics is `relativistic_light_time.counted_doppler` (`relativistic_light_time.py:619`). Same dispatch for the Jacobian at `radiometrics.py:902,918`. | `two_way_counted_doppler_reference.py` (R2 models L/S/F): "deliberately outside the production measurement dispatch" (module docstring, lines 1-4). |
| Two-way counted Doppler from real tracking files | Readers, not models: `tnf_doppler.CountInterval.range_rate_mps` (`tnf_doppler.py:85`) for TRK-2-34 total-count phase, `utdf._range_rate` (`utdf.py:317`) for UTDF, `odf.read_odf` (`odf.py:151`) for ODF. | none | none |
| Two-way range | Moon-centred event chain `two_way_range.solve_two_way_range_events` (`two_way_range.py:265`), generated through `measurement_contracts.generate_two_way_range_measurements_checked`, selected at `scenarios.py:420`. | Profile `two_way_light_time_ssb` (SSB legs, Shapiro, TT interval) selected at `scenarios.py:400`: `relativistic_light_time.generate_two_way_range_measurements_ssb` (`relativistic_light_time.py:1134`), solver `solve_two_way` (`relativistic_light_time.py:396`); estimator routing at `estimators.py:2599-2612`. | none found in `src/` |
| Delta-DOR | `delta_dor.delta_dor_observable_s` (`delta_dor.py:367`) with `solve_common_transmit_event` (`delta_dor.py:244`), Moon-centred. | `relativistic_light_time.delta_dor_ssb` (`relativistic_light_time.py:971`), SSB and station time. | **UNKNOWN which is authoritative**: neither is wired into the `scenarios.py` measurement dispatch (`scenarios.py:365-421` covers position, range rate and two-way range only); the callers are tests and `studies/`. |
| Optical landmark light time | `lunar_landmark_optical.optical_one_way_light_time_s` (`lunar_landmark_optical.py:456`) | none | Phase 17-R1O-OPT study code. |
| Media (troposphere, ionosphere, refraction) | `media.MediaModel` (`media.py:166`); `scenarios.py` allows it only for position and the SSB two-way range profile (`scenarios.py:320-330`). | `barycentric_dsn_media` counted Doppler (`radiometrics.py:78`). | none |

## Light time

| model | where | used by |
|---|---|---|
| Newtonian, Moon-centred inertial frame | `measurements.solve_one_way_light_time` (`measurements.py:500`); `radiometrics.solve_two_way_light_time` (`radiometrics.py:1109`); `two_way_range.solve_two_way_range_events` (`two_way_range.py:265`); `delta_dor.solve_forward_one_way_light_time` (`delta_dor.py:158`) | the default profiles above |
| Barycentric (SSB legs, Sun/Earth Shapiro, TT or station-time interval) | `relativistic_light_time.LightTimeModel` (`relativistic_light_time.py:57`), `DSN_LIGHT_TIME_MODEL` (`relativistic_light_time.py:90`) | the opt-in `*_ssb` and `barycentric_dsn*` profiles |

## Ephemeris access

| item | authoritative | notes |
|---|---|---|
| Kernel set and planetary ephemeris choice | `spice_loader.load_spice_kernels` (`spice_loader.py:233`); `planetary_ephemeris` (`spice_loader.py:105`), default `DEFAULT_PLANETARY_EPHEMERIS = "DE440"` (`spice_loader.py:41`) | DE421 is the historical profile (`PLANETARY_EPHEMERIS_KERNELS`, `spice_loader.py:37`). |
| Kernel identity | `kernel_manifest.verify_kernels` (`kernel_manifest.py:108`) | SHA-256 check before loading. |
| Earth and Sun relative to the Moon (J2000) | `ephemeris.sample_moon_centered_ephemeris` (`ephemeris.py:207`; `spkpos`/`spkezr` calls at `ephemeris.py:229-231`) and `ephemeris.MoonCenteredEphemeris` (`ephemeris.py:104`) | `require_ephemeris_contract` (`ephemeris.py:51`) rejects a provider with a wrong epoch origin, frame, centre or unit. |
| Moon relative to the SSB | `relativistic_light_time.BarycentricEphemeris` (`relativistic_light_time.py:97`) | only for the opt-in SSB models. |
| GM values that go with the ephemeris | `ephemeris_generation.gravitational_parameters` (`ephemeris_generation.py:32`) | `constants.MU_*_M3S2` keep the historical gm_de431 values for frozen records (`constants.py:29-42`). |

## Frames and time

| transformation | authoritative | notes |
|---|---|---|
| J2000 to ITRF93 station state, counted Doppler | `radiometrics.make_exact_counted_doppler_station_state_provider` (`radiometrics.py:434`, `spice.sxform` at the event epoch) | default `EXACT_EVENT_EPOCH_STATION_METHOD` (`radiometrics.py:53`); the legacy interpolated grid (`radiometrics.py:48`) is opt-in. |
| J2000 to ITRF93 station state, two-way range | `two_way_range.make_exact_sxform_station_state_provider` (`two_way_range.py:134`) | Earth centre by cubic Hermite (module docstring). |
| J2000 to ITRF93 sampled grid (visibility) | `visibility.sample_j2000_to_itrf93_transforms` (`visibility.py:282`), consumed by `analyze_visibility_gap_with_transforms` (`visibility.py:177`) | callers: `desktop_app/controllers/*`, `examples/`. `analyze_visibility_gap` (`visibility.py:106`) uses the MATLAB Curtis GST port `calc_gst_curtis` (`visibility.py:32`); whether it is still authoritative anywhere is **UNKNOWN** (callers found: `tests/test_visibility.py`). |
| J2000 to MOON_PA (gravity field) | `lunar_frames.sample_moon_pa_rotations` (`lunar_frames.py:89`), `moon_pa_de440_rotation_at_et` (`lunar_frames.py:139`) | lunar J2 orientation model default `grail_pa_de440` (`lunar_j2_model.py:29`); `iau_mean_pole_legacy` with the constant `dynamics._MCI_TO_MOON_BF` (`dynamics.py:101`) is kept for frozen baselines. |
| ITRF2020 to ITRF93 station coordinates | `station_frames.itrf2020_to_itrf93` (`station_frames.py:46`) | |
| DSN station coordinates | `dsn_stations.dsn_station` (`dsn_stations.py:88`) | the rounded tables in `config.py` stay for synthetic baselines (module docstring). |
| ECEF to SEZ, range/azimuth/elevation | `geometry.ecef2sez_dcm` (`geometry.py:42`), `geometry.ecef2razel_sez` (`geometry.py:66`) | |
| UTC/TAI/TT/TDB, TDB-TT series | `station_time.utc_to_tdb_seconds` (`station_time.py:239`), `tdb_minus_tt` (`station_time.py:194`) | `spice_utc_chain_tdb_seconds` (`station_time.py:264`) is the SPICE DELTET chain. |

## Legacy and study-only code

| location | status |
|---|---|
| `legacy/` | earlier Tkinter and HTTP interfaces (`legacy/README.md`); no measurement or light-time model of its own (grep finds none). |
| `archive/` | byte-exact preserved snapshots (`archive/README.md`); "Nothing here is imported by the library". |
| `src/lunar_od/two_way_counted_doppler_reference.py` | R2 reference models, outside production dispatch (docstring). |
| `studies/phase17/scripts/` | study-only. Several scripts carry their own light-time or delta-DOR oracles, for example `phase_c1_light_time_survey.py` and `phase17_r1od_oracles.py`. Their file hashes are recorded in `docs/development/numerical-core/experiments.json`, so they are left unchanged. |
| `examples/r2_measurement_fidelity_validation.py` | R2/R3 protection gate; holds the protected-file hash tables. |
