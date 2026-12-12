# Interface control document (ICD)

V&V programme F8, WP8.3 ([document set](../assurance/document-set.md)). This document lists
the data interfaces of the `lunar_od` package: the files it reads, the files it writes, their
units, the time scale of every epoch field, and the frame/time contracts that hold inside the
package. It is a map. Where an existing document already holds the detail, this file links to
it and does not repeat it.

Rules for this document:

- Every entry cites the code (`module.py:line`, line numbers at `origin/main` `b74129a`,
  2026-12-12) or an existing document.
- `UNKNOWN` means the code and the documents do not state the value. Nothing here is
  guessed. Each `UNKNOWN` is listed again in [section 7](#7-unknown-entries).
- Internal units are SI (m, m/s, s, rad); conversion happens at the file boundary
  ([engineering rules, Units](../../.claude/rules/engineering-rules.md)).

## 1. Internal reference contracts

These contracts apply to every interface below. The detailed, test-locked statements are in
[`frame_transformations.md`](../theory/frame_transformations.md) and
[`frame_architecture_contracts_and_inconsistencies.md`](../theory/frame_architecture_contracts_and_inconsistencies.md).

| Item | Contract | Source |
|---|---|---|
| Absolute epoch `et0` | SPICE ET = TDB seconds past J2000.0 (2000-01-01T12:00:00 TDB) | [`frame_transformations.md` §6](../theory/frame_transformations.md#6-time-scales); `ccsds_odm.py` module docstring |
| Relative time `t_s` | Seconds past `et0` on the TDB scale; every SPICE call uses `et0 + t_s` | [`frame_transformations.md` §6](../theory/frame_transformations.md#6-time-scales); `relativistic_light_time.py` module docstring ("Epochs are seconds past `et0` (SPICE ET, i.e. TDB)") |
| Spacecraft state | `[x, y, z, vx, vy, vz]` in m and m/s, Moon-centred, SPICE `J2000` axes ("MCI") | [`frame_transformations.md` §1, §3](../theory/frame_transformations.md#3-frame-inventory) |
| Transform convention | target-from-source, left multiplication; `pxform(A, B, et)` / `sxform(A, B, et)` give `C_{B<-A}` / `X_{B<-A}` | [`frame_transformations.md` §1](../theory/frame_transformations.md#1-matrix-and-vector-convention-repository-wide) |
| Origin change | vector addition of an ephemeris offset in matching axes, never a rotation | [`frame_transformations.md` §2](../theory/frame_transformations.md#2-origin-versus-orientation) |
| Measurement epochs | receive tag `t_r`; spacecraft at transmit epoch for light-time profiles; per-model matrix | [`frame_transformations.md` §5](../theory/frame_transformations.md#5-epoch-contract-light-time--receive-tagged-paths); [architecture §6](../theory/frame_architecture_contracts_and_inconsistencies.md#6-measurement-model-epoch-matrix) |

### 1.1 Frames

| Code name | Origin | Axes | Source in code | Notes |
|---|---|---|---|---|
| `MCI` (`*_mci`) | Moon centre | SPICE `J2000` | `ephemeris.sample_moon_centered_ephemeris` (`ephemeris.py:207`) | Not a SPICE frame name. Written to CCSDS files as `CENTER_NAME = MOON`, `REF_FRAME = EME2000`; the SANA name `MCI` (Mars) is never written (`ccsds_odm.py` docstring). |
| `ECI` / `J2000` | Earth, Moon or SSB | SPICE `J2000` | [`frame_transformations.md` §3](../theory/frame_transformations.md#3-frame-inventory) | Same axes, different origins; the origin is named per use. |
| `ECEF` = `ITRF93` | Earth centre | SPICE `ITRF93` | `visibility.sample_j2000_to_itrf93_transforms` (`visibility.py:282`, `sxform("J2000", "ITRF93", et0 + t)`) | Earth orientation comes from a binary PCK pair whose load order is the `PREDICT` / `MEASURED` profile (`spice_loader.py:53-75`); per-epoch provenance in `station_frames.earth_orientation_provenance` (`station_frames.py:114`). |
| `SEZ` | station | South, East, Zenith (geodetic normal) | `geometry.ecef2sez_dcm` (`geometry.py:42`), `geometry.ecef2razel_sez` (`geometry.py:66`) | Azimuth clockwise from north in `[0, 2π)`, elevation in `[-π/2, π/2]`; [`frame_transformations.md` §7](../theory/frame_transformations.md#7-sez-and-azimuthelevation-conventions). |
| `MOON_PA_DE440` (default), `MOON_PA_DE421` | Moon centre | lunar principal axes | `lunar_frames.sample_moon_pa_rotations` (`lunar_frames.py:89`), `spice_loader.require_moon_pa_de440` (`spice_loader.py:154`) | Bare `MOON_PA` is refused: both realizations define the alias and it binds by load order (`scenario_config.py:106-110`, `spice_loader.py:77-85`). The gravity field and the default J2 axis use this frame (`lunar_j2_model.py` docstring). |
| legacy mean-pole frame | Moon centre | constant IAU 2006 mean pole | `dynamics._MCI_TO_MOON_BF` (`dynamics.py:101`) | Only with `lunar_j2_model = iau_mean_pole_legacy` (`lunar_j2_model.py` docstring). |
| legacy GST "ECEF" | Earth centre | z-rotation by GST | `visibility.analyze_visibility_gap` (`visibility.py:106`) | Diagnostic only, not production ([`frame_transformations.md` §10](../theory/frame_transformations.md#10-legacy-gst-visibility-path-not-production)). |
| `ITRF2020` station input | Earth centre | ITRF 2020 | `station_frames.itrf2020_to_itrf93` (`station_frames.py:46`) | Opt-in through `relativistic_light_time.displaced_station_state(coordinate_frame="ITRF2020")` (`relativistic_light_time.py:1091`). |

### 1.2 Time scales

| Conversion | Implementation | Notes |
|---|---|---|
| UTC string → ET (TDB) | `spice.str2et` with `naif0012.tls` | [`frame_transformations.md` §6](../theory/frame_transformations.md#6-time-scales) |
| UTC tags → TDB seconds past `et0` | `station_time.utc_to_tdb_seconds` (`station_time.py:239`) | TAI − UTC from the loaded leapseconds kernel, TT = TAI + 32.184 s, TDB = TT + ERFA `dtdb` port, optional topocentric terms at a `Site` (`station_time.py` docstring). |
| TDB − TT | `station_time.tdb_minus_tt` (`station_time.py:194`) | Fairhead–Bretagnon series (ERFA `eraDtdb` port). SPICE's one-term DELTET model differs by 12–16 µs (`station_time.py` docstring). |
| UTC → TAI (UTDF only) | `utdf.builtin_tai_minus_utc` (`utdf.py:257`) | Built-in table, valid until 2026-07-01; later epochs need a caller-supplied `tai_minus_utc`. |
| `.mat` ephemeris chain | `et0 = (first_jd_TDB − 2451545.0) × 86400` | [`frame_transformations.md` §6](../theory/frame_transformations.md#6-time-scales); `lunar_frames.py` docstring |

## 2. Inputs

### 2.1 Tracking data

| Format | Reader (file:line) | Epoch field and time scale | Units | Into estimator rows? |
|---|---|---|---|---|
| CCSDS TDM 503.0-B-2, KVN only | `ccsds_tdm.read_tdm` (`ccsds_tdm.py:330`), `parse_tdm` (`:340`) | per-segment `TIME_SYSTEM`: UTC, TAI, GPS, TT, TDB accepted; others refused. Converted to TDB seconds past `et0` by `tdm_epochs_to_tdb_seconds` (`ccsds_tdm.py:684`) | standard table 3-5 (RANGE in `RANGE_UNITS`, angles deg, Doppler km/s, frequencies Hz) | Yes: `tdm_ingestion.read_measurement_tdm` (`tdm_ingestion.py:28`). Full contract and refusals: [`ccsds-tdm.md`](../interfaces/ccsds-tdm.md). |
| Measurement CSV | `measurement_ingestion.read_measurement_csv` (`measurement_ingestion.py:26`) | column `t_s`: read as a float without a stated time scale (see section 7) | `range_m` m, `range_rate_mps` m/s, `az_rad`/`el_rad` rad; `station_id` one-based, or `station_name` with `station_names`; optional `arc_id` | Yes: `IngestedMeasurements.obs_data` (`measurement_ingestion.py:16`); column layouts `POSITION_COLUMNS` / `RANGE_RATE_COLUMNS` (`measurement_ingestion.py:22-23`). |
| UTDF (GSFC low-speed, 75-byte records) | `utdf.read_utdf` (`utdf.py:233`), `decode_record` (`:210`) | UTC receive tag: `year`, `seconds_of_year`, `microseconds` (`utdf.py:106-133`); `tai_seconds_past_j2000` = TAI seconds past 2000-01-01T12:00:00 TAI (`utdf.py:160`) | RTLT in 1/256 ns (`RTLT_UNIT_S`); transmit frequency in 10 Hz counts (`transmit_frequency_hz` in Hz); Doppler count raw 48-bit; `DopplerInterval.range_rate_mps` m/s (`utdf.py:296`) | No package ingestion. Study scripts under `studies/phase17/scripts/` build observations. Integrity checks: `record_reason_codes` (`utdf.py:277`), `check_doppler_counts` (`utdf.py:325`). |
| DSN TRK-2-34 (TNF) | `trk234.read_tnf` (`trk234.py:287`), `read_tnf_file` (`:311`) | `UtcTag` UTC (year, day of year, seconds of day; 86400.x = leap second) (`trk234.py:55`); `UtcTag.calendar()` feeds `station_time.utc_to_tdb_seconds` | phase in 2⁻³² cycle, exact integer (`TotalCountPhase`, `trk234.py:86`); ramp Hz and Hz/s (`RampRecord`, `:116`); Doppler count cycles, frequencies Hz (`DopplerCount`, `:131`) | No package ingestion; data types 6, 9, 17 decoded, others framed and skipped (module docstring). Requirement REQ-DATA-006. |
| DSN ODF (TRK-2-18) | `odf.read_odf` (`odf.py:151`), `read_odf_file` (`:181`) | seconds past 1950-01-01 00:00 UTC, integer + ms (orbit data) or 1e-9 s (ramps) (`odf.py` docstring, `OdfObservation` `:36`, `OdfRamp` `:72`) | observable in 1e-9 units of its data type (Hz for Doppler); count time in 0.01 s; delays in ns | No. Test oracle of the TRK-2-34 reader (module docstring). Units of non-Doppler observables: see section 7. |

Format errors: TDM raises `TDMFormatError` (`ccsds_tdm.py:135`); UTDF raises `UTDFFormatError`
(`utdf.py:101`); TRK-2-34 and ODF raise `exceptions.TrackingFileFormatError`.

### 2.2 Scenario configuration (JSON)

| Item | Contract | Source |
|---|---|---|
| Loader | `scenario_config.load_scenario_config_json` (`scenario_config.py:363`) → `scenario_config_from_mapping` (`:382`) → frozen `ScenarioConfig` (`:119`) | REQ-IO-003 |
| Unknown keys | refused with `ValueError` (`scenario_config.py:371-373`) | |
| Schema summary | `scenario_config_schema()` (`scenario_config.py:247`); allowed enumerations at `scenario_config.py:68-113` | |
| Normalized copy | `write_normalized_scenario_config` (`scenario_config.py:630`) | |
| Units | by field-name suffix: `duration_h` h; `sample_step_s`, `count_interval_s`, `station_clock_offset_s`, `transponder_delay_s`, `lunar_gravity_rotation_cadence_s` s; `uplink_frequency_hz` Hz; `ukf_acceleration_psd_m2_s3` m²/s³ | `ScenarioConfig` fields (`scenario_config.py:119-219`) |
| `station_clock_drift` | dimensionless rate: receive time `t + offset + drift × (t − clock_reference_time_s)` | `radiometrics._clock_corrected_receive_time` (`radiometrics.py:1355`) |
| `clock_reference_time_s` | seconds on the same axis as `t_s` (past `et0`, TDB) | `radiometrics.py:1359` |
| Frames named in the JSON | `lunar_gravity_frame` ∈ {`MOON_PA_DE421`, `MOON_PA_DE440`}, default `MOON_PA_DE440`; `earth_orientation` ∈ {null, `predict`, `measured`, `measured_only`} | `scenario_config.py:110-117` |
| Scenario epoch | **not a JSON field.** `examples/run_scenario_config.py` reads `epoch_utc` (UTC string, `2027-03-02 23:32:37`) and the initial state `state_mci_j2000_m_mps` from `fixtures/spice_snapshots.json`, then `et0 = spice.str2et(epoch_utc)` | `examples/run_scenario_config.py:132-140`, `:207` |
| Station coordinates | `config.Station`: `lat_deg`, `lon_deg` (geodetic WGS84), `alt_m`; converted once to ITRF93 Cartesian m by `geometry.geodetic_to_ecef_wgs84` (`geometry.py:12`) | `config.py:13-34`; [`frame_transformations.md` §9](../theory/frame_transformations.md#9-station-model) |
| DSN station catalogue | DSN 810-005 module 301 Rev. P, ITRF93 at epoch 2003.0 with plate velocity; `dsn_station(name, et_s, ...)` freezes the position at a TDB epoch | `dsn_stations.py:63`, `:88`; module docstring |

The scenario workflow is documented in the `lunar-od-scenario-config` skill and
[`quickstart.md`](../tutorials/quickstart.md).

### 2.3 Reference data files

| Input | Reader | Units and frame | Source |
|---|---|---|---|
| SPICE kernel set | `spice_loader.load_spice_kernels` (`spice_loader.py:233`); list in `_KERNEL_TEMPLATE` (`spice_loader.py:86`) | SPICE native km, km/s; converted to m, m/s at the call boundary. Planetary ephemeris DE440 default, DE421 selectable (`spice_loader.py:37-41`); GM kernel per generation (`:46-49`) | [`test-levels.md`](../assurance/test-levels.md) for the kernel source in CI; `tools/fetch_kernels.py` |
| Lunar gravity field (PDS SHADR `.tab`/`.sha`, ICGEM `.gfc`) | `gravity_model_loader.load_lunar_gravity_model` (`gravity_model_loader.py:369`) | SHADR native km and km³/s² → SI; fully normalized C̄/S̄; the file's own GM and R_ref are kept. Body frame: `ScenarioConfig.lunar_gravity_frame` | `gravity_model_loader.py` docstring; `scenario_config.scenario_lunar_gravity_model` (`scenario_config.py:777`) |

## 3. Outputs

| Output | Writer (file:line) | Epoch and time scale | Units and frame | Detail |
|---|---|---|---|---|
| CCSDS OEM (502.0-B-3, KVN) | `ccsds_odm.format_oem` (`ccsds_odm.py:383`), `write_oem` (`:434`), `oem_segment_from_filter_result` (`:442`) | `TIME_SYSTEM = TDB`; ET → calendar by exact rational arithmetic, `et_to_tdb_calendar` (`ccsds_odm.py:102`); elapsed `t_s` must be shifted by `et0_s` first | km, km/s; covariance km², km²/s, km²/s², lower triangle X…Z_DOT, 6×6 only; `CENTER_NAME = MOON`, `REF_FRAME = EME2000` (allowed frames `EME2000`, `ICRF`, `ccsds_odm.py:70`) | [`ccsds-odm.md`](../tutorials/ccsds-odm.md) |
| CCSDS OPM | `format_opm` (`ccsds_odm.py:472`), `write_opm` (`:514`) | as OEM | as OEM | [`ccsds-odm.md`](../tutorials/ccsds-odm.md) |
| CCSDS OCM (v3.0 only) | `ccsds_ocm.format_ocm` (`ccsds_ocm.py:152`), `write_ocm` (`:177`) | as OEM | `TRAJ_TYPE = CARTPV` km, km/s; `COV_TYPE = CARTPV`, `COV_ORDERING = LTM`; `COV_UNITS` not written | `ccsds_ocm.py` docstring; [`ccsds-odm.md`](../tutorials/ccsds-odm.md) |
| CCSDS TDM | `ccsds_tdm.write_tdm` (`ccsds_tdm.py:662`); rows → TDM `tdm_ingestion.ingested_to_tdm` (`tdm_ingestion.py:178`) | TDB time tags (`tdb_seconds_to_tdm_epoch`, `ccsds_tdm.py:718`) | km and deg, one-way `PATH = 1,2` | [`ccsds-tdm.md`](../interfaces/ccsds-tdm.md) |
| Scenario summary CSV (`<name>_summary.csv`) | `reporting.write_scenario_summary_csv` (`reporting.py:71`) | no epoch column; rows keyed by `scenario` and `arc_id` | units by column suffix (`_m`, `_mps`, `_s`); `ukf_elapsed_s` is wall-clock time (`filters.py:1248`). Columns without a unit: see section 7. Column segments R0B/R1/R3/R4 are append-only (`reporting.py:15-28`) | written by `examples/run_scenario_config.py:73-83` |
| Run provenance JSON (`<name>_run_provenance.json`) | `run_provenance.run_provenance_record` (`run_provenance.py:100`), `write_run_provenance` (`:134`) | records `epoch_utc` (UTC) in `run_options` (`examples/run_scenario_config.py:361`) | commit, dirty state, config SHA-256, seeds, kernels, ephemeris identities, package versions | REQ-SW-001 |
| Force-model manifest JSON | `reporting.write_force_model_manifest` (`reporting.py:30`) | — | canonical bytes, SHA-256 (`force_model_manifest_sha256`, `reporting.py:50`) | REQ-DYN-004 |
| Numerical profile JSON | `reporting.write_numerical_profile_manifest` (`reporting.py:55`) | — | — | REQ-DYN-005 |
| Visibility summary CSV | `reporting.write_visibility_summary_csv` (`reporting.py:421`) | `t_s` grid (seconds past `et0`) | — | |

## 4. Frame/time contracts at the interfaces

1. A file epoch enters the package as TDB seconds past `et0` and leaves it as a TDB calendar
   epoch. UTC appears only at the input boundary (TDM `UTC`, UTDF, TRK-2-34, ODF, scenario
   `epoch_utc`) and in the provenance record.
2. Spacecraft states cross the boundary as Moon-centred `J2000`-axis states in SI internally
   and as `CENTER_NAME = MOON`, `REF_FRAME = EME2000` in km in CCSDS files.
3. Station coordinates are ITRF93 Cartesian (the frame of SPICE Earth orientation). ITRF 2020
   input is moved to ITRF93 only through the opt-in Helmert path (`station_frames.py:46`).
4. Body-fixed lunar quantities name the realization explicitly (`MOON_PA_DE440` or
   `MOON_PA_DE421`).
5. The Earth-orientation profile (`PREDICT` / `MEASURED`) changes which PCK serves an epoch;
   `measured_only` fails closed on predicted orientation
   (`station_frames.require_measured_earth_orientation`, `station_frames.py:136`).
6. Light-time, aberration and event-epoch rules per observable are in
   [`frame_transformations.md` §5, §11](../theory/frame_transformations.md#5-epoch-contract-light-time--receive-tagged-paths),
   [`two_way_range.md`](../theory/two_way_range.md),
   [`two_way_counted_doppler.md`](../theory/two_way_counted_doppler.md) and
   [`one_way_light_time_jacobians.md`](../theory/one_way_light_time_jacobians.md).

## 5. Documentation mismatches found while writing this ICD

- [`frame_transformations.md` §9](../theory/frame_transformations.md#9-station-model) (2026-07)
  says there are no station displacement models. The code now has the IERS 2010 solid tide and
  the ITRF2020 → ITRF93 Helmert transformation, applied when the pass metadata carries
  `station_displacement` (`relativistic_light_time.py:1080-1083`, `:1091`). The statement
  still holds for the Moon-centred production profiles.
- `lunar_frames.py` docstring names only the DE421 PA kernel (`moon_pa_de421_1900-2050.bpc`);
  the default is now `MOON_PA_DE440` (`scenario_config.py:111`, `spice_loader.py:25-28`).

## 6. Verification of the interfaces

| Interface | Tests |
|---|---|
| TDM | `tests/test_ccsds_tdm_wp6_1.py` ([`ccsds-tdm.md`](../interfaces/ccsds-tdm.md#verification)) |
| OEM/OPM/OCM | REQ-IO-002 row of [`verification-matrix.csv`](../assurance/verification-matrix.csv) |
| Scenario JSON | REQ-IO-003 row of [`verification-matrix.csv`](../assurance/verification-matrix.csv) |
| UTDF, TRK-2-34/ODF | REQ-DATA-005, REQ-DATA-006 rows of [`verification-matrix.csv`](../assurance/verification-matrix.csv) |
| Frames | [`frame_transformations.md` §13](../theory/frame_transformations.md#13-verification-map) |

## 7. UNKNOWN entries

| # | Item | Why it is UNKNOWN |
|---|---|---|
| U1 | Time scale of the `t_s` column in a measurement CSV | `read_measurement_csv` stores the value without a stated scale or check. Downstream code treats `obs_data[:, 0]` as TDB seconds past `et0` (section 1), but the file contract does not say so. |
| U2 | Reference epoch `et0` of a measurement CSV | The CSV carries no epoch; the caller must supply the same `et0`. No field records it. |
| U3 | Units of ODF observables other than Doppler (for example range) | `odf.py` states "1e-9 units of its data type (Hz for Doppler)" only. |
| U4 | Unit of `final_cost` in the summary CSV | No unit or normalization is stated at `reporting.py` or at the estimator result. |
| U5 | Unit of `prior_bias_sigma_rss`, `posterior_bias_sigma_rss`, `prior_bias_rss_sigma`, `posterior_bias_rss_sigma` | Bias states mix units (m, rad, m/s, s by `bias_mode`); the RSS has no single unit. |
| U6 | Unit of `prior_state_rss_sigma`, `posterior_state_rss_sigma` | `diagnostics.py:433` takes the RSS over position (m) and velocity (m/s) sigmas together; the value has no single unit. |
| U7 | Units of the visibility summary CSV columns other than `t_s` | Not stated in `reporting.py:421`. |
| U8 | Time scale and frame of the desktop application's own export files | Outside `src/lunar_od`; not reviewed for this ICD. |
