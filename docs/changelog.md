# Changelog

## Unreleased

- `docs/source-files.json` records the 20 files that were read for the source links (address, size,
  SHA-256, part that was read), and `tools/source_files.py` compares local copies with it and lists the
  links without a second reader ([source metadata](development/source-metadata.md)).
- Tests: 38 comparisons with `pytest.approx` now state `abs=0.0`. Without it pytest accepts any absolute
  difference up to 1e-12, which was larger than the stated relative tolerance. In `tests/test_delta_dor.py`
  one compared value is 7e-13, so any result near zero passed; in `tests/test_srp_k_sensitivity.py` the
  values are near 3e-12, so an error of 30 % passed. All comparisons hold at the stated tolerance; no
  library code changes.
- Fix: `lunar_od.station_time.utc_to_tdb_seconds` and `spice_utc_chain_tdb_seconds` (and through them
  `lunar_od.ccsds_tdm` UTC epochs) now raise `ValueError` for an invalid calendar date, a clock time out of
  range or seconds of the day outside [0, 86401). Before, such a tag rolled over to another day without an
  error (2025-02-30 was read as 2025-03-02). Valid tags, leap seconds included, give the same results.
- Four more functions carry a source link ([source metadata](development/source-metadata.md)): the
  ODF reader and three UTC-to-TDB time functions. Results do not change.
- Eleven more functions carry a source link ([source metadata](development/source-metadata.md)):
  tropospheric and ionospheric delay, the ITRF2020 to ITRF93 transformation, TDB - TT, the lunar solid
  tide, the orbit-frame Jacobian and the chi-square tail. Results do not change.
- Documentation: `lunar_od.station_frames` cited the paper on the ITRF2020 plate motion model for the
  transformation parameters. The parameters come from the EPSG database through PROJ; the docstring now
  says so. The values were correct.
- Eight functions carry a machine-readable link to the equation or table they implement
  (`lunar_od._scimeta`, adapted from YKN; [source metadata](development/source-metadata.md)). The
  decorators attach metadata only; results do not change. `tools/export_references.py` derives the
  reference store from `docs/references.bib`.
- Documentation: the two-way Doppler equation of `lunar_od.tnf_doppler` is Moyer (2000) eq. 13-33 (it was
  marked `UNVERIFIED`); the data type 6 record of `lunar_od.trk234` is TRK-2-34 Table 3-16, not 3-11;
  `lunar_od.solid_tide` now names the equation numbers of the IERS chapter. The bibliography entry
  `nist_sp811_2008` had no closing brace and is repaired.
- Documentation: the [release procedure](development/releases.md#version-by-version) now says
  how `main` advances version by version: entries collect under `Unreleased`, the nightly tier
  passes on the commit that gets the tag, and the owner approves each publication. No change to
  `src/lunar_od`.

## 0.1.0-alpha.6 — 2026-12-16

- **Breaking (WP4.10-I3, owner-approved plan 2026-12-14, confirmation `QUALIFIED_FOR_PRODUCTION`
  2026-12-16):** the batch `formal` and `sqrt_formal` start modes use a new arc-to-arc handoff
  (`lunar_od.arc_handoff`, `lunar_od.arc_outliers`, `lunar_od.orbit_frame`). The former handoff was
  overconfident by orders of magnitude in NEES (WP4.10). The selected estimator still solves the
  first arc and its reported result does not change; `cold`, `hot` and every SR-UKF mode are
  unchanged. Differences for a caller:
  - every result of a later arc changes, and `formal` and `sqrt_formal` now give the same numbers;
  - arcs 1 and 2 are fitted together without a prior when they have at least two measurement
    components per unknown; arc 2 reports that fit at its own first epoch (`termination_detail`
    ends with `JOINT_FIT_WITH_ARC_1`) and arc 3 is the first arc with a prior. With fewer
    components a converged refit of arc 1 is handed to arc 2;
  - one maximum a posteriori fit in orbit-frame coordinates solves every later arc;
  - `process_noise_covariance=None` now means 0.01 m and 1e-6 m/s (1 sigma) between arcs; pass a
    6x6 zero matrix for no process noise;
  - the arc fits integrate at `min(rtol, 1e-11)` and `min(atol, 1e-12)`, the joint fit and every
    prior propagation at 1e-13 and 1e-14; the fits keep their own limit of 40 iterations;
  - a covariance that is not positive definite, and a joint fit or refit that does not converge,
    raise `arc_handoff.ArcHandoffError` with the arc number; the former code raised small
    eigenvalues to a floor;
  - with `robust_outlier_rejection=True` one truncated quadratic cost decides fit and rejections,
    also for `position`; a prior that the arc contradicts is dropped with a warning and
    `termination_detail` ends with `PRIOR_DROPPED`. Together with `two_way_range` or a measurement
    bias this option logs a warning: these two cases are not qualified;
  - `ScenarioResult.numerical_profile` gains `handoff_model` (`orbit_frame_map/3`),
    `handoff_first_arc`, `handoff_process_noise_covariance`, `handoff_rtol`, `handoff_atol`,
    `handoff_joint_rtol` and `handoff_joint_atol`.
  See [ADR 0002](adr/0002-batch-formal-handoff-map-fit.md) and the
  [report](../studies/phase17/reports/wp4_10i3_formal_handoff.md).
- Documentation: the README leads with the results. Four new figures show the LRO fit, the
  agreement with Orekit, the covariance handoff and the filter stress matrix.
  `tools/build_readme_figures.py` draws them from committed records, and
  `tools/check_repository.py` reports a figure whose record changed.
- Repository layout: 200 dated development records and their pictures moved to
  `docs/development/records/` and `docs/images/records/`. Their content did not change except for
  links. The [path manifest](development/path-migration.json) maps every old path, and the
  [repository guide](development/repository-layout.md) says where a new file goes.
- Documentation: a [project status](validation/project-status.md) page gives the branch and
  release, the test runs, the gate verdicts, the results and their limits, each with its
  source. The README opens with a short version of it and shows three more desktop pages. The
  [studies index](../studies/README.md) now lists C6, C7, F2b–F2q, F3–F3d, WP3.2 S2-B…D, WP5.1,
  WP5.5 and the joint noise study, and says which gates of C1-I…C5-I and D2 failed as computed
  before the owner accepted them. The [support matrix](validation/support-matrix.md) separates
  scenario paths from library-only modules. The test counts in
  [test levels and CI](assurance/test-levels.md) are current; that page no longer says that the
  required checks run every desktop test. New `.github/SECURITY.md` and
  `.github/CODE_OF_CONDUCT.md`. No change to `src/lunar_od`.
- Desktop D7: `docs/images/pages/` holds every page of the desktop at 1440 × 900 and 1024 ×
  700 on both palettes, and each whole page and tab on the dark one;
  `tests/test_desktop_page_captures.py` renders them again and compares each pixel (`python
  tools/capture_desktop_pages.py --check`, `--update`). The README, the desktop tutorial and
  the Windows guide use the current page names and pictures. Fixes that the captures showed:
  the orbit preview of Yörünge tasarımı starts still when motion is reduced; Çözüm and Arşiv
  show paths relative to the workspace folder (the full path is in the tooltip); plot axes
  keep the unit of their label instead of "(x0.001)"; in a high window the bottom drawer
  stays at the bottom; the scroll arrows of a narrow tab bar no longer cover tab names;
  messages name Çözüm and Koşu instead of earlier page names. Koşu shows its job folder and
  command relative to the workspace folder, and its log names the result file instead of
  printing the `LUNAR_OD_RESULT` JSON; Karşılaştır folds the chosen files while they load.
  `docs/media/desktop` holds a new walkthrough video of these pages. See
  `docs/development/records/desktop/desktop-screenshot-regression-d7_2026-12-15.md`.
- Desktop D6: Karşılaştır shows the trust header of A and B side by side and an alignment
  checklist: true trajectory, measurement model and schedule, visibility, noise seed,
  initial error and initial covariance. A row passes only when both runs recorded equal
  evidence; a missing record shows "Kayıt yok"; a difference is the declared variable only
  when no other recorded setting can cause it. Differences in code, packages and other
  settings are named beside the rows. The exported comparison report
  (`lunar-od-recorded-comparison-v1`) has a new key `alignment`, and `measurement_seed` is
  a new choice of "İncelenen değişken". Both Görünürlük tabs show a dimmed map and their action until a result exists. See
  `docs/development/records/desktop/desktop-comparison-visibility-d6_2026-12-15.md`.
- Test only: two tests of `tests/test_r2_measurement_fidelity.py` failed on hosted runners
  without AVX-512 (nightlies since 2026-12-04). The P04b comparison with model S no longer
  ranks errors below one rounding quantum, c ulp(rho) / (2 Tc) plus one ulp of the
  observable; the estimate-shift pin stays exact on the reference platform and is checked to
  1 % off it. `tests/reference_platform.py` also reports an `OPENBLAS_CORETYPE` override.
  No change to `src/lunar_od`.
- Test only: `test_dmc_batch_whitening` failed every recorded nightly (2026-12-04 to
  2026-12-14, 0.00108 or 0.00121 against a fixed 1e-3 sigma) because the Levenberg-Marquardt
  endpoint depends on the OpenBLAS CPU kernel. The endpoint bound is now the sum of the two
  fits' Gauss-Newton decrements, and the posterior covariances must agree to 1e-7 in sigma
  units. No change to `src/lunar_od`.
- `requirements/windows.txt` pins `pytest-qt` 4.5.0. Since the desktop stack is on `main`,
  43 desktop tests use its `qtbot` fixture; without it the desktop and nightly tiers end
  in errors.
- Re-frozen (owner-authorized 2026-12-15, single-branch merge): the desktop stack (D4, D5b)
  and the scenario-runner ephemeris tail (PR #172) both re-froze
  `examples/run_scenario_config.py`. They change different lines and merge into one file
  with no new edits (`af07cf5d...` + `978c82ce...` -> `2603b339...`); both identities stay
  in `refrozen_history_sha256` and in the R2 gate tables.
- Re-frozen (owner-authorized 2026-12-14, desktop D5b): a scenario config may name its
  own `epoch_utc` (UTC, `YYYY-MM-DD HH:MM:SS`) and `initial_orbit_moon_pa`: Keplerian
  elements of the state in a rotating lunar principal-axes frame (`MOON_PA_DE440` by
  default, or `MOON_PA_DE421`) at that epoch, the convention of
  `fixtures/spice_snapshots.json`. Both or neither; without them the fixture's epoch and
  state are used and every result is bit-identical. `run_configured_scenario` turns the
  elements into the MCI J2000 state with SPICE `sxform` and the truth GM (new
  `src/lunar_od/initial_orbit.py`, Vallado 2013 Algorithm 10). `run_configured_scenario`
  also takes `measurement_callback` (default `None`): it sees the truth, the visibility
  mask and the measurement arcs before the solve and may stop the run (the Senaryo
  geometry preview, `desktop_app/services/scenario_geometry.py`). New identities of
  `src/lunar_od/scenario_config.py` and `examples/run_scenario_config.py` in
  `docs/development/path-migration.json` and the R2 protection gate.
- The run provenance (`*_run_provenance.json`) records `run_options.initial_state_mci_j2000_m_mps`
  and `run_options.initial_state_source` for every scenario run.
- `tests/test_desktop_bridge_provenance.py` expected the bridge identity of the 2026-11-08
  consolidation; the D4 re-freeze had moved it. It now expects the D5b identity and keeps
  D4 recorded.
- Desktop D5b: the Senaryo form has the fields `epoch_utc` and `initial_orbit` (both
  `null` by default) and submits them as the config's `epoch_utc` and
  `initial_orbit_moon_pa` only when set. The `form` object of `job.json` and
  `submission.json` therefore has two more keys; archived forms without them load with
  both `null` (`FORM_FIELDS_ADDED_AFTER_ARCHIVES`). The "Yörünge ve epok" step has an
  editable UTC epoch and a "Fikstüre dön" button; the orbit designer has "Senaryoya
  gönder". `desktop_app/environment_probe.py` takes `--epoch-utc`, and the pre-run check
  samples the kernels from the form's epoch. New `units.km_to_m`, `units.deg_to_rad`,
  `units.rad_to_deg` (NIST SP 811 Table 6).
- Desktop D5b: "Geometri önizlemesi" on the Senaryo preview column computes, in its own
  process (`desktop_app/geometry_probe.py`), the form's truth orbit (3D), the station
  contact plan and the measurement rows per station, from the runner's own measurement
  stage; it solves nothing. `StoredOrbit` takes an optional `title`.

- Senaryo two-column layout and live preview (D5): four steps (Yörünge ve epok,
  İstasyonlar ve ölçümler, Kuvvet modeli, Kestirici) on the left; on the right a live
  preview with form validation, epoch (UTC), frame, initial-state source, seeds, the
  truth force-model terms and fingerprint, and the planned arc windows. An invalid form
  blocks `Koşuyu başlat` and names the field; a SPICE error shows an ErrorPanel with an
  Ayarlar › Ortam button. See `docs/development/records/desktop/desktop-scenario-preview-d5_2026-12-14.md`.
- **Breaking (desktop):** the Senaryo JSON preview is the submission document
  `lunar-od-desktop-submission-v1` (`schema`, `config`, `options`, `form`). It is
  byte-identical to the new `submission.json` that `prepare_desktop_job` writes into each
  job folder; before, the preview showed the form alone. `Kaydet…` and `Aç…` still use
  the form, so `Aç…` refuses a document copied with `Kopyala` and names its fields.
- **Breaking (desktop):** `execution_payload` checks the 250 000 planned-window limit on
  the runner's grid end, as `planned_segments` does, not on the duration alone;
  `submission_text` refuses text that UTF-8 cannot write; the preview refuses a
  prescribed plan in which no window can become an arc. The runner refused all three
  later.
- New `src/lunar_od/units.py` (common layer): `m_to_km`, `h_to_s`, `days_to_h` and
  `days_to_s`, tested against NIST SP 811 (2008), section 4.3, Table 5 and section 5.1.1,
  Table 6 (`nist_sp811_2008` in `docs/references.bib`).
- Desktop preflight: the SPICE check of the environment probe failed on every machine
  since WP7.4 (a relative import in the path-loaded `spice_loader.py`), so
  `Koşuyu başlat` always opened Ayarlar. It now uses the package loader with its
  manifest check. A kernel file missing from an existing folder is reported as
  "Dosya eksik" instead of the OS text.
- Koşu stages and live arc chart (D4): a scenario job prints `LUNAR_OD_STAGE` events
  (`desktop_app/services/run_stages.py`); the Koşu page shows kernel yükleme → ölçüm
  üretimi → yay çözümü i/N → rapor and one point per finished arc (BLS-LM and SRIF
  final cost on a log axis, SR-UKF normalized mean NIS against its expected 1). A
  failed or cancelled job names the stage it stopped in and lists the files it left;
  "Sonucu aç" is "Çözümü aç". See `docs/development/records/desktop/desktop-run-stages-d4_2026-12-12.md`.
- Re-frozen (owner-authorized 2026-12-12): `lunar_od.scenarios.run_batch_arc_sequence`
  takes an optional `arc_callback(arc_index, arc_count, arc_result)`, called after each
  serial arc and refused with `parallel=True`; `examples/run_scenario_config.py`
  `run_configured_scenario` takes optional `stage_callback(stage, arc_count)` and
  `arc_callback`. Without them every result is bit-identical. New identities in
  `docs/development/path-migration.json` and the R2 protection gate.
- Çözüm trust panel (D3): a header with the 3σ position uncertainty and four status
  tiles (residual RMS, convergence, average NIS against its 95 % χ² interval, position
  error), the tabs Artıklar, Tutarlılık, Yakınsama and Ürünler, and a provenance strip.
  Optional `<run>_convergence.csv` and `<run>_pass_residuals.csv` evidence files;
  `tools/export_lro_console_record.py` writes the F2p LRO fit as a desktop record
  (`docs/media/desktop/data/lro_f2p_s1/`). See
  `docs/development/records/desktop/desktop-trust-panel-d3_2026-12-12.md`.
- **Breaking (desktop):** the Çözüm tab "Grafikler" is "Hata ve kovaryans"; Kayıtlar
  moved after Yörünge. `services.run_details.inspect_run` adds `trust_records`. A
  saved workspace session stores the tab index, so a session saved before this change
  reopens on another Çözüm tab.
- Desktop motion (M1): the bottom drawer slides, a sidebar bar glides to the highlighted
  entry, the context bar fades in on a new run, and running states breathe; 150-200 ms,
  deceleration easing. Ayarlar › Görünüm › Hareket (system / on / off) and
  `LUNAR_OD_MOTION` switch it; the Windows animation setting is followed and an
  unreadable setting turns motion off. Softer radii. Tests run with motion off. See
  `docs/development/records/desktop/desktop-motion-m1_2026-12-12.md`.
- Test evidence: `tools/run_tier.py desktop` (kernel-free offscreen Qt tests); every tier
  run records its tier and level counts in `results/test_runs/`; the desktop Arşiv ›
  Test koşuları tab shows each tier's latest verdict (↺ Eski after three days, on another
  commit or with uncommitted changes) and runs a tier on Koşu. New one- and two-arc record
  tests. See `docs/development/records/desktop/desktop-test-evidence_2026-12-12.md`.
- Desktop shell (D2): workflow sidebar (Akış, Araçlar, Ayarlar), `Alt+1…8` remapped
  to the sidebar order, Karşılaştır entry, two-tab Görünürlük with the orbit designer
  as its own entry, run context bar and the shared "Günlük · Mesajlar · Tanılama"
  drawer. See `docs/development/records/desktop/desktop-shell-d2_2026-12-12.md`.
- **Breaking (desktop):** `app._NAV`, `_PRIMARY_NAV`, `_TOOL_NAV`, `_WORKSPACE_NAV`,
  `_TITLES` and `_VISIBILITY_ROUTES` are removed; the sidebar model is
  `desktop_app/services/navigation.py`. `VisibilityWorkspaceController.tabs` has two
  tabs; use `show_tab(2)` and `view_changed` for the orbit designer view.
- Desktop (design brief D1): `styles/tokens.py` adds the status tokens (glyph, word, colour per palette; every colour
  meets WCAG 2.2 4.5:1 on its palette grounds), the type scale and spacing; `widgets/status_pill.py`,
  `widgets/readouts.py` (`HeroValue`, `MetricTile`), `widgets/states.py` (`EmptyState`, `ErrorPanel`) and
  `widgets/time_plot.py` (`TimePlot` on a UTC axis with a ±n·σ band, rejected-point markers and a shared
  `TimeCursorGroup`). No page uses them yet; D3–D5 adopt them.
- **Breaking (desktop):** the `modern`, `gece` and `orchid` palettes are retired (decision K2); `workspace` (dark,
  default) and `workspace_light` remain. A saved retired choice loads the default and the Settings page says so.
  `styles.appearance.apply_palette` now raises `ValueError` for an unknown palette name instead of falling back.
- **Fix: eight SPICE example reports run again.** `formal_handoff_report.py`,
  `formal_bias_handoff_report.py`, `formal_handoff_process_noise_report.py`,
  `long_visibility_od_report.py`, `long_visibility_rr_od_report.py`,
  `long_visibility_rr_noise_bias_report.py`, `thesis_factorial_report.py` and
  `real_visibility_bls_ukf_matrix.py` sampled the ephemeris only up to the last truth
  epoch and stopped with `EphemerisCoverageError` when VODE Adams stepped past it. They
  now sample one hour further. They also find `fixtures/` and write `results/` from the
  script's location, so they run from the repository root. The coverage check in
  `lunar_od.ephemeris` is unchanged.
- **Fix: the scenario runner and desktop bridge run the default SRIF scenario again.**
  `examples/run_scenario_config.py` sampled the ephemeris only up to the last truth
  epoch. The estimators' VODE Adams propagation stepped up to 78 s past it, so the
  default 4 h scenario with SRIF (and UKF, and BLS-LM range-rate cold start) stopped
  with `EphemerisCoverageError`; one BLS-LM case sometimes wrote results after the
  error was swallowed inside the integrator. The runner now samples the ephemeris
  3600 s further and records `ephemeris_tail_s` in its run provenance. Truth and
  measurements do not change; the last arc's BLS-LM estimate moves by at most 1e-5 m.
  Owner-authorized re-freeze `511641de...` -> `978c82ce...`. The coverage check in
  `lunar_od.ephemeris` is unchanged.

- **Fix: two-way Doppler examples keep their SPICE kernels.**
  `compare_range_rate_physics.py`, `quick_two_way_spice_campaign.py`,
  `two_way_doppler_bls_ukf_comparison.py` and `bls_7day_ablation_appendix.py` unloaded the
  kernels before the two-way Doppler residuals were evaluated, which need the ITRF93 station
  states, and stopped with `StationStateEvaluationError` (`SPICE(FRAMEDATANOTFOUND)`). They
  now unload the kernels after the last evaluation. `quick_two_way_spice_campaign.py` and
  `two_way_doppler_bls_ukf_comparison.py` with `--max-arcs 100` then raised
  `EphemerisCoverageError`; they now sample the ephemeris one hour past the last truth epoch.
  Their default-argument summary CSVs do not change.
- **Fix: examples run from the repository root.** Sixteen examples looked for
  `python_port/fixtures` and wrote `python_port/results` below the working directory. They
  now resolve `fixtures/` and `results/` from the script's location. `run_all_experiments.py`
  runs `<repository>/examples/<script>` from the repository root in a checkout of any name,
  and lists its expected outputs relative to the repository root. **Breaking:** its
  `run_experiments` takes `repo_root` instead of `project_root`.
- Tests: two EU M7 cases of `tests/test_sqrt_update.py::test_qr_update_removes_the_downdate_digit_loss_of_eu_m7`
  changed (`wide_250` -> `wide_194`, `project_43` -> `project_35`). The downdate error is round-off and depends on the
  OpenBLAS kernel the CPU selects: `wide_250` gave 1.07e-6 with SkylakeX but 2.35e-7 with Haswell/Zen, so its 1e-6
  precondition failed on some CI runners. Every case now keeps a downdate error of at least 5e-6 with each of eight
  kernels; the criterion and the threshold are unchanged (owner-approved, docs/assurance/amendment-log.md).
- `kalman_conditioning` takes `covariance_update` (`"downdate"` default, unchanged; `"qr"`) and `ukf_conditioning`
  takes the run's `config`. The `"qr"` estimate is the running maximum of `max(prediction_loss(P+), eps sqrt(rho))`
  from the stored covariances; before, every SR-UKF run was judged by the downdate rule `eps rho`, which on the 700
  EU M7b cases gives 173 false alarms for QR runs (new estimate: 0 missed, 0 false; report-only replay,
  docs/validation/eu-m7-qr-conditioning-2026-12-13.md). A QR run judged without its config keeps the old estimate.
- `tools/run_tier.py` and `tools/run_public_checks.py` set the pytest child's `PYTHONPATH` to this checkout's `src`
  instead of removing it. Without it, `import lunar_od` resolved to the checkout pip-installed (editable) in the
  virtual environment, so a run in a linked worktree that shares a venv tested another checkout's source. An
  inherited `PYTHONPATH` is still discarded. Each runner builds the environment in a new `child_environment`
  function; tier selections, the public test list and the data isolation are unchanged. CI installs the same
  checkout, so there the same code is tested.
- `lunar_od.lunar_radiation`: the cap quadrature takes its azimuth axis from the Sun direction projected on the
  nadir tangent plane, not from a fixed seed axis that switched at `|z_x| = 0.9`. The old switch made the sum jump
  by up to 4.5e-4 of the acceleration. `LunarRadiationOptions` now defaults to 120 x 144 nodes (was 60 x 72). The
  worst error against the adaptive cap integral falls from 6.8e-4 to 9.0e-5, the 6-, 42- and 48-state paths now
  agree to 3.3e-6 m (L_G6 passes), and a call costs about 4x more (estimate). The acceleration with LRP on changes
  by up to about 7e-4 relative (estimate from the two errors); paths with LRP off do not change (WP3.2 S2-B/S2-D).
- `filters.py` EU M7 stage 2 (owner-authorised re-freeze `2115361d...` -> `53f6955e...`): new opt-in
  `UnscentedTransformConfig.covariance_update`. `"downdate"` (default) is bitwise unchanged; `"qr"` forms the SR-UKF
  posterior factor by one QR of the sigma-point array (`lunar_od.sqrt_update.qr_measurement_update`) instead of `m`
  rank-one Cholesky downdates. On the 212 EU M7 H1 cases its error is at most 1.2e-4 of the downdate error (median
  6.4e-6). It raises `SquareRootUpdateError` (a `LunarODError` and `numpy.linalg.LinAlgError`) instead of
  re-factoring when an intermediate is not positive definite or the sigma points do not reproduce the prior.
  `ukf_update` (standard form) refuses `"qr"`.
- `filters.py` EU M8 follow-up (owner-authorised re-freeze `1b5a0c48...` -> `2115361d...`):
  - `chi_square_nis_gate(dimension, sigma=...)` now takes the quantile from the upper tail `erfc(sigma / sqrt 2)`
    (`tail_probability.chi2_quantile_from_sigma`): accurate to 20 sigma, no refusal from 8.26 sigma. At 3 sigma the
    gate moves by 3 to 9 ulp (dimensions 1, 2, 3, 6) and is now within 1.5 ulp of the mpmath value. The
    `probability=` path is unchanged.
  - **Behaviour change:** `_cholupdate_lower` raises `numpy.linalg.LinAlgError` for non-finite input and for a zero
    diagonal of the factor instead of returning NaN or wrong finite values. Inside the SR-UKF such a factor now takes
    the existing re-factorisation fallback (with its logged warning); a non-finite covariance still ends non-finite,
    as `assess_ukf_operational_stability` reports. Factors with entries from 1e-300 to 1e300 are rescaled by a power
    of two (EU M8 D1-D5). Results for finite factors with entries in [2^-500, 2^500] are bitwise unchanged.
  - New opt-in `UKFAdaptiveConfig.robust_weight_covariance`: `"innovation"` (default, unchanged) normalises the robust
    weight by `S`, `"measurement"` by `R` (EU M4 finding 3: for range rate `S` is about 57 `R`, so outliers are nearly
    invisible against `S`). With `"measurement"` inliers are also down-weighted while `S` is much larger than `R`.
- `docs/assurance/proof-to-code.md` maps seven Kalman update theorems machine-checked in Lean 4 + Mathlib (project
  `lean_spec`: Joseph form equals the standard form and stays positive semidefinite for any gain, the information
  form (Woodbury), and convergence of the scalar Riccati recursion) to `ekf.ekf_update` and
  `information_spectrum.information_spectrum`; `tests/test_kalman_lean.py` checks that the code computes the same
  expressions (ADR 0001, M9).
- `estimators._equilibrated_condition` (design or factor input) no longer overflows for columns scaled beyond
  about 1e154 or loses digits below about 1e-154: such columns are first scaled by a power of two, so designs
  scaled 1e-300 to 1e300 give the unit-scale condition number instead of `(inf, 0)` (EU M8 defect D6). Other
  inputs give bit-identical results. `estimators.py` re-frozen `96d7cab7…` -> `d5b51aa6…` (owner-authorized).
- **Breaking (positional construction only):** `LjungBoxDiagnostics` gains `log_p_value`, the natural-log
  p-value from `tail_probability.chi2_log_sf`, placed after `p_value`. It stays finite where `p_value` underflows
  to 0 (AR(1) n 2000, phi 0.99: `p_value` 0, `log_p_value` -9059.6). `p_value` is unchanged bit for bit.
  `diagnostics.py` re-frozen `56b109e6…` -> `0cb17628…` (owner-authorized).
- **Breaking (WP7.7):** `lunar_od.tnf_doppler.C_LIGHT_MPS` and `lunar_od.utdf.C_LIGHT_MPS` are removed;
  `tnf_doppler`, `utdf` and `counted_doppler_ssb` take the speed of light from
  `lunar_od.constants.SPEED_OF_LIGHT_M_S` (same value, 299792458 m/s; results are bitwise unchanged).
  Tests, examples and the unrecorded study scripts (`wp2_4_s4_measure`, `wp2_6_*`, `wp2_7_survey`,
  `wp5_5_*`) import it too. Seven copies stay in byte-frozen modules under a drift guard in
  `tests/test_constants.py`, which also fails if a new literal copy appears in the package. New:
  `docs/development/authoritative-implementations.md` (which module owns Doppler, range, light time,
  ephemeris and frames) and `docs/development/repository-size-2026-12.md` (size report; no file moved).
- `lunar_od.information_spectrum`: `information_spectrum` gives the singular values of the prior-whitened design
  `W^1/2 H L` (`P0 = L L^T`), the directions in which the data dominate the prior, the posterior covariance (by SVD,
  never the normal matrix) and the posterior/prior standard-deviation ratio per parameter (ADR 0001, M8).
- `lunar_od.tail_probability`: `chi2_log_sf` gives the log chi-square survival also below 1e-308, where
  `scipy.stats.chi2.logsf` returns `-inf`; `chi2_quantile_from_sigma` gives the NIS gate quantile from
  `erfc(sigma / sqrt 2)`, accurate to 20 sigma. `filters.chi_square_nis_gate` is not changed: it loses accuracy from
  7 sigma and refuses from about 8.3 sigma (ADR 0001, M8; the fix is a separate decision on a protected file).
- `tests/test_guard_boundaries.py` records the boundary behaviour of `_cholupdate_lower`, `_ensure_psd`,
  `_refactorize_signed_covariance` and `_equilibrated_condition`; defects D1 to D6 are strict xfail tests (ADR 0001,
  M8). `tests/fixtures/tail_reference.json` holds mpmath reference values made by `tools/make_tail_reference.py`.
- `lunar_od.student_t_dof`: `fit_student_t_dof` estimates the degrees of freedom and the scale of heavy-tailed
  measurement noise from the innovations of a finished `run_lunar_ukf` run, with likelihood-ratio intervals and a
  test for heavy tails. The likelihood convolves the Gaussian prediction error with the t noise.
  `robust_ukf_components` recovers the innovation covariance before the robust inflation. The robust filter default
  `robust_student_t_dof = 5.0` is not changed (ADR 0001, M4).
- `lunar_od.bias_process_fit`: estimates the sigma and the correlation time of a measurement bias, and the white part
  of the noise, from the post-fit residuals and the partials of a batch solution (`fit_bias_process`). `gls_step`
  gives the corrected state and covariance for that noise. No estimator and no default is changed (ADR 0001, M3).
- `run_lunar_iterated_smoother` without process noise no longer reports `Converged` when the smoothed
  first-epoch covariance is not positive definite. Round-off could make the Gauss-Newton decrement negative,
  and the stop test accepted it at a wrong solution (seen with a 20 km prior and a 6.5 h arc). Such a pass
  now goes on to the line search. Runs whose covariance is positive definite do not change.

- `lunar_od.kalman_conditioning`: `ekf_conditioning` and `ukf_conditioning` estimate how many digits of its
  covariance a finished `run_lunar_ekf` or `run_lunar_ukf` run lost to round-off and name the degraded updates;
  `kalman_conditioning` does the same for any stored history. No filter is changed (ADR 0001, M7 stage 1).

- `lunar_od.sigma_point_smoother`: `smooth_lunar_ukf` gives the Rauch-Tung-Striebel smoothed history of a
  finished `run_lunar_ukf` run (Sarkka 2008), for the unscented and both cubature point rules, and
  `sigma_point_rts_smooth` does the same for any model. The filter is not changed. Options that do not
  reproduce the filter run raise `SmootherError`, as do K_SRP solve-for, DMC and frozen states (ADR 0001, M6).

- **Breaking:** `noise_mle.fit_noise_mle` sets `converged` from its own test and no longer
  from the L-BFGS-B flag: the estimate is inside the bounds, the observed information is
  positive definite and the remaining Newton step is at most 0.02 sigma. A fit on a bound
  now reports `converged=False`. `NoiseMLEResult` gains `newton_step_sigma`, `message` starts
  with the reason, and `check_convergence` applies the test to any point. The gradient uses
  an absolute step in log(theta), so estimates move by about 0.001 sigma.
- `noise_mle`: the default `ftol` is 1e-9 instead of 1e-12 (above the round-off of the
  likelihood) and is a keyword of `fit_noise_mle` and `profile_likelihood`. A Wald interval
  of a parameter with almost no information ends at `inf` instead of raising `OverflowError`.
- New opt-in module `noise_marginal`: filter solution averaged over the posterior of the
  process-noise PSD; see the [EU M2b record](validation/eu-m2b-noise-marginal-2026-12-10.md).

- **Breaking:** the library default `UnscentedTransformConfig().alpha` is 0.35 instead of
  1e-3, the same value scenarios and the paired benchmark already used. A direct
  `run_lunar_ukf` / `ukf_predict` / `ukf_update` call without a `config` gives new
  numbers; pass `UnscentedTransformConfig(alpha=1e-3)` for the old ones. Scenario runs
  do not change. Over 500 paired synthetic trials the final-epoch ANEES was 6.19 at 0.35
  and 8.84 at 1e-3 (99 % interval [5.61, 6.41]); see the
  [validation record](validation/f4-ukf-alpha-default-2026-12-10.md).

- DSN tracking-file readers: `lunar_od.trk234` (TRK-2-34 TNF), `lunar_od.tnf_doppler`
  (two-way counted Doppler from DT17 phase and DT9 ramps) and `lunar_od.odf` (TRK-2-18).
  The Doppler discontinuity detector of `lunar_od.utdf` moved to
  `lunar_od.doppler_screening`; its results do not change (WP5.5, REQ-DATA-006).

- Desktop workspace groups run and analysis pages separately from station and orbit tools. The scenario form gains a live summary, and recorded analysis gives the selected diagnostic the full chart area.

- Desktop recorded analysis links PyQtGraph diagnostics, the record table and orbit
  playback. The VisPy view adds optional OpenGL orbit controls. The selected
  record and time window can be carried into exact-match A/B comparison.

- CCSDS Orbit Data Messages (502.0-B-3, KVN): `lunar_od.ccsds_odm` writes OEM
  (ephemeris plus covariance blocks) and OPM (state plus covariance) for estimated
  trajectories, as Moon-centred EME2000 in TDB, with a minimal round-trip reader and
  `examples/export_ccsds_odm.py` (WP6.2, REQ-IO-002).
- CCSDS OCM (502.0-B-3 Section 6, KVN): `lunar_od.ccsds_ocm` writes one trajectory
  and one covariance time history, read back identically by Orekit 13.1.9 (WP6.2).
- Desktop: Sonuçlar › **CCSDS dışa aktar** writes the loaded arc solutions as OEM, OPM
  or OCM. New runs record `epoch_et_s` in the result manifest and each arc's 6×6
  posterior covariance as `cov_<row>_<col>` columns of `<name>_arc_solutions.csv`;
  older runs load unchanged but cannot be exported.
- **Fix: media ionosphere now uses the configured link frequencies.** The
  `barycentric_dsn_media` counted Doppler and the scenario `media_model=
  "default_climatology"` two-way range built `MediaModel()` with its X-band class
  defaults (7.2 GHz), whatever `uplink_frequency_hz` / `turnaround_ratio` said.
  An S-band link (2.07 GHz) therefore got an ionospheric delay about 12 times too
  small, a Ka-band link one about 20 times too large. Both routes now build
  `MediaModel.for_link(uplink_frequency_hz, turnaround_ratio)`. X-band runs change
  only by float64 round-off (the downlink frequency differs in the last bit). The
  LRO study scripts (F1, F1c, F2) already passed the S-band frequencies and are not
  affected.
- **Breaking:** `generate_position_measurements`, `generate_range_rate_measurements`
  and `relativistic_light_time.generate_two_way_range_measurements_ssb` raise
  `ValueError` when `noise=True` and `rng` is `None`. They no longer draw noise from
  an unseeded generator. Pass a seeded `numpy.random.Generator`. Every caller in the
  repository already did. `two_way_range.generate_two_way_range_measurements` keeps
  the old default: that module is hash-pinned and needs an owner re-freeze.
- The iterated-smoother MAP line search (`lunar_od.ekf`) scores only a propagation
  `RuntimeError` as an infinite cost. Other errors now reach the caller.
- Desktop: station-list, station-map, orbit-preview and output-folder failures are
  logged instead of silently ignored. A failing preview rotation switches itself off.

### Merged without an entry at the time (2026-10-30 to 2026-12-10)

Changed behaviour. A result of `0.1.0-alpha.5` can differ for each of these items:

- **GM values follow the ephemeris.** A DE440 run uses the DE440 GM values. `0.1.0-alpha.5` used the
  DE431 values with the DE440 ephemeris (1.07e-8 relative in the GM of the Moon).
  `LUNAR_OD_PLANETARY_EPHEMERIS=DE421` keeps the DE431 values (WP1.2, PR #99).
- **Earth position between samples.** One cubic Hermite curve gives the position and the velocity.
  `0.1.0-alpha.5` used two separate PCHIP tables. In the runs of the
  [F1 gate](validation/f1-phase-gate-2026-11-02.md) the old position was up to 48.6 m from SPICE and the
  new one 54 µm; the end of four 1-day arcs moved by 15 to 350 mm.
  `earth_interpolation="legacy_pchip"` gives the former tables (PR #61).
- **Default lunar J2.** The axis is the MOON_PA_DE440 pole at the exact epoch, with the GRGM1200A
  coefficient and reference radius. `lunar_j2_model="iau_mean_pole_legacy"` gives the former model bit
  for bit (X-02, PR #103).
- **SR-UKF start covariance.** The default is 180 m and 0.03 m/s, the cold-start error that the runner
  injects. It was 100 m and 0.1 m/s (WP1.9, PR #68).
- **SR-UKF propagation.** The predicted counted Doppler uses the lunar J2 and the solar pressure of the
  run; the short histories around each count had neither. A step shorter than 1e-5 of the scenario time
  (0.9 s after one day) is propagated; it was skipped. With solar pressure the default integrator is
  DOP853 with shadow events instead of VODE Adams (PR #61).
- **SR-UKF covariance.** Jitter is added only after a failed factorisation and relative to each state;
  the fixed value doubled an angle variance of 1e-12 rad². A frozen state keeps its updated
  cross-covariance, and the prior of a regularised bias counts once, not at every update. A failed
  Cholesky downdate is factored again with a warning; it stopped the run (WP4.4; PR #83, #84, #131).
- **Breaking: scenario JSON.** An unknown key is an error, and `noise: true` needs `measurement_seed`.
  Every run writes `<name>_run_provenance.json` (WP1.6, PR #72).
- **Breaking: SPICE kernels are verified.** `load_spice_kernels` compares each kernel with its recorded
  SHA-256 and raises `KernelIntegrityError` for an unknown or changed file; `verify=False` turns the
  check off (WP7.4, PR #77).
- **BLS-LM and SRIF convergence.** Both declare convergence only at the caller's tolerance. SRIF scores
  each step on one propagation path; mixed paths could keep it at the iteration limit. BLS-LM scores
  every iteration at the caller's tolerance, so 24-hour arcs that stopped early now converge. The
  posterior covariance comes from a QR of the design instead of clipped eigenvalues (WP4.1 to WP4.3 and
  WP4.2-R; PR #78, #80, #81, #112).
- **Fits with an explicit prior.** BLS-LM and SRIF fits of position and range-rate data accept a step on
  the data cost plus the prior cost. They used the data cost alone (PR #61).
- **Observability summary.** Rank, condition number and weakest direction do not depend on the units of
  the states. The opt-in automatic bias constraints compare each bias with its own information
  (WP4.3b, PR #82).
- **Light-time profiles** use the implicit light-time Jacobian by default. The first-order map, with
  row errors up to 4.6 %, stays available by name (WP2.5, PR #111).
- **Landmark coordinates** are read in the mean-Earth frame `MOON_ME_DE440_ME421` by default;
  `MOON_PA_DE440` is an option (WP2.6, PR #113).
- **Elevation and visibility.** The elevation uses `atan2`; `arcsin` was up to 1e-8 rad off near the
  zenith. On a non-uniform time grid, gap bridging uses the duration of the gap instead of a number of
  samples (WP2.7, PR #114).
- **Breaking: force contract.** Enabled lunar harmonics need a `rotation_mode` (X-12, PR #106). The
  scenario default of `lunar_gravity_frame` is `MOON_PA_DE440`; no scenario run reads it yet
  (X-01, PR #107).
- **Monte Carlo seeds** come from `SeedSequence`, so runs with neighbouring base seeds no longer share
  trials. `seed_scheme="legacy_offset"` gives the former seeds (WP4.7, PR #86).
- **Measurement and frame fixes.** `spice_ssb` stellar aberration counted the motion of the Moon twice
  (18 arcseconds, PR #73). The counted-Doppler histories of the SR-UKF interpolated a rotation
  linearly, with a station error of 15 to 244 m between grid nodes (PR #69). The counted-Doppler
  light-time solver could stop without convergence more than about 1.5 days after the scenario epoch
  (PR #71). The sampled lunar orientation was a step function of time (PR #100).
- **Desktop form.** Hidden settings come from the library: tolerances 1e-10 and 1e-11, a 600 s
  ephemeris step, a start damping of 1e-2 and an independent cold-start seed. They were 1e-8, 1e-10,
  3600 s, 1e-3 and the noise seed (X-11, PR #104).

New and opt-in. The [studies index](../studies/README.md) lists the studies and their verdicts. Some
items have tests but no study:

- Kalman smoothers: `run_lunar_ekf`, `rts_smooth` and `run_lunar_iterated_smoother`, with analytic
  measurement partials (D3, D4, D6; PR #62, #64). Dynamic model compensation in the EKF, the SR-UKF and
  a batch fit (D5, WP0.2, WP4.8; PR #63, #67, #87 to #90, #94).
- CCSDS Tracking Data Message reader and writer: `lunar_od.ccsds_tdm`, `lunar_od.tdm_ingestion`
  (WP6.1, PR #120).
- Barycentric counted Doppler with media delays, a barycentric ΔDOR, DSN station coordinates and
  Earth-orientation profiles (WP2.1 to WP2.6; PR #109, #110, #113).
- Force terms: lunar solid tide, lunar albedo and thermal radiation, Earth shadow and solar-pressure
  light time. The last two are **not qualified** (WP3.2; PR #118, #124, #126).
- Solar pressure and a numerical profile (integrator, shadow events) in the scenario JSON and in every
  estimator; a search for shadow passages shorter than one step; a bounded trust-region solver with a
  stationarity check, `lunar_od.bounded_least_squares` (PR #61).
- An explicit principal-axes frame for a loaded gravity model, which the state transition needs
  (WP1.7, PR #96); the executed ephemeris in the force fingerprint (WP1.5, PR #70); a check that two
  runs use the same numerical profile (WP1.8, PR #101).
- Visibility with light time: `geometry="light_time_downlink"` or `"light_time_two_way"`
  (WP2.7, PR #114).
- Time-correlated measurement noise in the batch estimators, gain-ratio damping, and chi-square and
  Ljung-Box consistency tests (WP4.2b, WP4.5, WP4.6; PR #79, #85, #91, #92).
- Innovation log-likelihood and cubature point rules for the SR-UKF (EU M1, M5; PR #147).
- Stored Orekit 13.1.9 results as an external reference, reason codes in the UTDF reader, and test
  levels with CI tiers (WP5.1, WP5.6, WP7.1; PR #121, #123, #125).
- The `accelerated`, `desktop`, `dev` and `docs` extras of the package (WP7.6, PR #75).

These two lists cover the library. They leave out pull requests that only add studies, gates, tests or
documents.

## 0.1.0-alpha.5 — 2026-10-25

### Scientific model changes (roadmap phases C1–F2, PR #46, #48, #55)

- **Production planetary ephemeris is now DE440** (Phase C4-I, `C4I_QUALIFIED`,
  owner-accepted 2026-10-25). Select DE421 with `ephemeris="DE421"` or
  `LUNAR_OD_PLANETARY_EPHEMERIS=DE421`; DE421 reproduces every earlier record bit
  for bit. Record-reproducing test modules are pinned with the `de421_ephemeris`
  fixture. **Numbers computed before this change were computed on DE421.**
- Barycentric light time, Sun and Earth Shapiro delay and the TT interval for
  two-way observables (C1-I, `C1I_QUALIFIED`).
- Station time and a station-clock consider parameter (C2-I, `C2I_QUALIFIED`).
- Station coordinate realization and solid Earth tide (C3-I, `C3I_QUALIFIED`).
- Media calibration interface: troposphere (Niell mapping, IERS zenith
  hydrostatic delay) and ionosphere delays; ramped uplink stays a real-data
  convention (C5-I, `C5I_QUALIFIED`).
- Opt-in `PropagationProfile` with shadow events and estimator
  `propagation_profile` (D2, `D2_QUALIFIED`, owner-accepted 2026-10-25). With the
  profile BLS-LM closes 0.041 mm and SRIF 0.044 mm from the truth; SRIF still
  reports `MaxIter` because it has no stationarity exit after a rejected step.
  The default profile is unchanged.
- UTDF tracking reader (`lunar_od.utdf`) and first real LRO studies: two-way range
  and Doppler residuals against the LOLA precision orbit (F1, F1b, F1c) and a
  first 12 h range-only orbit determination (F2, `F2_NOT_QUALIFIED` as computed).
- Materiality surveys and characterizations that did not change production code:
  C1, C2, C3, C4, C5, D1. Reports and predeclarations are in
  `studies/phase17/reports/phase_*.md` and `studies/phase17/configs/`; the
  [research studies guide](../studies/README.md) lists them with their outcomes.

### Estimator and ephemeris repairs (PR #41, #45)

- HARDEN-D18/D19: interpolated histories raise `EphemerisCoverageError` more than
  10 s outside their grid instead of extrapolating.
- HARDEN-D30: BLS-LM rescores a rejected two-way range step at a tighter
  integration tolerance, so integration noise no longer rejects real gains.

### Phase 17 records (PR #39)

- FE-P external gravity prior (`FE_PRIOR_TOO_WEAK_TO_SUPPRESS`, owner-accepted)
  and MM-G GL1800F-internal omission study joined the study layout.

### Desktop application (PR #50–#53)

- Six Turkish task pages: Senaryo → Çalıştır → Sonuçlar → Arşiv → İstasyonlar →
  Görünürlük (+ Ayarlar). Çalıştır only monitors runs; the analysis, dashboard,
  file-browser and unread settings pages were removed.
- Modern light palette by default, with the softened graphite "Gece" and Orchid
  palettes; lighter type and spacing.
- Arşiv has three tabs: runs from several result folders, reports and figures
  with preview, and recorded pytest sessions and imported CI runs
  (`tools/import_ci_test_runs.py`).
- Smoother ground-track and orbit-preview animation (blitting, in-place 3D
  updates) and a pause control for the orbit camera.

### Workspace and repository

- Replace the owner's absolute Windows paths in current documents with
  `<workspace>`, `<kernel-dir>` and `<python>` placeholders; the D25 qualification
  script resolves the campaign data through `campaign_root()`. Archived records
  under `archive/` and byte-preserved scripts keep their original text.
- Add an index of the `archive/` folders and of the tags that keep former branch
  heads; add `.mailmap` so both commit identities of the author show as one.
- GitHub keeps only `main`: finished branches are merged and deleted, and pull
  requests use merge commits only, so the commit identities cited by study
  reports stay reachable from `main`.
- Retire the 25 `branch-history/2026-10-10/*` tags: every tagged commit is in
  `main`, and each tag's name, commit and message is recorded in
  `docs/development/records/repository/branch_consolidation_2026-10-10/retired_tags_2026-10-25.json`.
- Add index pages for research studies (`studies/README.md`) and development
  documentation (`docs/development/README.md`); group the documentation index.

- Synchronize the QProcess liveness test with child ready/release signals, retaining
  five observed timer callbacks and the final partial-line flush assertion.

- Capture ground-track request settings, explain edited versus displayed results,
  and prevent analytical generation from overtaking a pending SPICE calculation.

- Retain matching ground-track data, canvas, exports and paused playback position
  after a detected render failure; explain when the previous result is retained.

- Keep the initially hidden orbit designer idle; pause ground-track playback on
  page/tab changes and window close, retaining the position for manual Play.

- Distinguish uncomputed analytical ground-track visibility from a calculated zero;
  identify SPICE versus approximate analytical sources and retain fractional days.

- Stack visibility settings and the Gantt plot in small windows; retain full
  controls and lower-axis access with vertical scrolling and no outer panning.

- Show the visibility result’s submitted settings and example-source scope; mark
  edits, lock pending requests and retain matching CSV/PNG data on failure.
- Keep catalogue map names inside the world map without overlapping other names
  or markers; retain multiword cities and support exact station selection by name.
- Sort station coordinates and uncertainties numerically at stored precision;
  preserve undefined versus zero values and add unit-bearing precision tooltips.
- Keep station identities and coordinate cells together when sorting/filtering
  the catalogue. Edit/delete/preset actions and map picks resolve the displayed
  station; rebuilding the table clears an earlier selection.
- Reduce root files from 16 to 10: group roadmap/changelog in `docs/`,
  contributing guidance in `.github/`, project instructions in `.claude/`,
  and the MkDocs configuration in `docs/`. Consolidate pytest options into
  `pyproject.toml`, preserving test discovery and worktree import isolation.
- Pause routine dependency update PRs and remove the three unmerged bot
  branches; retain dependency alerts, required review and all current pins.

## 0.1.0-alpha.4 — 2026-10-16

- Exclude generated Python/Numba caches from portable content identities and ZIPs;
  verify immutable files again after ordinary imports and desktop execution.
- Exercise the actual relocated `LunarOD.cmd --check` launcher, preserve literal
  Windows command-file line endings and quote the bundle directory safely.
- The alpha.3 source tag was retained as an unpublished candidate; its binary
  publication was cancelled after the cache-integrity defect was reproduced.

- Add a Python-bundled Windows x64 portable application and a real, data-free
  desktop tutorial with execution, cancellation and recorded-comparison checks.
- Record the actual 60-second desktop workflow and publish its source/result identities.
- Generate public API signatures/docstrings from source and document numerical units,
  array shapes, reference epochs, priors and returned covariance contracts.
- Qualify library wheels on Windows/Linux and Python 3.10–3.13; keep kernel-backed
  integration checks in their explicit external-data tier.
- Publish the predeclared 64-trial / 192-fit BLS-LM/SRIF/SR-UKF comparison, full raw
  inputs and distribution/consistency diagnostics; report SRIF MaxIter outcomes.
- Add controlled Dependabot updates, PR dependency review and isolated release
  builds that qualify source/wheel/portable assets before tagged publication.
- Normalize equivalent Windows source paths when recording tutorial identities.

- Move catalogue network colors into a wrapping key below the map, preventing
  the legend from covering station markers. Explain custom stars separately
  from network colors and keep unknown networks visible in the key.
- Group optional/development/docs/Windows dependency profiles under `requirements/`
  while retaining the standard core `requirements.txt` and Windows launch commands.
- Move the earlier Tkinter/HTTP tools and web assets to `legacy/`; document their
  new command paths and keep result/test/experiment paths in the current checkout.
- Preserve dependency specifiers, pinned versions and scientific implementation;
  add asset-serving, legacy path and relocated preflight-profile regressions.

## 0.1.0-alpha.2 — 2026-10-15

- Add a data-free, seeded BLS-LM/SRIF orbit-fit tutorial with observations,
  trajectories, residuals, PNG/SVG figures, an animated plot and source identities.
- Publish a source-linked results gallery and estimator/model support matrix;
  add searchable documentation with pull-request builds and main-only Pages deployment.
- Add bug/scientific issue forms, a PR template, roadmap and explicit source/wheel/DOI procedures.
- Add deterministic-noise and noiseless-recovery tutorial checks to the public gate.
- Distribute an installable library wheel alongside the Windows source preview.
- Preserve scientific implementation, numerical tolerances and historical study bytes.

- Add an installable `src/lunar_od` package; consolidate Phase 17 study
  scripts, configs, evidence, reports and provenance; organize durable docs
  by purpose. Preserve numerical implementation, scientific record bytes,
  pinned hashes, test discovery and historical traceability.
- Add citation metadata, artifact policy and repository integrity checks.


- Station catalogue actions stack into two groups on narrow windows, keeping
  every action accessible without horizontal page scrolling. The catalogue map
  resizes with the viewport and preserves equal longitude/latitude degree scales.
- Station catalogue search now reports visible/total and selected rows, explains
  empty results and supports Ctrl+F plus a clear button. CSV exports only the
  filtered table; an empty filter cannot export hidden catalogue entries.
- Mission map preserves its 2:1 equirectangular proportions when resized.
  Bounded station labels avoid collisions and support exact name selection;
  explicit selection is retained for subpixel marker pairs.
- Orbit legends, interaction instructions and recorded frame/epoch labels use
  separate wrapped bands. Enlarged orbit geometry is clipped away from text;
  playback retains its cached drawing and nearest-record explanation.
- First-run mission plots now explain how to open a run; missing-data messages
  appear only for loaded results. The same contextual explanations are exposed
  through Qt accessibility descriptions.
- Mission view now exposes recorded process/arc-success status and explicitly
  marks convergence as unverified. A direct action opens the loaded result's
  inspector without reopening the source files.
- Linked station dropdown/map/Gantt row selection with keyboard access and
  explicit current-epoch measurement status. Mission plots stack on narrow
  screens, avoiding the previous fixed 960-pixel page width.
- Mission overview with recorded orbit playback, clickable Earth stations and a
  synchronized measurement Gantt. Station, visibility and surface-track pages
  are now primary navigation tools with visible purpose descriptions.
- New native runs persist hashed station/measurement geometry; legacy runs keep
  explicit missing-data states. Orbital descriptors use only recorded lunar GM.
- Expandable orbital help, cached drawing and scrollable small-window controls.
- Cancel the owned startup timer on window close, preventing delayed preflight
  callbacks after closure.


- Asynchronous startup environment report with runtime import/profile checks and
  canonical SPICE kernel inventory/load/sample-epoch validation.
- Persistent desktop kernel selection applied to subsequent child processes.
- Scenario Builder checks readiness before creating a job; failed probes open the
  report without starting computation. Timeout, shutdown and inconsistent reports
  cannot trigger a pending solver launch.
- Fourteen readiness/GUI/process regression cases added to the public gate.
- [Readiness implementation and verification](development/records/repository/environment-readiness_2026-10-10.md).

These changes are on main; the existing 0.1.0-alpha.1 source asset is immutable
and predates this feature.

## 0.1.0-alpha.1 — 2026-10-10

First documented Windows source prerelease. Research qualification reports keep
their original version/phase identities; this version describes the desktop
source distribution.

- Native scenario, process monitor, recorded results, archive, derivation,
  comparison/export/reopen and normal-close session workflow.
- Modern and Orchid appearance with expandable advanced tools.
- Empty first-run archive guidance.
- Pinned Windows/Python 3.13 reference environment.
- Portable setup_windows.cmd and launch_lunar_od.cmd entry points.
- GitHub public regression gate using committed fixtures without private data.
- Short root README, documentation index, contribution guidance and legacy labels.
- Historical branches consolidated into main and retained through annotated tags.

Known limits: Python must be installed separately; SPICE kernels and historical
campaign/real gravity data are external. Short workflow runs do not qualify
estimator convergence. Long real-run desktop acceptance and standalone EXE
packaging remain outstanding.

## Historical research

Phase-specific scientific changes and validation are documented in
`studies/phase17/` and the durable `docs/` guides. [The branch consolidation report](development/records/repository/branch_consolidation_2026-10-10/README.md)
records imported history and preserved pending work.
