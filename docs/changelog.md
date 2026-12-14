# Changelog

## Unreleased

- **Breaking (WP4.10-I3, PR #161, owner-approved 2026-12-14):** the batch `formal` and `sqrt_formal`
  start modes fit arcs 1 and 2 together without a prior when they have at least two measurement
  components per unknown. Differences for a caller:
  - arc 2 reports that joint fit at its first epoch (no prior, no process noise;
    `termination_detail` ends with `JOINT_FIT_WITH_ARC_1`); arc 3 is the first arc with a prior;
  - `process_noise_covariance=None` now means 0.01 m and 1e-6 m/s (1 sigma), not 0.1 m and 1e-5 m/s;
  - the joint fit, and every prior propagation of the chain, integrate at rtol 1e-13 and atol 1e-14
    (`arc_handoff.JOINT_FIT_RTOL`, `JOINT_FIT_ATOL`); a joint fit that does not converge raises `ArcHandoffError` naming both arcs;
  - `handoff_model` is `orbit_frame_map/3`; `handoff_first_arc` can be `joint_refit_arcs_1_2`, and
    the profile gains `handoff_joint_rtol` and `handoff_joint_atol`;
  - new public `arc_handoff.refit_first_arcs`.
  The reported first arc, `cold`, `hot` and every SR-UKF mode are unchanged. See
  [ADR 0002](adr/0002-batch-formal-handoff-map-fit.md), decision 9.
- **Breaking:** the batch `formal` and `sqrt_formal` start modes use a new arc-to-arc handoff
  (`lunar_od.arc_handoff`, WP4.10-I). The selected estimator still solves the first arc; one
  maximum a posteriori fit in orbit-frame coordinates solves every later arc. The former handoff
  was overconfident by orders of magnitude in NEES (WP4.10). Differences for a caller:
  - every result of a later arc changes, and `formal` and `sqrt_formal` now give the same numbers;
  - `process_noise_covariance=None` means 0.1 m and 1e-5 m/s (1 sigma) in these modes; pass a
    6x6 zero matrix for no process noise;
  - the handoff and its fit integrate at `min(rtol, 1e-11)` and `min(atol, 1e-12)` and keep their
    own limit of 40 iterations, whatever `max_iter` says;
  - a covariance that is not positive definite raises `arc_handoff.ArcHandoffError` with the arc
    number; the former code raised its small eigenvalues to a floor;
  - `ScenarioResult.numerical_profile` gains `handoff_model`, `handoff_process_noise_covariance`,
    `handoff_rtol` and `handoff_atol`.
  - the first arc handed over is a refit run to convergence (`handoff_first_arc` in the same
    profile), used when the arc has at least two measurement components per unknown; the reported
    first-arc result stays the estimator's own, and a refit that does not converge is an error;
  - with `robust_outlier_rejection=True` one truncated quadratic cost decides fit and rejections
    (`lunar_od.arc_outliers`, WP4.10-I2), also for `position`; a prior that the arc contradicts is
    dropped with a warning, and `termination_detail` ends with `PRIOR_DROPPED`;
  - that option together with `two_way_range` or a measurement bias logs a warning: these two
    cases are not qualified.
  The reported first arc, `cold`, `hot` and every SR-UKF mode are unchanged. See
  [ADR 0002](adr/0002-batch-formal-handoff-map-fit.md).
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
  `docs/development/branch_consolidation_2026-10-10/retired_tags_2026-10-25.json`.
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
- [Readiness implementation and verification](../docs/development/environment-readiness_2026-10-10.md).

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
`studies/phase17/` and the durable `docs/` guides. [The branch consolidation report](../docs/development/branch_consolidation_2026-10-10/README.md)
records imported history and preserved pending work.
