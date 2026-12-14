# Research studies

Every study keeps its predeclaration (committed before any number), driver script, result
records and report. Reports state the outcome *as computed* by the predeclared rule and,
separately, any owner adjudication.

## Where things are

All studies share one directory tree so that the paths recorded inside result files,
report citations and frozen manifests stay valid:

| Directory | Contents |
|---|---|
| [`phase17/configs/`](phase17/configs/) | Predeclarations, grids and saved job specifications |
| [`phase17/scripts/`](phase17/scripts/) | Drivers, numerical oracles and plotting |
| [`phase17/results/`](phase17/results/) | Committed evidence: summaries, arrays and figures |
| [`phase17/reports/`](phase17/reports/) | Reports, status, defect ledger |

Files are named by campaign:

- `phase17_*` — the **Phase 17 campaign** (SRP observability, covariance qualification,
  tracking geometry, estimator hardening). Start with the [Phase 17 guide](phase17/README.md)
  and the [authoritative status](phase17/reports/phase17_authoritative_status.md).
- `phase_<c|d|f><n>*` — the **roadmap phases** below (measurement realism, dynamics, real data).

## Roadmap phases C1–F2

A materiality survey (no production change) decides what an implementation phase (`-I`) must add.

| Phase | Topic | Outcome | Report |
|---|---|---|---|
| C1 | Barycentric light time, Shapiro delay | Survey; implement list owner-accepted | [C1](phase17/reports/phase_c1_light_time_materiality.md) |
| C1-I | Light-time implementation | `C1I_QUALIFIED` | [C1-I](phase17/reports/phase_c1i_light_time_implementation.md) |
| C2 | Time scales UTC/TAI/TT/TDB, station clocks | Survey | [C2](phase17/reports/phase_c2_time_scale_materiality.md) |
| C2-I | Station time, clock consider parameter | `C2I_QUALIFIED` | [C2-I](phase17/reports/phase_c2i_station_time_implementation.md) |
| C3 | Station frames, EOP | Survey (`C3_INCONCLUSIVE` for the predict-PCK term) | [C3](phase17/reports/phase_c3_station_frame_materiality.md) |
| C3-I | Station coordinates, solid Earth tide | `C3I_QUALIFIED` | [C3-I](phase17/reports/phase_c3i_station_displacement_implementation.md) |
| C4 | DE440 vs DE421 | Survey; material | [C4](phase17/reports/phase_c4_de440_materiality.md) |
| C4-I | DE440 production ephemeris | `C4I_QUALIFIED` | [C4-I](phase17/reports/phase_c4i_de440_implementation.md) |
| C5 | Troposphere, ionosphere, ramped uplink | Survey | [C5](phase17/reports/phase_c5_media_materiality.md) |
| C5-I | Media calibration interface | `C5I_QUALIFIED` | [C5-I](phase17/reports/phase_c5i_media_implementation.md) |
| D1 | Integrator accuracy, shadow events | Characterization; closure hypothesis not confirmed | [D1](phase17/reports/phase_d1_integrator_characterization.md) |
| D2 | Propagation profile (opt-in) | `D2_QUALIFIED` | [D2](phase17/reports/phase_d2_propagation_consistency.md) |
| D3 | Extended Kalman filter, RTS smoother | `D3_QUALIFIED` | [D3](phase17/reports/phase_d3_ekf_rts_smoother.md) |
| D4 / D4-R | Iterated EKF + RTS smoother | D4 `NOT_QUALIFIED` as computed; `D4R_QUALIFIED` | [D4](phase17/reports/phase_d4_iterated_smoother.md) |
| D5 / D5-R | Dynamic model compensation (Gauss-Markov) on the iterated smoother | D5 `NOT_QUALIFIED` as computed; `D5R_QUALIFIED` at sigma = 2e-6 m/s^2 (sweep; honest-cost matched criterion) | [D5](phase17/reports/phase_d5_dmc.md) |
| D6 | Analytic measurement partials for the EKF (opt-in) | `D6_QUALIFIED`; counted-Doppler EKF 4.4x faster, estimates unchanged | [D6](phase17/reports/phase_d6_ekf_analytic_partials.md) |
| F1 | Real LRO two-way range residuals | H1 not met as computed; H2, H3 met | [F1](phase17/reports/phase_f1_lro_residuals.md) |
| F1c | Real LRO two-way Doppler residuals | H1, H2 not met (constant Doppler bias); H3 met | [F1c](phase17/reports/phase_f1c_lro_doppler.md) |
| F2 | First LRO orbit determination (12 h, range) | `F2_NOT_QUALIFIED` as computed | [F2](phase17/reports/phase_f2_lro_od.md) |
| F2r–F2u | Post-fit error growth against LOLA; cross-track misfit on 2009-09-17/18 (window fits, C_N/S_N, FDF reference) | F2r `E_DYNAMICS_HYPOTHESES_NOT_SUFFICIENT`; F2s-1 `H_REF_SUPPORTED`; F2t `SPREAD` + `EMP_ABSORBS` (non-physical C_N); F2u `F2U_UNRESOLVED` | [F2 §17.9–17.12](phase17/reports/phase_f2_lro_od.md) |
| F2 phase gate | Change of the LRO fit-day residual RMS / mean relative to F2p on current main (rescore C0–C2, refit C3) | **PASS**: C3 refit certified STATIONARY; all 10 gated metrics `unchanged` vs F2p (range RMS −2.5e-5 m, Doppler RMS +2.3e-4 mm/s); C0–C2 likewise | [F2 gate](../docs/validation/f2-phase-gate-2026-12-05.md) |

LRO tracking data and reference orbits are not committed; each F report names its PDS source.

## V&V programme F3 (force model, REQ-DYN-007)

Files are named `wp3_<n>_*`. Exploratory amendments are listed in the
[amendment log](../docs/assurance/amendment-log.md).

| Work package | Topic | Outcome | Report |
|---|---|---|---|
| WP3.1-R | Materiality survey of unmodelled force terms | Predeclared `WP3_1_INCONCLUSIVE`; exploratory A2 sets the WP3.2 scope (tide, albedo/IR, Earth shadow, SRP light time) | [WP3.1](phase17/reports/wp3_1_materiality_survey.md) |
| WP3.2 S1 | Lunar solid tide, opt-in | Every gate PASS as predeclared | [S1](phase17/reports/wp3_2_s1_lunar_tide.md) |
| WP3.2 S2 | Lunar albedo/IR radiation pressure, opt-in | NOT QUALIFIED as computed (L_G6 path consistency FAIL, 3 of 4 cases); exploratory L_G6-A attributes it to the C6 quadrature floor; merge is the owner's decision | [S2](phase17/reports/wp3_2_s2_lunar_radiation.md) |
| WP3.2 S3 | Earth shadow on the spacecraft, opt-in | NOT QUALIFIED as computed (E_G3(a) oracle precondition, E_G5(a) control ratio and E_G6 path consistency FAIL); exploratory E_G3(a)-A PASS, E_G6-A A1 FAIL (unsegmented Earth-penumbra kinks); merge is the owner's decision | [S3](phase17/reports/wp3_2_s3_earth_shadow.md) |
| WP3.2 S4 | SRP light-time package (Poynting-Robertson, Sun at emission, lunar shadow at the ray crossing), opt-in | NOT QUALIFIED as computed (LT_G3(a) negative-control ratio 21x < 100x, LT_G4(a)/(d) finite-difference gradients at the predeclared steps FAIL); every other gate PASS, defaults byte-identical (83/83); exploratory FD-step diagnostic: the untouched production gradient fails the same oracle; merge is the owner's decision | [S4](phase17/reports/wp3_2_s4_srp_light_time.md) |
| WP3.2 S5 | Predeclared hold-out replication of the WP3.1 A2 classification: 18 fresh synthetic cells (2027–2029, 50–200 km, β strata), production opt-in terms, D2 profile (REQ-DYN-007) | Every gate PASS; REPLICATED: tide 762σ, albedo/IR 181, Earth shadow 290, SRP light time 0.167, 1PN 0.013 and Venus/Jupiter 0.040 (document only); Earth J2 0.079 MARGINAL_NOT_REPLICATED; REQ-DYN-007 passed by the predeclared rule (S2–S4 stay NOT QUALIFIED) | [S5](phase17/reports/wp3_2_s5_replication.md) |
| WP3.3 | Long-arc integrator certification: 8 propagation profiles, 1/3/7/28 d, 2 tolerances, 3 orbits (REQ-DYN-006) | Validity range documented as computed; mostly INCONCLUSIVE (the reference fails R_G1 on O3 and R_G2 on O2); K_G1 10-rev closure FAIL for 7 of 8 profiles (only Radau passes); `PropagationProfile()` refuses arcs of 7–28 d via its contact guard; Orekit deferred to WP5.1 | [WP3.3](phase17/reports/wp3_3_integrator_certification.md) |
| WP3.4 | LRO dynamic hypotheses against the F2r along-track growth G_T (tide, free C_N/S_N, GL1800F N=600, time tag, LOLA-independent bias priors; F2s-1 detection power) | WP34_NOT_EXPLAINED: every gate PASS; only positive share A-H2 GL1800F N=600 (S_E0 +0.080, MINOR); tide and free C_N/S_N are ADVERSE in both tracks; descriptive: the tide removes E2's N misfit (8.44 → 1.24 m); F2s-1 detector power INSUFFICIENT (A_det 200 m); H1 (GRGM900C) and H4 (panel SRP) not run | [WP3.4](phase17/reports/wp3_4_lro_dynamic_hypotheses.md) |
| F3 phase gate | WP3.1–WP3.4 rescored against the predeclared gates G1–G7 (no new campaign) plus targeted, reference and nightly regression | **FAIL** as computed: G3 (no error-budget rows for tide, albedo/IR, Earth shadow, SRP light time; owner decision D1 A); G1, G4(a), G5, G6 PASS; oracle items and REQ-DYN-006, REQ-DATA-003, AC-3 open | [F3 gate](../docs/validation/f3-phase-gate-2026-12-07.md) |
| WP3.5 | Error-budget rows for the WP3.2 terms (tide, albedo/IR, Earth shadow, SRP light time), generated from the S5/A2 and S1–S4 records; closes the F3 G3 finding for future gates | PASS as predeclared: 52 `TERM_*` rows (32 DIAGNOSTIC omission, 13 PASS / 3 FAIL implementation as recorded: L_G6, E_G6, LT_G4; 4 Orekit NOT_ATTEMPTED); the recorded F3 verdict stays FAIL | [WP3.5](phase17/reports/wp3_5_error_budget.md) |

## V&V programme F4 (estimators)

| Study | Topic | Outcome | Report |
|---|---|---|---|
| F4 phase gate | WP4.1–WP4.8 against the predeclared gates G1–G6 | PARTIAL: G1–G5 PASS, 5 of 10 REQ-EST rows open | [F4 gate](../docs/validation/f4-phase-gate-2026-12-06.md) |
| SR-UKF default alpha | Is alpha 0.35 chi-square consistent and less optimistic than the library default 1e-3 (500 paired trials, new seed)? | PASS as predeclared: ANEES 6.191 vs 8.835 (99 % interval [5.608, 6.407]), paired z = 7.47; library default changed to 0.35 | [alpha default](../docs/validation/f4-ukf-alpha-default-2026-12-10.md) |
| WP4.10 | Covariance handoff between arcs (`formal`, `sqrt_formal`): eigenvalue floor, process noise and orbit-frame priors; SRIF, 2 scenarios, 100 trials of 12 arcs | `INVALID_SETUP` as computed (V0 arc-1 NEES/6 1.160 > 1.155 in S1); no candidate passes every gate in both scenarios, production unchanged; today's handoff reaches NEES/6 23 (range rate) and 4497 (position) | [WP4.10](phase17/reports/wp4_10_formal_handoff.md) |
| WP4.10-R | Repeat of WP4.10 with one step-controlled MAP fit in orbit-frame coordinates; 3 scenarios incl. a held-out orbit, 200 trials of 12 arcs | `QUALIFIED_M2_MAP_QSMALL` as computed: largest NEES/6 1.00 / 0.87 / 0.98; thin margins in G3 S3 (1.0486, limit 1.05) and V0 S1 (1.1492, limit 1.15). M1 (no process noise) FAILS G1 in S3 (11.5); exploratory cause: integration error at 1e-12. Production unchanged | [WP4.10-R](phase17/reports/wp4_10r_formal_handoff.md) |
| WP4.10-I | The WP4.10-R handoff in the production runner against the former one; 8 scenarios incl. a held-out orbit and a 112-arc BLS-LM chain, 200 (100) trials | `NOT_QUALIFIED` as computed: G1 fails in P3 (27.6), P5 (12.3) and P6 (1.99), limit 1.5; every other gate passes. Exploratory cause in P3 and P5: one first-arc fit each that stopped at 10 iterations and was handed over; P6 cause open. `main` keeps the former handoff | [WP4.10-I](phase17/reports/wp4_10i_formal_handoff.md) |
| WP4.10-I2 | Repair of WP4.10-I: converged first-arc refit, one truncated-quadratic cost for outlier masks, prior check; 12 scenarios incl. held-out P9/P10, new seeds 41010, 100–400 trials | `NOT_QUALIFIED` as computed: G3 fails in the held-out P9 orbit (NEW/BASE RMS ratio 1.317, upper bound 1.376, limit 1.05); G1 passes in all 12 (largest NEES/6 1.40), every other gate passes. Exploratory (spent seeds): the 0.1 m position term of the handoff process noise caps the accuracy; 0.01 m / 1e-6 m/s passes G1 and G3 in P1, P3, P9, P10, no process noise fails G1 (P3 398); in the other eight it fails G1 in P11 (1.61, arc 2, a few trials; 0.03 m gives 1.56), so no single process noise passes all twelve. The P11 tail starts in the outlier mask of an arc fitted without a prior (arc-1 refit keeps an outlier or rejects good components, covariance too small); without the arc-1 outliers arc 2 gives 1.02. `main` keeps the former handoff | [WP4.10-I2](phase17/reports/wp4_10i2_formal_handoff.md) |
| WP4.10-I3 | Plan (owner-approved 2026-12-13, K1–K3 = A): repair the no-prior outlier mask and the handoff process noise together. D0 diagnosis on spent seeds (41010): search failure vs cost failure of the truncated quadratic loss | D0: the loss itself prefers the wrong arc-1 solution in most wrong refits (search failures P11 44 %, P6 29 %, P10 32 %, P12 40 %; rule needed > 50 % in P11 and P6), so a search repair (C1) cannot fix most of it; without arc-1 outliers the refit is consistent in all four scenarios. Stopped for an owner decision (K1 = A); owner chose C2. C2 development (41010, spent): joint no-prior fit of arcs 1+2 passes G1, G3, G5 in all twelve (P11 arc 2 1.611 → 1.061, P9 G3 upper 0.988), but P3 has 2 failed trials (joint refit DampingLimit; both converge from a warm start), so the pre-registered support rule fails. C2W (warm start, 41010): gates pass again, but P3 and P5 have 1 failed trial each, so its rule fails too; cause: integration noise of the cost over the 8 h joint arc (the refit sits at the minimum, decrement 0.14-0.17 just above the 0.1 stop limit); 100x tighter handoff tolerances make the three failed refits converge in 2-3 iterations. C2T (joint refit at rtol 1e-13 / atol 1e-14): rule holds on 41010 (all twelve, 0 failed) and on 41008 (six scenarios, 0 failed, G3 below the WP4.10-I2 candidate everywhere); a single-trial NEES/6 tail remains (41010 P6 arc 2, 41008 P11 arc 6). Predeclaration draft 2026-12-14 ([md](phase17/configs/wp4_10i3_formal_handoff_predeclaration.md), [json](phase17/configs/wp4_10i3_formal_handoff_predeclaration.json)): seeds 41100/41101, new held-out P13/P14, gates unchanged; owner-approved 2026-12-14 (K1-K3 = A). Implementation `f044695` (amendment A1: joint fit stacks the arc rows), driver `eeaf38f` (A2: V2 (a) from arc 3). V2 on spent seeds FAILS in P3 only (V2 (b) 0.179 sigma at arc 3, limit 0.05); diagnosis ([json](phase17/results/wp4_10i3_v2_diagnosis.json)): the handoff propagation at rtol 1e-11 carries 14-40 mm integration error, 0.37-0.72 Mahalanobis of the thin joint covariance at arc 3 (1e-13: <= 0.011). No confirmation run; owner decision pending | [plan](phase17/configs/wp4_10i3_formal_handoff_plan.md) |
| WP4.11 | Filter stress matrix in real Earth-Moon geometry: 7 estimator settings, 15 cells (prior, measurement type, arc, gap, coloured noise, outliers, force-model error, held-out orbit), 300 paired trials per cell | `MATRIX_COMPLETE` as computed, 15 of 15 cells valid. SR-UKF is consistent only with a 20 m prior and a 4 h arc (NEES/6 3.9 at 200 m, 761 at 2 km); IEKS up to 2 km. Large-prior, coloured-noise and physical-Q work supported; robust-update and BLS-LM damping defaults undecided. Production unchanged | [WP4.11](phase17/reports/wp4_11_filter_stress_matrix.md) |
| WP4.12 | Start a filter from an IEKS solution with a large prior: adaptive window, nonlinearity index nu, EKF and SR-UKF targets, 8 cells (held-out orbit O3), 300 paired trials per cell | `NOT_QUALIFIED` as computed, 8 of 8 cells valid. IEKS to EKF passed 6 of 7 gated cells (2 km prior: r 1.07 vs 1.1e5 for the direct EKF) and failed the held-out position cell W7 (r 1.14, bound 1.26). IEKS to SR-UKF stays at r 1.28-1.33 on range-rate arcs, as from a 20 m prior. Production unchanged | [WP4.12](phase17/reports/wp4_12_ieks_start.md) |

## V&V programme F5 (validation, real data)

Files are named `wp5_<n>_*`. Exploratory amendments are listed in the
[amendment log](../docs/assurance/amendment-log.md).

| Work package | Topic | Outcome | Report |
|---|---|---|---|
| WP5.2 | External-oracle L2 tests in the PR tier: UTC->TT->TDB chain vs ERFA (pyerfa) and SPICE str2et 1972-2050, GRAIL 100x100 Pines (Python and Numba) vs SHTOOLS (pyshtools) | T_LEAP exact, T_CHAIN 1.46e-10 s <= 1 ns, T_SPICE_TT 2.4e-7 s <= 1 us, G_ACC max rel 3.95e-13 < 1e-12 PASS; G_COEF FAIL as computed (C00 0 vs 1, the files have no degree-0 record; n >= 1 bit-exact), strict xfail | [WP5.2](phase17/reports/wp5_2_external_l2.md) |
| WP5.6 | UTDF reader hardening: count/rollover/discontinuity reason codes, pad_xmit == pad_rcv, TAI interval time across leap seconds, record-derived f_T/K/M, real archived fixtures (RD-11, REQ-DATA-005) | U_G1 (file-name time clause) and U_G7(b) (2 real 48-bit rollovers) FAIL as computed, all other gates PASS; 963 frozen-counter intervals with the Doppler-valid flag set on days 261/263; no study result moves (the F2e 3000 m/s filter drops exactly the count-coded intervals); exploratory A1 interval-mean discontinuity predictor removes 23 false alarms | [WP5.6](phase17/reports/wp5_6_utdf_hardening.md) |

## Estimation and uncertainty programme (EU, ADR 0001)

Files are named `eu_m<n>_*`; the package list is in
[ADR 0001](../docs/adr/0001-estimation-uncertainty-programme.md).

| Package | Topic | Outcome | Report |
|---|---|---|---|
| EU M5 | Cubature ladder: SR-UKF chi-square consistency of UT (alpha 1e-3, 0.35), third-degree (CKF3) and fifth-degree (CKF5) cubature on the F4 G3 problem, 100 common-random-number trials | **PASS** as predeclared: CKF3 ANEES 6.694, CKF5 6.714 (99 % interval [5.145, 6.930]); UT alpha 1e-3 8.518 and alpha 0.35 6.949 outside (report-only); CKF5 - CKF3 median 0.069 sigma; exploratory: CKF5 and CKF3 NEES do not differ, so the alpha 1e-3 optimism is not missing higher-order terms | [EU M5](../docs/validation/eu-m5-cubature-ladder-2026-12-09.md) |
| EU M2 | Noise-parameter MLE (SNC PSD and measurement-noise scale) from the innovation likelihood of the CKF3 SR-UKF, 100 synthetic trials with known values | **FAIL** as predeclared: G1 50/100 fits report optimiser convergence, G3 ANEES at the MLE 7.897 outside [5.145, 6.930]; G2 PASS, 95 % Wald coverage 93/100 (r_scale) and 95/100 (PSD); report-only: ANEES 5.977 at the true values and 71.5 at the best q_tuning grid case; exploratory: ftol is below the likelihood round-off, and one trial with a 61x too small PSD carries the ANEES | [EU M2](../docs/validation/eu-m2-noise-mle-2026-12-10.md) |
| EU M2b | Filter solution averaged over the posterior of the process-noise PSD (25-point grid, uniform prior on sqrt(q)) against the MLE point estimate, EU M2 problem, new seed, 100 trials | **FAIL** as predeclared: G1 96/100 fits report optimiser convergence (all 100 are within 0.0013 sigma of the optimum); G2 PASS 98 and 97/100 coverage, G3 PASS ANEES 5.760 in [5.145, 6.930], G4 PASS 2/100 tail; report-only: ANEES 6.779 at the MLE, paired difference -1.018 +/- 0.109; exploratory: the last step gains more than ftol and the next possible gain is below the likelihood round-off, so the line search ends ABNORMAL at the optimum | [EU M2b](../docs/validation/eu-m2b-noise-marginal-2026-12-10.md) |
| EU M2c | Convergence statement of the noise MLE: `converged` from the remaining Newton step (at most 0.02 sigma) instead of the L-BFGS-B flag, EU M2 problem, new seed, 100 trials with two starts | **PASS** as predeclared: G1 200/200 fits converged, G2 100/100 trials with both starts within 0.04 sigma (largest 0.0006), G3 400/400 points moved by 0.1 sigma rejected; the optimiser flag alone fails for 4 of the 200 fits; a converged fit does not mean an identified parameter | [EU M2c](../docs/validation/eu-m2c-convergence-test-2026-12-11.md) |
| EU M6 | Sigma-point RTS smoother of a finished SR-UKF run against the filter, EKF + RTS and the iterated EKF smoother (IEKS), EU M2 arc with known Q and R, 3 cells, 400 trials each | **PASS** as predeclared: ANEES 5.95–6.22 at 9 tests, better than the filter at all 9, 1200/1200 valid. The predeclared rule for use keeps the IEKS as the recommended smoother (significantly better than M6 at 5 of 9 tests, significantly worse at none) | [report](../docs/validation/eu-m6-sigma-point-smoother-2026-12-11.md) |
| EU M7 | Monitor of the digits a finished Kalman run lost, against 100-digit covariance recursions on the EU M2 arc, 500 cases | **FAIL** as predeclared: G2 2 false alarms in 371 harmless EKF cases (both from the infinite-loss rule); G1 PASS no missed loss (49 EKF, 167 SR-UKF cases), G3 PASS no significant loss for priors up to 20 km. The SR-UKF downdate loses far more than the Joseph EKF (variance error up to 0.11 from a 100–1000 km prior); a QR update does not | [report](../docs/validation/eu-m7-kalman-conditioning-2026-12-11.md) |
| EU M7b | Corrected EKF loss estimate (reads P− and P+), 700 new cases judged after every update | **PASS** as predeclared: no missed loss and no false alarm for the EKF and the SR-UKF; priors up to 20 km lose at most 1.1e-4 relative variance (SR-UKF) and 1.3e-9 (EKF). On the same cases the EU M7 estimate gives 25 false alarms | [report](../docs/validation/eu-m7b-kalman-conditioning-2026-12-11.md) |
| EU M7 stage 2 | Opt-in QR covariance update of the SR-UKF (`covariance_update="qr"`), replay of the 500 EU M7 cases (no gate) | **record**: on the 212 H1 cases the QR error is at most 1.2e-4 of the downdate error (median 6.4e-6); project range largest error 2.1e-10 (downdate 1.3e-5); default bitwise unchanged | [report](../docs/validation/eu-m7-stage2-srukf-qr-2026-12-12.md) |
| EU M7 QR monitor | Loss estimate of `kalman_conditioning` for the QR update (`covariance_update="qr"`): max(P+ storage loss, eps sqrt(rho)); replay of the 700 EU M7b cases judged after every update (no gate; rule chosen on these cases) | **record**: no missed loss and no false alarm; error over estimate 0.043 - 0.82 - 7.3; the downdate rule applied before gives 173 false alarms on the same QR runs | [report](../docs/validation/eu-m7-qr-conditioning-2026-12-13.md) |
| EU M3 | Sigma and correlation time of a measurement bias from post-fit residuals (REML with the orbit partials), 1600 synthetic trials | **PASS** as predeclared: 95 % intervals cover the truth 184–196 times of 200; mean NEES 5.8–6.4 with the estimate in `measurement_correlation_time_s` instead of 58–108 with white weights. With an additional white part that setting stays at 14–16; one GLS step gives 6.4–6.5 | [report](../docs/validation/eu-m3-bias-process-2026-12-11.md) |
| EU M4 | Degrees of freedom and scale of heavy-tailed measurement noise from UKF innovations (Gaussian prediction error convolved with the t noise), 2000 synthetic trials | **PASS** as predeclared: 95 % intervals cover the truth 184–195 times of 200; heavy tails found in 196–200 of 200 t trials and 3–4 of 200 Gaussian trials. The fixed robust default nu = 5 is as good as the estimate (rms ratio 0.98–1.01); the robust filter stays optimistic for range rate (NEES 11) | [report](../docs/validation/eu-m4-student-t-dof-2026-12-12.md) |
| EU M8 | Prior-whitened information spectrum of the D25 K_SRP problem, chi-square tail accuracy against mpmath, boundary behaviour of four guard functions | **PASS** as predeclared: spectrum posterior matches the exact rational covariance to 2.3e-13; with a K prior equal to K_TRUE the K direction is the only prior-dominated one (posterior/prior sd 0.935); broad-prior K sd 2.65 x K_TRUE (level WEAK). `chi_square_nis_gate` is 5.2e-4 off at 8 sigma and refuses from 8.26 sigma; guard defects D1-D6 recorded, no fix | [report](../docs/validation/eu-m8-information-spectrum-2026-12-12.md) |
