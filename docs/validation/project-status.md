# Project status

State of `main` on 2026-12-16, commit
[`083cf82`](https://github.com/halici21/lunar-orbit-determination/commit/083cf8260674ed5bfec42de3bf51052f19761f13).
Every row links the record that holds the number. If a row and its record differ, the
record is right.

Lunar OD is research software for orbit determination in low lunar orbit from ground
radiometric tracking. Most of its evidence is synthetic. One real LRO arc met its fit
limits; two real GRAIL arcs did not. The sealed LRO hold-out days have not been evaluated.
The project has no flight qualification.

**How to read a verdict.** The criteria of a study are committed before its first number
(a *predeclaration*). The verdict is then reported *as computed*, and a failed verdict stays
in the record. A repair gets its own study and its own verdict. For six implementation studies
of October 2026 (C1-I to C5-I and D2) the owner reviewed failed gates and accepted them; the
[studies index](../../studies/README.md) names each of these gates.

## Branch and release

| Item | State |
|---|---|
| Current code | `main`, the only permanent branch. Changes arrive as pull requests. Four checks are required: Windows public checks, documentation build, library qualification and dependency review |
| Latest application release | `v0.1.0-alpha.6`, a pre-release of 2026-12-16, on the [releases page](https://github.com/halici21/lunar-orbit-determination/releases). The [changelog](../changelog.md) lists its contents |
| Not in that release | Changes under **Unreleased** in the [changelog](../changelog.md) |
| Next planned release | `0.2.0`, the last work package of the [V&V programme](../plans/active/vv-program.md) (Turkish) |

## Tests

| Run | Result | Commit |
|---|---|---|
| [Nightly](https://github.com/halici21/lunar-orbit-determination/actions/runs/49650125569): the whole suite with SPICE kernels and gravity fields | 4,176 passed, 0 failed, 108 skipped, 35 expected failures | `73a91e4` |
| [Pull-request tier](https://github.com/halici21/lunar-orbit-determination/actions/runs/49648858633): external oracles and kernel-backed tests | 1,133 passed, 0 failed, 8 skipped, 16 expected failures | `876d6e0` |
| [Commit tier](https://github.com/halici21/lunar-orbit-determination/actions/runs/49650057105): tests without kernels | 1,997 passed, 0 failed, 17 skipped, 8 expected failures | `73a91e4` |
| [Public checks](https://github.com/halici21/lunar-orbit-determination/actions/runs/49650057130): Windows desktop and library regressions | success | `73a91e4` |
| [Library qualification](https://github.com/halici21/lunar-orbit-determination/actions/runs/49650057106): Windows and Linux, Python 3.10–3.13 | 8 of 8 jobs succeeded | `73a91e4` |

- The nightly run is from before the new batch handoff (WP4.10-I3). With the handoff, the same
  tier passed on a local computer: 4,277 passed, 0 failed, 92 skipped, 35 expected failures
  ([report](../../studies/phase17/reports/wp4_10i3_formal_handoff.md), Turkish).
- An **expected failure** is a predeclared gate that failed and stays in the suite. Each one
  has a row in the [amendment log](../assurance/amendment-log.md) (Turkish), and
  [a test](../../tests/test_xfail_amendment_trace.py) checks that.
- Most **skipped** nightly tests need study data that is not in the repository, or the
  reference CPU. Hosted runners have neither.
- The **release tier** (`real_data`, started by a `v*` tag) has 9 tests.
  [On a hosted runner](https://github.com/halici21/lunar-orbit-determination/actions/runs/49668834277)
  1 passed, 7 skipped and 1 was an expected failure (a GRAIL gate of WP5.5). The seven need the
  GRGM660PRIM gravity file, which the workflow does not fetch. With that file 5 pass and 2 fail
  (local run, 2026-12-16). The two failing tests expect error messages that have changed since;
  the guards that they test still refuse the model.
- All 11 scheduled nightlies from 2026-12-04 to 2026-12-14 failed. The causes were test limits
  that depended on the runner's CPU, a shallow checkout and a missing test dependency. The
  [changelog](../changelog.md) describes the repairs.

[Test levels and CI](../assurance/test-levels.md) defines the tiers.

## V&V programme

The phase numbers are those of the [programme plan](../plans/active/vv-program.md) (Turkish).
The LRO studies use their own F numbers.

| Phase | Scope | Gate verdict, as computed |
|---|---|---|
| F1 | Consistency and accuracy repairs | [**PARTIAL**](f1-phase-gate-2026-11-02.md), 2026-11-02 |
| F2 | Measurement model | [**PASS**](f2-phase-gate-2026-12-05.md), 2026-12-05 |
| F3 | Force model | [**FAIL**](f3-phase-gate-2026-12-07.md), 2026-12-07. The error budget had no rows for four force terms. [WP3.5](../../studies/phase17/reports/wp3_5_error_budget.md) added them later; the verdict stays |
| F4 | Estimators | [**PARTIAL**](f4-phase-gate-2026-12-06.md), 2026-12-06. Gates G1–G5 pass; 5 of 10 estimator requirements were open |
| F5 | Independent validation and real data | Open. WP5.1, WP5.2, WP5.5 and WP5.6 are reported below; the hold-out run (WP5.4) is not done |
| F6 | CCSDS interfaces | Open. [TDM](../interfaces/ccsds-tdm.md) reading and writing and [OEM, OPM and OCM](../tutorials/ccsds-odm.md) writing are on `main` |
| F7 | Software assurance | Open. Test levels, CI tiers and the kernel manifest are on `main`; ruff, mypy and coverage are not configured |
| F8 | Credibility assessment and release | Open. The assessment is done; `0.2.0` is not released |

**Requirements.** The [verification matrix](../assurance/verification-matrix.csv) has 46 rows:
21 passed, 1 verified, 22 partial and 2 open (REQ-DATA-003 and REQ-DATA-006).

**Credibility.** The [NASA-STD-7009A self-assessment](../assurance/credibility-assessment.md)
(Turkish, 2026-12-12, scale 0–4) gives level 2 to Results Robustness and to Process/Product
Management, and level 1 to the other six factors.

## Agreement with independent tools

| Comparison | Measured | Limit | Verdict |
|---|---|---|---|
| Dynamics against Orekit 13.1.9, five cases over one day | ≤ 0.115 mm | 1 mm | pass |
| Two-way range against Orekit, Moon-centred / barycentric | 5.8 µm / 0.13 mm | 1 mm | pass |
| Counted Doppler against Orekit, Moon-centred | 0.040 µm/s | 1 µm/s | pass |
| Counted Doppler against Orekit, barycentric | 3.8 µm/s | 1 µm/s | **fail**; attributed to round-off in the oracle |
| Production propagation without a step limit against its converged solution, gravity 50×50 / 100×100 | 0.64 mm / 1.71 mm | 0.1 mm | **fail**; a 20 s step limit is needed |
| UTC to TDB against ERFA, 1972–2050 | 0.146 ns | 1 ns | pass |
| GRAIL 100×100 acceleration against SHTOOLS | 3.95e-13 relative | 1e-12 | pass |
| GRAIL coefficients against SHTOOLS | C00 is 0, SHTOOLS has 1 | identical | **fail**; degree 1 and above are identical |

Records: [WP5.1](../../studies/phase17/reports/wp5_1_orekit_oracle.md),
[WP5.2](../../studies/phase17/reports/wp5_2_external_l2.md). The
[external cross-validation](external_cross_validation.md) page explains how the tools are aligned.

## Real tracking data

| Data | Result | Verdict |
|---|---|---|
| LRO range and Doppler, 2009 days 260–262, with day 263 predicted ([§17.7](../../studies/phase17/reports/phase_f2_lro_od.md)) | Post-fit RMS 1.030 m and 2.035 mm/s. Against the LOLA orbit 2.00 / 9.92 / 12.26 m RMS (radial / along-track / cross-track); on the predicted day 1.88 / 5.05 / 2.90 m | Fit gates **pass** (2 m, 5 mm/s). The first 12-hour solve was `F2_NOT_QUALIFIED` |
| Same LRO arc, smoother with a stochastic acceleration | Closer to the next day's tracking data than the batch fit, but farther from the LOLA orbit on the fit arc | [`F3_NO_DMC_GAIN`](../../studies/phase17/reports/phase_f3_lro_dmc_smoother.md), [`F3D_NOT_QUALIFIED`](../../studies/phase17/reports/phase_f3d_local_transition_requalification.md) |
| GRAIL-A and GRAIL-B Doppler, 2012, two arcs ([WP5.5](../../studies/phase17/reports/wp5_5_second_dataset.md)) | Post-fit RMS 0.711 mm/s and 18.30 m/s; the limit is 0.1 mm/s. The second arc did not converge | **FAIL** |
| LRO tracking-file reader ([WP5.6](../../studies/phase17/reports/wp5_6_utdf_hardening.md)) | Two gates fail: one clause on file-name times, and equality with the older expression at two real counter rollovers. All others pass | U_G1 and U_G7(b) **fail** |
| LRO 2009 days 264–267 | [Sealed hold-out](../../studies/phase17/configs/lro_data_partition.json), not read | Open (WP5.4) |

**Limits of the LRO result.**

- The days read so far (260–263 and 285) are development data, the predicted day included. They
  are not independent validation.
- The fitted solar-pressure coefficient is 0.0745 m²/kg; the physical prior is
  0.010 ± 0.005 m²/kg. The fit still absorbs a model error.
  [C6](../../studies/phase17/reports/phase_c6_lunar_radiation_survey.md) tested lunar
  radiation pressure as its cause and did not support it.
- From the fit days to the predicted day, the along-track difference from the LOLA orbit
  grows by 4.0 m RMS. [WP3.4](../../studies/phase17/reports/wp3_4_lro_dynamic_hypotheses.md)
  tested dynamic causes; none explains it (`WP34_NOT_EXPLAINED`). The stated accuracy of the
  LOLA orbit itself is about 10 m.
- On the predicted day the Doppler residual has a mean offset of −4.8 mm/s.

## Estimators

BLS-LM, SRIF and SR-UKF run from the scenario file and the desktop. The EKF, the iterated and
sigma-point smoothers, dynamic model compensation and the noise estimators are library modules.

| Question | Result |
|---|---|
| Do the three main estimators agree? | Yes, in [64 paired synthetic arcs](../research/paired-benchmark.md): median final position error 52.28 m at nominal noise and 96.92 m at three times the noise, equal to within 3 mm |
| Where does each filter state a correct covariance? | [`MATRIX_COMPLETE`](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md): 15 cells, 300 trials each. The iterated smoother holds up to a 2 km prior on 4-hour arcs. The SR-UKF holds only with a 20 m prior on a 4-hour arc. Coloured noise, outliers or a wrong force model make every standard estimator too confident |
| Why is the SR-UKF too confident on long arcs? | [`QUALIFIED_STM`](../../studies/phase17/reports/wp4_13_srukf_long_arc.md): each sigma point is integrated with its own steps. Prediction with the state-transition matrix passes all six cells; the default is unchanged |
| Can a filter start from an iterated-smoother solution? | [`NOT_QUALIFIED`](../../studies/phase17/reports/wp4_12_ieks_start.md): 6 of 7 cells pass for the EKF |
| Can the covariance be handed from arc to arc? | Yes, for the batch estimators: [`QUALIFIED_FOR_PRODUCTION`](../../studies/phase17/reports/wp4_10i3_formal_handoff.md) (Turkish) in 14 of 14 synthetic scenarios, two on a held-out orbit. Largest mean NEES/6 1.20, limit 1.5. Three single trials with outliers are still too confident. Real data and force-model errors are not covered |

Noise and uncertainty methods ([ADR 0001](../adr/0001-estimation-uncertainty-programme.md)):
M2c, M3, M4, M5, M6, M7b and M8 pass; M2, M2b and M7 fail. The
[joint study](eu-noise-identification-2026-12-14.md) (Turkish) of M2, M3 and M4 **fails**: with
process noise, a measurement bias and heavy tails in the same data, each tool attributes part of
one source to another. The [studies index](../../studies/README.md) has one row for each study.

## Force model and propagation

High-degree gravity, lunar tide, lunar radiation pressure, Earth shadow and the solar-pressure
light-time terms are library options. They are off by default and a scenario file cannot turn
them on.

| Term | Verdict |
|---|---|
| Lunar solid tide | [Qualified](../../studies/phase17/reports/wp3_2_s1_lunar_tide.md) |
| Lunar albedo and thermal radiation | First version [not qualified](../../studies/phase17/reports/wp3_2_s2_lunar_radiation.md); the [current quadrature](../../studies/phase17/reports/wp3_2_s2b_lunar_radiation_basis.md) is qualified |
| Earth shadow on the spacecraft | [Not qualified](../../studies/phase17/reports/wp3_2_s3_earth_shadow.md) |
| Solar-pressure light time | [Not qualified](../../studies/phase17/reports/wp3_2_s4_srp_light_time.md) |
| Integrator accuracy over 1–28 days | [Mostly inconclusive](../../studies/phase17/reports/wp3_3_integrator_certification.md): the reference solution fails its own gates on two of three orbits |

The default Adams integrator has no shadow events. On a shadowed 100 km orbit it is 1.07 m
from the reference after one day, and 968 m after 28 days
([WP3.3](../../studies/phase17/reports/wp3_3_integrator_certification.md)). An opt-in
[propagation profile](../../studies/phase17/reports/phase_d2_propagation_consistency.md) locates
the shadow crossings; it stops with an error on arcs where they do not converge.

Conclusions about the solar-pressure coefficient and its observability are in the
[authoritative Phase 17 status](../../studies/phase17/reports/phase17_authoritative_status.md).
