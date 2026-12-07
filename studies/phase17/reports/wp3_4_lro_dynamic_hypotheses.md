# F3 WP3.4 — LRO dynamic hypotheses: which share of the F2r post-fit growth does each one explain

- **Date:** 2026-12-07 (runs 2026-12-04 to 2026-12-07)
- **Predeclaration:** `studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json`, committed in
  `96b1412` before any WP3.4 number. One amendment, made before any result: track B reuses F3's existing
  reference cache instead of rebuilding it (`docs/assurance/amendment-log.md`, 2026-12-04, SHA-256 recorded).
- **Drivers:** `studies/phase17/scripts/wp3_4_common.py`, `wp3_4_track_a.py`, `wp3_4_track_b.py`,
  `wp3_4_injection.py`, `wp3_4_detection_power.py`, `wp3_4_summary.py`.
- **Tests:** `tests/test_wp3_4_injection.py` (L1: the injected acceleration equals the CW operator applied to the
  displacement by 4th-order finite differences; zero outside the taper; detector flags a 2 km switch, not noise).
- **Results:** `results/wp3_4_lro_dynamic_hypotheses.json` (summary) and `results/wp3_4_parts/*.json` (one file per
  run). Caches (`B_columns.npz`, `a_res_h1.npz`, track A checkpoints) are outside git in `lro_data/wp3_4_cache/`.
- **Data:** fit days 2009-260..262, scoring day 2009-263 (validation). The sealed hold-out days are not read.
- **Environment:** Python 3.13.2, numpy 2.4.3, scipy 1.17.1, spiceypy 8.2.0, numba 0.65.1 (`requirements/windows.txt`).
- **Production code changed:** none. Study scripts only, plus the predeclared `_build_state_rhs` call-site fix in
  four F2 study scripts (they raised `TypeError` on main since WP1.3).

## 0. Final status

```
WP3.4 (as predeclared)      = WP34_NOT_EXPLAINED
  the only positive share is A-H2 (GL1800F N=600 fitted to LOLA): S_E0 = +0.080, MINOR; nothing reaches 0.25
GATES   G_REPRO_A PASS  G_T(E0) 3.9671 m (F2r 3.9670), G_T(E2) 2.0507 m (F2r 2.0505)
        G_REF_B   PASS  F3 cache g0 checks 6/6
        G_BASE_B  PASS  B-E0 nonlinear G_T 3.9683 m (|d| 0.0013 m <= 0.1 m)
        G_TT_COL  PASS  forward/backward difference 0.061 % RMS (17783 rows)
        G_TIDE_SIZE PASS 47.588 m vs C7 47.586 m (+4.0e-5)
        G_DET     PASS  envelope median 1.8261211e-6 m/s^2 (rel -1.7e-10), NOT_FOUND
TRACK A (fit to LOLA over F, ref E2 2.0505 m)
  A-H3 tide       ADVERSE  G_T 7.367 m  S_track -2.593  S_E0 -1.340  STATIONARY (6 it)
  A-H5 free CN/SN ADVERSE  G_T 5.597 m  S_track -1.730  S_E0 -0.894  STATIONARY (6 it)
  A-H2 N=600      MINOR    G_T 1.733 m  S_track +0.155  S_E0 +0.080  STATIONARY (2 it)
TRACK B (tracking fit, ref B-E0 3.9683 m; nonlinear score primary)
  B-H3 tide       ADVERSE    G_T 13.906 m S_E0 -2.505  LINEARISATION_LIMITED
  B-H5 free CN/SN ADVERSE    G_T  4.391 m S_E0 -0.107  LINEARISATION_LIMITED
  B-H6 time tag   ADVERSE    G_T  9.229 m S_E0 -1.326  (delta = +6.364 ms +/- 0.094 ms)
  B-H7 bias prior IMMATERIAL G_T  3.970 m S_E0 -0.0003
  B-H67 joint     ADVERSE    G_T  9.230 m S_E0 -1.326
  B-H2 N=600      IMMATERIAL G_T  4.062 m S_E0 -0.024
TRACK C  H8 F2s-1 detection power: F2S_POWER_INSUFFICIENT; A_det = 200 m in all four cases
NOT RUN  H1 GRGM900C N=600 (coefficients not on disk; download needs the owner's OK)
         H4 panel SRP (no panel/box-wing SRP model in src/lunar_od)
```

## 1. Metric and frames

The metric is F2r's, unchanged. Δ = estimate − LOLA in LOLA's R/T/N on a 60 s grid. F is the fit span (days
260–262), P is day 263. G_T is the RMS over P of the along-track growth Δ_T − mean_F(Δ_T). The share of the F2r
residual is S_E0 = (G_T(ref) − G_T(H)) / G_T(E0) with G_T(E0) = 3.967 m; S_track uses the same numerator over
G_T(ref). The reference is E2 (2.0505 m) in track A and the B-E0 solve (3.9683 m) in track B.

- **Track A** (E2 frame): our dynamics fitted to LOLA positions over F with F2r's `main_e2` recipe, started at
  E2's solution, then propagated over P.
- **Track B** (E0 frame): F2p's tracking problem linearised about F2p with F3's cached partials, solved with C6/C7's
  prior-weighted solve; the solution is propagated nonlinearly with the hypothesis' dynamics (primary score).
- **Track C**: synthetic arc switches injected into LOLA's own h = 1 s acceleration residual; F2s-1's detector
  unchanged.

## 2. Results per hypothesis

### 2.1 Track A (fit to LOLA over F)

| case | status | fit RMS R/T/N over F (m) | G R/T/N over P (m) | mean P growth T (m) | K | S_E0 | label |
|---|---|---|---|---|---|---|---|
| E2 (F2r) | — | 0.25 / 0.82 / 8.44 | 0.44 / 2.05 / 10.99 | — | 0.0573 | ref | — |
| A-H3 tide | STATIONARY, 6 it | 0.19 / 0.67 / 1.24 | 0.12 / 7.37 / 2.60 | −7.22 | 0.0375 | −1.340 | ADVERSE |
| A-H5 free C_N/S_N | STATIONARY, 6 it | 0.18 / 0.50 / 1.11 | 0.37 / 5.60 / 13.29 | +5.34 | 0.0604 | −0.894 | ADVERSE |
| A-H2 N=600 | STATIONARY, 2 it | 0.18 / 0.72 / 8.44 | 0.57 / 1.73 / 11.05 | −1.22 | 0.0578 | +0.080 | MINOR |

A-H2 is the one positive share: the N=600 field lowers G_T from 2.05 m to 1.73 m (S_track 0.155) and leaves the
N misfit unchanged (8.44 m). In track B the same field term is IMMATERIAL (S_E0 −0.024), so the gain appears
only when the orbit is fitted to LOLA.

A-H5 estimates C_N = 3.47e-7 m/s² and S_N = 4.10e-8 m/s². This C_N is the same non-physical size F2t found
(1.8–2.7e-7 m/s², 3–6× SRP). A-H3 keeps C_N/S_N at their F2H priors (C_N 9.9e-12 m/s²).

**Descriptive (secondary metric, not a share):** the production lunar tide removes most of E2's cross-track misfit.
The fit-arc N RMS falls from 8.44 m to 1.24 m (day 262 only: 10.32 m to 1.93 m), and the N growth over P falls
from 10.99 m to 2.60 m. It does this with fixed C_N/S_N, so it is a physical explanation of F2r's 8.4 m N misfit,
not an empirical absorption. The along-track growth, which is the predeclared metric, gets worse (2.05 m to 7.37 m).

### 2.2 Track B (tracking fit)

| case | G_T nonlinear (m) | G_T linear (m) | G_T nonlinear, grid only (m) | G N over P (m) | 263 χ² | 263 range / Doppler RMS | S_E0 | label |
|---|---|---|---|---|---|---|---|---|
| B-E0 | 3.968 | 4.280 | 4.280 | 2.79 | 69 900 | 5.21 m / 5.61 mm/s | ref | — |
| B-H3 tide | 13.906 | 14.354 | 14.574 | 9.19 | 27 460 | 3.22 m / 3.68 mm/s | −2.505 | ADVERSE, LINEARISATION_LIMITED |
| B-H5 free C_N/S_N | 4.391 | 4.912 | 5.195 | 24.45 | 22 982 | 2.95 m / 3.35 mm/s | −0.107 | ADVERSE, LINEARISATION_LIMITED |
| B-H6 time tag | 9.229 | 10.065 | 9.995 | 15.93 | 42 887 | 4.14 m / 4.15 mm/s | −1.326 | ADVERSE |
| B-H7 bias priors | 3.970 | 4.282 | 4.281 | 2.79 | 69 887 | 5.21 m / 5.61 mm/s | −0.0003 | IMMATERIAL |
| B-H67 joint | 9.230 | 10.066 | 9.996 | 15.93 | 42 886 | 4.14 m / 4.15 mm/s | −1.326 | ADVERSE |
| B-H2 N=600 | 4.062 | 4.240 | 4.241 | 1.21 | 79 898 | 5.58 m / 5.98 mm/s | −0.024 | IMMATERIAL |

Residual RMS and χ² are from the linear solve (`B_solve.json`). Estimates:

- B-H3: K 0.0395 (C7 linear: 0.0395), S_T 1.17e-7 m/s². The tracking χ² on 263 falls from 69 900 to 27 460.
- B-H5: C_N −2.21e-7, S_N −6.79e-8 m/s², K 0.0817, χ² 22 982.
- B-H6: time tag +6.364 ms ± 0.094 ms; fit range RMS 1.03 → 0.646 m; χ² 42 887. F1 saw −3.2 ms on 2009-260.
- B-H7: the bias estimates move by < 0.01 m (485.09 / 474.20 / 471.03 m): the LOLA-derived F2b priors are not
  binding, so RD-03's circularity does not drive F2p.
- B-H2: the N=600 − N=300 forcing has RMS 3.44e-7 m/s² and a 4.94 m maximum position effect; χ² rises 14 %.

### 2.3 Track C (H8, F2s-1 detection power)

Detection fraction over 13 window centres (t_c every 6 h):

| A (m) | 0.5–50 | 100 | 200 | 500 |
|---|---|---|---|---|
| N, L = 8 h | 0 | 0.692 | 1.0 | 1.0 |
| N, L = 12 h | 0 | 0 | 1.0 | 1.0 |
| INPLANE, L = 8 h | 0 | 0 | 1.0 | 1.0 |
| INPLANE, L = 12 h | 0 | 0 | 1.0 | 1.0 |

A_det = 200 m in all four cases. **200 m is not the largest amplitude tested**: the grid goes to 500 m, and both
200 m and 500 m are detected at fraction 1.0. So the statement is "no detection up to 50 m in any case, partial
detection (69 %) at 100 m for N/8 h only, full detection from 200 m". Decision on N/12 h: A_det 200 m > 8.44 m →
**F2S_POWER_INSUFFICIENT**. F2s-1's NOT_FOUND therefore carries no weight against arc switches of the size that
matter here (≤ 10 m): the detector cannot see them.

## 3. Reading

0. The only positive share is A-H2 (N=600, track A): S_E0 = +0.080, MINOR, far below the 0.25 needed for
   PARTIALLY_EXPLAINED. F2r's along-track growth stays unexplained.
1. Every hypothesis that improves agreement with the tracking data on 263 moves the orbit away from LOLA on 263
   along-track. B-H3 cuts the 263 χ² by 61 % and B-H6 by 39 %, yet G_T grows 3.5× and 2.3×.
2. In track A the same pattern holds against LOLA itself: the tide (A-H3) and free C_N/S_N (A-H5) fit F to
   ≤ 1.24 m in every component, but their P prediction drifts along-track by −7.2 m and +5.3 m on average.
   A better fit over F does not give a better along-track prediction over P.
3. The tide is the one hypothesis with a physical explanation of a secondary F2r symptom (N misfit 8.44 → 1.24 m,
   N growth 10.99 → 2.60 m) at fixed empirical priors. It does not explain the predeclared T growth.
4. The time-tag column absorbs +6.4 ms with a 0.09 ms σ, which is twice F1's −3.2 ms in the opposite sign; it is
   absorbing an along-track orbit error, consistent with F1b's attribution, not a clock offset.
5. G_T is a single-day (263) statistic and depends on K and S_T, which every hypothesis re-splits. The shares are
   not additive (predeclared note).

## 4. Run notes (interruptions, not deviations)

- The predeclared run order was followed by priority, but runs overlapped in time to use the cores.
- 2026-12-05: an app restart killed the first track A fits after iteration 1 and the first B-H2 score. A resumable
  checkpoint was added to the LM loop (commit `e43c17a`; arithmetic unchanged) and the runs were restarted.
- 2026-12-06 01:33: a PC reboot killed track A again. A_tide and A_cnsn resumed from their iteration-2
  checkpoints; A_n600 had no checkpoint and restarted from iteration 1.
- 2026-12-06: the first restart failed with `MemoryError` in the pool initialisers while other sessions' runs held
  RAM; the runs were started one at a time with fewer workers (tide 5, cnsn 5, n600 4; worker count does not change
  the arithmetic). A_n600 failed once more with `MemoryError` and was restarted at 22:54 when commit memory was
  ≥ 4 GB and the WP7.3 regression had ended. Its 24 h wall budget counts from that start; it was STATIONARY after 2 iterations (37 341 s).
- Logs: `lro_data/wp3_4_logs/` (outside git), with the killed runs' logs kept under `*_run*` names.

## 5. Open items for the owner

- H1 needs the GRGM900C coefficient file (not on disk). Downloading it needs the owner's OK.
- H4 needs a panel/box-wing SRP model, which `src/lunar_od` does not have.
- The tide's removal of the N misfit (section 2.1) suggests the F2r frame should carry the tide in later LRO work;
  that is a decision for the owner, outside this predeclaration.
