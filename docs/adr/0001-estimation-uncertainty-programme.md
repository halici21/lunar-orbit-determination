# ADR 0001 — Estimation and uncertainty programme (EU)

- Status: Accepted (owner approved the plan on 2026-12-09)
- Date: 2026-12-09
- Base: `main` at `7e778fc` (PR #144)

## Context

The owner pointed at the Stats-Lab repository (`ayberkdt/Stats-Lab`, package `uncertis` 0.27,
BSD-3-Clause) as a source of Kalman-filter, estimation, uncertainty and numerical-accuracy methods.
A review of `main` at `7e778fc` found these gaps in `src/lunar_od`:

- no innovation (prediction-error) log-likelihood, so noise parameters are chosen by grid
  (`q_tuning.py`, four cases) or fixed in configuration (DMC σ/τ, Gauss-Markov τ, Student-t ν = 5);
- one sigma-point rule (the scaled unscented transform), with no way to plug in another;
- no sigma-point smoother (the RTS smoother exists for the EKF only);
- no per-step Kalman conditioning check (only an end-of-run `cond(P)`).

The batch-with-process-noise = RTS equivalence test already exists
(`tests/test_ekf_smoother.py::test_rts_equals_batch_map_with_process_noise`).

## Decision

Work packages, each a separate pull request to `main`:

| WP | Module | Stats-Lab source (idea only) |
|---|---|---|
| M1 | `innovation_likelihood.py` | ADR-0356 (Kalman likelihood oracle) |
| M2 | `noise_mle.py`: Q/R/DMC parameters by maximum likelihood, observed information, profile labels | ADR-0113, ADR-0172, ADR-0250 |
| M3 | `bias_process_fit.py`: Ornstein-Uhlenbeck τ, σ of measurement biases | ADR-0290 |
| M4 | `student_t_dof.py`: degrees of freedom of the robust update | ADR-0202 |
| M5 | `cubature_rules.py` + `point_rule` hook in `UnscentedTransformConfig` | ADR-0208, ADR-0225 |
| M6 | `sigma_point_smoother.py`: post-hoc unscented/cubature RTS | ADR-0202, ADR-0208 |
| M7 | `kalman_conditioning.py`: R_ii/S_ii, digit-loss estimate, information-form update (dropped, see below) | ADR-0486 |
| M8 | `information_spectrum.py` + tail-accuracy and guard-branch checks | ADR-0438, ADR-0497 |
| M9 | Lean 4 proofs of the Kalman update (outside the repository, `lean_spec`) | `formal/KalmanUpdate.lean` |

Rules for every package:

1. New code goes into new modules; existing estimator code changes only through small, opt-in hooks
   whose default output is bitwise unchanged and tested.
2. `q_tuning.py` and `adaptive_tuning.py` are not edited (their hashes are recorded by the F2 gate).
3. Methods are re-derived and cited from primary sources in `docs/references.bib`. No Stats-Lab code is
   copied; when an idea comes from Stats-Lab, the docstring names its ADR.
4. Statistical (L4) studies use predeclared gates (`studies/phase17/configs/eu_*_predeclaration.json`),
   approved by the owner before any gate value is computed.

## Consequences

- A filter run can be scored by its own likelihood, which makes noise identification, model comparison
  and coverage studies possible without changing the filters.
- The UKF stores `S` after adaptive or robust inflation; such runs give a quasi-likelihood and are flagged
  (`InnovationLikelihood.exact_gaussian`). Noise identification runs with those options off.
- The owner decisions this plan left open were taken later; see the next section.

## Decisions after acceptance

The decision table above is the plan of 2026-12-09. These later owner decisions change it:

- **M5 hook (2026-12-09).** The owner approved the `point_rule` field of `UnscentedTransformConfig` with a
  `filters.py` re-freeze (`docs/assurance/amendment-log.md`, EU M5 row). Merged with PR #147 (`426cd9d`).
- **M7 information-form update dropped (2026-12-11).** The M7 predeclaration offered option A (monitor
  only) or B (also a separate `information_form_update`). The owner chose A (decision D1, approval
  `8af8f37`): in the pilot the information form was not more accurate than the Joseph form of the EKF.
  The gate run supported this (hypothesis H2): median variance error 8.6e-10 for the information form,
  4.4e-10 for the Joseph form (484 cases), and the information form gave no result in 16 cases
  (`docs/validation/eu-m7-kalman-conditioning-2026-12-11.md`). The plan's in-loop information-form update in
  `ekf_update` is therefore not pursued, and the plan's expectation that the information form keeps a
  very small `R` that the Joseph form loses was not confirmed. The function is not in `src/lunar_od`; the
  information-form recursion exists only in the M7 study script, as a comparison.
- **M7 stage 2 (2026-12-12).** In its place the owner chose the opt-in QR measurement update of the
  SR-UKF (`UnscentedTransformConfig.covariance_update="qr"`, `filters.py` re-freeze, amendment-log EU M7
  stage 2 row; `docs/validation/eu-m7-stage2-srukf-qr-2026-12-12.md`). Merged with PR #189 (`7701561`). The
  round-off monitor reads that form since PR #193 (`07781d1`,
  `docs/validation/eu-m7-qr-conditioning-2026-12-13.md`).

- **M2-M4 joint study (2026-12-14).** The owner approved four synthetic cells, no LRO residuals and the
  gates as drafted (D1 = A, D2 = A, D3 = A; approval `1518345`). Verdict FAIL with all three directional
  hypotheses confirmed: on a 1 h arc with q = 1e-8 m^2/s^3, M3 reads process noise in BLS residuals as a
  measurement bias, M2 reads a bias as process noise, and a bias hides heavy tails from M4
  (`docs/validation/eu-noise-identification-2026-12-14.md`). The estimators stay as they are; the report
  states how to read their results when the other noise sources may be present.

Still open: the use of real F2 LRO residuals in the M2-M4 noise studies.
