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
| M7 | `kalman_conditioning.py`: R_ii/S_ii, digit-loss estimate, information-form update | ADR-0486 |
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
- Owner decisions remain for the M5 hook in `filters.py` and for an in-loop information-form update in
  `ekf_update` (M7 stage 2).
