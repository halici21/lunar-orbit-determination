# ADR 0002 — Batch formal handoff by one orbit-frame MAP fit

- Status: Proposed, not on `main`. The owner approved both plans on 2026-12-11. Both confirmation runs gave
  `NOT_QUALIFIED`: WP4.10-I on G1 ([report](../../studies/phase17/reports/wp4_10i_formal_handoff.md)), the
  repair WP4.10-I2 on G3 in the held-out P9 orbit only ([report](../../studies/phase17/reports/wp4_10i2_formal_handoff.md))
- Date: 2026-12-11
- Plans: [WP4.10-I](../../studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.md) and its repair
  [WP4.10-I2](../../studies/phase17/configs/wp4_10i2_formal_handoff_predeclaration.md)

## Context

In `start_mode="formal"` and `"sqrt_formal"` the covariance of one arc becomes the prior of the
next. The former handoff gave that prior to the batch estimators in Cartesian components.
WP4.10 measured NEES far above its expected value for both modes. Two causes were found
(WP4.10-R): an eigenvalue floor that depends on units, and a prior that is quadratic in Cartesian
components although the weakly observed direction is a rotation of the whole orbit.

## Decision

1. Later arcs are solved by one Levenberg-Marquardt MAP fit whose unknowns are orbit-frame
   coordinates (`lunar_od.orbit_frame`) and the measurement biases (`lunar_od.arc_handoff`).
2. `formal` and `sqrt_formal` call the same function. The selected estimator solves the first
   arc only.
3. Without a caller's matrix, process noise of 0.1 m and 1e-5 m/s (1 sigma) is added between arcs.
4. The handoff integrates at rtol/atol of at most 1e-11/1e-12.
5. A rejected step ends the fit when the correction left is at most 0.1 sigma (HARDEN-D27 rule).
6. A covariance that is not positive definite is an error, not a repaired value.
7. The second arc receives a refit of the first one, run to convergence without a prior, when the
   first arc has at least two measurement components per unknown (WP4.10-I2). The reported
   first-arc result stays the estimator's own. A refit that does not converge is an error.
8. With outlier rejection, fit and mask minimise one truncated quadratic cost, and a prior that
   the arc contradicts at the 1e-4 level of chi-square is dropped (`lunar_od.arc_outliers`).

## Alternatives

- Relinearise the prior around the existing estimators (WP4.10 variants B to E): `INVALID_SETUP`.
- Keep the former handoff behind an option: refused, no compatibility layers.
- Refit every first arc: refused. With 7 two-way ranges for 6 unknowns the converged solution is
  worse than the early-stopped one (largest NEES/6 3.76 against 0.93).
- Test raw residuals at 3 sigma (WP4.10-I): an outlier in a short arc hides behind its leverage.
- Put the orbit-frame prior into `estimators.py`: it would change three estimators that other
  studies freeze, for one caller.

## Consequences

Formal results of later arcs change; earlier published tables that used them were not re-run.
The SR-UKF, `cold` and `hot` do not change. `sqrt_formal` gives no numerical benefit over
`formal` any more; it only reports the square-root factors.
