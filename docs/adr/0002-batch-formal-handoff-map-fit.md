# ADR 0002 — Batch formal handoff by one orbit-frame MAP fit

- Status: Accepted. WP4.10-I3 (decisions 3 and 9) gave `QUALIFIED_FOR_PRODUCTION` on 2026-12-16
  ([report](../../studies/phase17/reports/wp4_10i3_formal_handoff.md)). The two earlier candidates gave
  `NOT_QUALIFIED`: WP4.10-I on G1 ([report](../../studies/phase17/reports/wp4_10i_formal_handoff.md)), WP4.10-I2
  on G3 in the held-out P9 orbit only ([report](../../studies/phase17/reports/wp4_10i2_formal_handoff.md))
- Date: 2026-12-11, amended 2026-12-14, accepted 2026-12-16
- Plans: [WP4.10-I](../../studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.md), its repair
  [WP4.10-I2](../../studies/phase17/configs/wp4_10i2_formal_handoff_predeclaration.md) and the second repair
  [WP4.10-I3](../../studies/phase17/configs/wp4_10i3_formal_handoff_predeclaration.md)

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
3. Without a caller's matrix, process noise of 0.01 m and 1e-6 m/s (1 sigma) is added between arcs
   (WP4.10-I3; 0.1 m and 1e-5 m/s before). WP4.10-I2 found that the 0.1 m term caps the accuracy of a
   long chain (held-out P9).
4. The handoff integrates at rtol/atol of at most 1e-11/1e-12.
5. A rejected step ends the fit when the correction left is at most 0.1 sigma (HARDEN-D27 rule).
6. A covariance that is not positive definite is an error, not a repaired value.
7. The second arc receives a refit of the first one, run to convergence without a prior, when the
   first arc has at least two measurement components per unknown (WP4.10-I2). The reported
   first-arc result stays the estimator's own. A refit that does not converge is an error.
8. With outlier rejection, fit and mask minimise one truncated quadratic cost, and a prior that
   the arc contradicts at the 1e-4 level of chi-square is dropped (`lunar_od.arc_outliers`).
9. When arcs 1 and 2 together have at least two measurement components per unknown, they are
   fitted together without a prior at the first epoch of arc 1 (WP4.10-I3), and that fit replaces
   the refit of decision 7. Arc 2 reports it propagated to its own first epoch, without process
   noise; arc 3 receives it propagated from the first epoch of arc 1, with process noise added
   once. Arc 2's rows come from the state and STM propagated from that epoch, each arc on its own
   grid. The joint fit alone integrates at rtol/atol 1e-13/1e-14: at 1e-11/1e-12 its cost over the
   8-26 h span carried integration noise near the stopping limit, and fits ended at the damping
   limit at their minimum. Its two propagations (to arc 2 and to arc 3) integrate at the same
   tolerances (amendment A3): at 1e-11/1e-12 their error, 14-40 mm at arc 3 in P3, reached
   0.4-0.7 posterior sigma of the thin joint covariance. Every later prior is propagated at the same
   tolerances too (amendment A4): at 1e-11 the error still reached 0.06 sigma by arc 12 in P3. The
   arc fits keep the handoff tolerances.

## Alternatives

- Relinearise the prior around the existing estimators (WP4.10 variants B to E): `INVALID_SETUP`.
- Keep the former handoff behind an option: refused, no compatibility layers.
- Refit every first arc: refused. With 7 two-way ranges for 6 unknowns the converged solution is
  worse than the early-stopped one (largest NEES/6 3.76 against 0.93).
- Test raw residuals at 3 sigma (WP4.10-I): an outlier in a short arc hides behind its leverage.
- Put the orbit-frame prior into `estimators.py`: it would change three estimators that other
  studies freeze, for one caller.
- Start the joint fit from the batch estimate of arc 1 alone at the handoff tolerances (WP4.10-I3
  C2-W): two failed fits remained on other trials; the cause was the integration noise of
  decision 9, not the start.
- Join the grids of arcs 1 and 2 into one arc: the event solver would interpolate across the
  4-24 h gap (WP4.10-I3 amendment A1).

## Consequences

Formal results of later arcs change; earlier published tables that used them were not re-run.
The SR-UKF, `cold` and `hot` do not change. `sqrt_formal` gives no numerical benefit over
`formal` any more; it only reports the square-root factors.

The qualification covers synthetic data with matched force models. Single trials with outliers can still
be overconfident (three trials with NEES/6 of 25 to 60 in the confirmation run), and the reported first
arc stays the estimator's own result, outside the qualified handoff.
