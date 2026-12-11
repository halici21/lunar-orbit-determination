# ADR 0002 — Batch formal handoff by one orbit-frame MAP fit

- Status: Proposed. The owner approved the plan on 2026-12-11; the confirmation run gave `NOT_QUALIFIED`
  ([report](../../studies/phase17/reports/wp4_10i_formal_handoff.md)), so this is not on `main`
- Date: 2026-12-11
- Plan: [WP4.10-I predeclaration](../../studies/phase17/configs/wp4_10i_formal_handoff_predeclaration.md)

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

## Alternatives

- Relinearise the prior around the existing estimators (WP4.10 variants B to E): `INVALID_SETUP`.
- Keep the former handoff behind an option: refused, no compatibility layers.
- Put the orbit-frame prior into `estimators.py`: it would change three estimators that other
  studies freeze, for one caller.

## Consequences

Formal results of later arcs change; earlier published tables that used them were not re-run.
The SR-UKF, `cold` and `hot` do not change. `sqrt_formal` gives no numerical benefit over
`formal` any more; it only reports the square-root factors.
