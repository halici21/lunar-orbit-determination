"""Outlier rejection and prior check of the arc-to-arc handoff (:mod:`lunar_od.arc_handoff`).

Fit and rejection mask minimise one cost: the squared whitened residual of every kept
component, ``limit**2`` for every rejected one, and the squared prior residual. This is the
truncated quadratic loss of ``hinich_talwar_1975``. A test on the raw residual alone misses
an outlier that has pulled the solution of a short arc towards itself.

When the measurements of one arc contradict its prior, the prior carries the error of an
earlier arc, and it is dropped.

Residuals are whitened (dimensionless); the unknowns are the fit coordinates of
:mod:`lunar_od.arc_handoff`.
"""
from __future__ import annotations

import logging
from collections.abc import Callable
from dataclasses import dataclass, replace
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import NDArray
from scipy.stats import chi2

if TYPE_CHECKING:
    from lunar_od.arc_handoff import MapFit

__all__ = [
    "COMPONENTS_PER_UNKNOWN",
    "MAX_OUTLIER_FRACTION",
    "OUTLIER_SIGMA",
    "PRIOR_FALSE_ALARM",
    "RobustFit",
    "outlier_mask",
    "robust_map_fit",
]

FloatArray = NDArray[np.float64]
BoolArray = NDArray[np.bool_]
#: Whitened residual and whitened design at a point of the fit coordinates.
Rows = Callable[[FloatArray], tuple[FloatArray, FloatArray]]
#: ``solve(active, prior_factor, start)``: the MAP fit of the active components.
Solve = Callable[[BoolArray, FloatArray, FloatArray], "MapFit"]

_LOGGER = logging.getLogger(__name__)

#: Outlier limits of the range-rate and two-way range estimators (their default arguments).
OUTLIER_SIGMA, MAX_OUTLIER_FRACTION = 3.0, 0.30
#: Probability, per arc, of dropping a prior that is right (WP4.10-I2).
PRIOR_FALSE_ALARM = 1e-4
#: Below this redundancy an arc can neither judge its prior nor replace it (WP4.10-I2).
COMPONENTS_PER_UNKNOWN = 2
MAX_MASK_ROUNDS = 10
#: A descent step, and one more rejection, must lower the cost by at least this much.
_DESCENT_TOL, _SEARCH_TOL = 1e-9, 1e-6


@dataclass(frozen=True)
class RobustFit:
    """The fit, the components it used, and whether its prior was kept."""

    fit: MapFit
    active: BoolArray
    prior_kept: bool = True

    @property
    def total_cost(self) -> float:
        """Cost of the fit with the price of its rejected components."""
        return self.fit.cost + OUTLIER_SIGMA**2 * float(np.count_nonzero(~self.active))


class _LinearProblem:
    """The truncated quadratic problem linearised at ``xi``, in equilibrated columns."""

    def __init__(self, residual: FloatArray, design: FloatArray, prior_factor: FloatArray, xi: FloatArray):
        size = np.linalg.norm(np.vstack([design, prior_factor]), axis=0)
        self.residual, self.design = residual, design / size
        self.prior, self.prior_residual = prior_factor / size, -prior_factor @ xi
        # one more row than unknowns must stay: without that the arc cannot show an outlier
        spare = residual.size + len(prior_factor) - xi.size - 1
        self.most_rejected = min(int(MAX_OUTLIER_FRACTION * residual.size), max(0, spare))

    def descend(self, keep: BoolArray) -> tuple[float, BoolArray]:
        """Alternate solution and mask from ``keep`` until the cost stops falling.

        The cost is infinite when a mask rejects more than ``most_rejected`` components.
        """
        cost = np.inf
        while True:
            rows = np.vstack([self.design[keep], self.prior])
            step = np.linalg.lstsq(rows, np.concatenate([self.residual[keep], self.prior_residual]), rcond=None)[0]
            after = self.residual - self.design @ step
            renewed = np.abs(after) <= OUTLIER_SIGMA
            if np.count_nonzero(~renewed) > self.most_rejected:
                return np.inf, keep
            new = float(np.sum(np.minimum(after**2, OUTLIER_SIGMA**2))
                        + np.sum((self.prior_residual - self.prior @ step) ** 2))
            if np.array_equal(renewed, keep) or new >= cost - _DESCENT_TOL:
                return new, renewed
            cost, keep = new, renewed

    def reject_the_worst(self) -> tuple[float, BoolArray]:
        """Descend after rejecting the worst component, one at a time, until a mask is admissible.

        The worst component is the one whose removal lowers the least-squares cost the most.
        """
        keep, best = np.ones(self.residual.size, bool), (np.inf, np.ones(self.residual.size, bool))
        for _ in range(self.most_rejected):
            q, _ = np.linalg.qr(np.vstack([self.design[keep], self.prior]))
            rhs = np.concatenate([self.residual[keep], self.prior_residual])
            after, leverage = rhs - q @ (q.T @ rhs), np.sum(q**2, axis=1)
            gain = (after**2 / np.maximum(1.0 - leverage, 1e-12))[:np.count_nonzero(keep)]
            keep[np.flatnonzero(keep)[np.argmax(gain)]] = False
            best = self.descend(keep)
            if np.isfinite(best[0]):
                break
        return best


def outlier_mask(residual: FloatArray, design: FloatArray, prior_factor: FloatArray, xi: FloatArray,
                 active: BoolArray) -> BoolArray:
    """Components to keep, for the problem linearised at ``xi``.

    ``residual`` and ``design`` are whitened and cover every component; ``active`` is the
    present mask. The search descends from that mask and from all components; when both reject
    too many, it rejects the worst component until a mask is admissible. Then it rejects one
    more component at a time while the cost falls. It is a local search, not a proof of the
    global minimum. With no admissible mask it keeps everything and logs a warning.
    """
    problem, everything = _LinearProblem(residual, design, prior_factor, xi), np.ones(residual.size, bool)
    best = min((problem.descend(start) for start in (active, everything)), key=lambda c: c[0])
    best = best if np.isfinite(best[0]) else problem.reject_the_worst()
    while problem.most_rejected > 0:
        challenger = best
        for i in np.flatnonzero(best[1]):
            start = best[1].copy()
            start[i] = False
            trial = problem.descend(start)
            challenger = trial if trial[0] < challenger[0] else challenger
        if not challenger[0] < best[0] - _SEARCH_TOL:
            break
        best = challenger
    if np.isfinite(best[0]):
        return best[1]
    if problem.most_rejected > 0:
        _LOGGER.warning("more components look like outliers than may be rejected (%d of %d); all are kept",
                        problem.most_rejected, residual.size)
    return everything


def _fit_with_mask(rows: Rows, solve: Solve, components: int, prior_factor: FloatArray, start: FloatArray) -> RobustFit:
    """Fit and mask in turn; a new mask is taken only when the whole cost falls."""
    best = RobustFit(solve(np.ones(components, bool), prior_factor, start), np.ones(components, bool))
    for _ in range(MAX_MASK_ROUNDS):
        active = outlier_mask(*rows(best.fit.xi), prior_factor, best.fit.xi, best.active)
        if np.array_equal(active, best.active):
            return best
        trial = RobustFit(solve(active, prior_factor, best.fit.xi), active)
        if not trial.total_cost < best.total_cost:
            return best
        best = trial
    return replace(best, fit=replace(best.fit, converged=False, detail="OUTLIER_MASK_NOT_STABLE"))


def _without_contradicted_prior(rows: Rows, solve: Solve, kept: RobustFit) -> RobustFit:
    """``kept``, or the fit without its prior when the prior costs more than chi-square(n) allows."""
    xi, n, none = kept.fit.xi, kept.fit.xi.size, np.zeros((0, kept.fit.xi.size))
    if kept.active.size < COMPONENTS_PER_UNKNOWN * n:
        return kept
    critical = float(chi2.isf(PRIOR_FALSE_ALARM, n))
    residual, design = rows(xi)
    active = outlier_mask(residual, design, none, xi, kept.active)
    linear = _LinearProblem(residual[active], design[active], none, xi)
    step = np.linalg.lstsq(linear.design, linear.residual, rcond=None)[0]
    free = (float(np.sum((linear.residual - linear.design @ step) ** 2))
            + OUTLIER_SIGMA**2 * np.count_nonzero(~active))
    if kept.total_cost - free <= critical:                   # linear screen: no propagation needed
        return kept
    alone = RobustFit(solve(active, none, xi), active)
    if not alone.fit.converged or kept.total_cost - alone.total_cost <= critical:
        return kept
    _LOGGER.warning("the measurements contradict the prior of this arc (cost difference %.1f, limit %.1f); "
                    "the prior is dropped", kept.total_cost - alone.total_cost, critical)
    return replace(_fit_with_mask(rows, solve, active.size, none, alone.fit.xi), prior_kept=False)


def robust_map_fit(rows: Rows, solve: Solve, components: int, prior_factor: FloatArray,
                   start: FloatArray) -> RobustFit:
    """MAP fit with outlier rejection from ``start``; drops a prior that the arc contradicts.

    ``rows(xi)`` gives the whitened residual and design of all ``components``. A prior factor
    without rows means no prior.
    """
    kept = _fit_with_mask(rows, solve, components, prior_factor, start)
    return _without_contradicted_prior(rows, solve, kept) if len(prior_factor) else kept
