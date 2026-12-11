"""``lunar_od.arc_outliers``: outlier mask and prior check of the arc handoff (WP4.10-I2).

Oracles: the exhaustive minimum over every admissible mask, linear least squares, and the
chi-square quantile. Linear models only: no propagation, no SPICE.
"""
from __future__ import annotations

from itertools import combinations

import numpy as np
import pytest
from scipy.stats import chi2

from lunar_od import arc_handoff as ah
from lunar_od import arc_outliers as ao

NO_PRIOR = np.zeros((0, 2))
PRICE = ao.OUTLIER_SIGMA**2


def _cost(y: np.ndarray, design: np.ndarray, prior: np.ndarray, keep: np.ndarray) -> float:
    """Least cost for a fixed mask: kept residuals, the price of the others, and the prior."""
    rows, rhs = np.vstack([design[keep], prior]), np.concatenate([y[keep], np.zeros(len(prior))])
    return float(np.sum((rhs - rows @ np.linalg.lstsq(rows, rhs, rcond=None)[0]) ** 2) + PRICE * np.sum(~keep))


def _exhaustive(y: np.ndarray, design: np.ndarray, prior: np.ndarray, most: int) -> float:
    masks = []
    for count in range(most + 1):
        for out in combinations(range(y.size), count):
            masks.append(np.ones(y.size, bool))
            masks[-1][list(out)] = False
    return min(_cost(y, design, prior, m) for m in masks)


def _line(seed: int, size: int = 12, outliers: int = 2) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Unit-noise data on a straight line with gross errors; returns data, design and the errors' mask."""
    rng = np.random.default_rng(seed)
    design = np.column_stack([np.ones(size), np.linspace(-1.0, 1.0, size)])
    hit = np.zeros(size, bool)
    hit[rng.choice(size, outliers, replace=False)] = True
    y = design @ [5.0, -3.0] + rng.standard_normal(size)
    return y + hit * rng.choice([-1.0, 1.0], size) * rng.uniform(8.0, 20.0, size), design, hit


@pytest.mark.parametrize("size, outliers", [(12, 2), (16, 3)])
def test_mask_reaches_the_exhaustive_minimum(size, outliers):
    most = int(ao.MAX_OUTLIER_FRACTION * size)
    for seed in range(30):
        y, design, _ = _line(seed, size, outliers)
        everything = np.ones(size, bool)
        found = ao.outlier_mask(y, design, NO_PRIOR, np.zeros(2), everything)
        best = _exhaustive(y, design, NO_PRIOR, most)
        # two least-squares solutions of the same mask: round-off of costs below 1e3
        assert _cost(y, design, NO_PRIOR, found) == pytest.approx(best, abs=1e-9), seed


def test_mask_finds_an_outlier_that_hides_behind_its_own_leverage():
    """One far abscissa carries the error: its raw residual stays small, other residuals do not."""
    x = np.array([-1.0, -0.8, -0.6, -0.4, -0.2, 0.0, 0.2, 0.4, 0.6, 10.0])
    design, y = np.column_stack([np.ones(x.size), x]), np.zeros(x.size)
    y[-1] = 40.0
    raw = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
    assert abs(raw[-1]) < ao.OUTLIER_SIGMA                                     # the former rule keeps it
    kept = ao.outlier_mask(y, design, NO_PRIOR, np.zeros(2), np.ones(x.size, bool))
    np.testing.assert_array_equal(kept, np.arange(x.size) != x.size - 1)


def test_rejections_stay_inside_both_limits():
    rng = np.random.default_rng(5)
    design = np.column_stack([np.ones(20), np.linspace(-1.0, 1.0, 20)])
    wild = rng.uniform(-1e3, 1e3, 20)
    kept = ao.outlier_mask(wild, design, NO_PRIOR, np.zeros(2), np.ones(20, bool))
    assert np.sum(~kept) <= int(ao.MAX_OUTLIER_FRACTION * 20)
    # three components and two unknowns: no component can be spared
    few = ao.outlier_mask(wild[:3], design[:3], NO_PRIOR, np.zeros(2), np.ones(3, bool))
    assert few.all()


@pytest.mark.parametrize("bad", [[0], [0, 1]])
def test_search_goes_on_when_the_first_mask_rejects_too_many(bad):
    """Large errors spread over the first solution until more than 30 % looks bad (WP4.10-I2)."""
    size = 21
    design = np.column_stack([np.ones(size), np.linspace(-1.0, 1.0, size)])
    hit = np.isin(np.arange(size), bad)
    y = 60.0 * hit
    assert ao._LinearProblem(y, design, NO_PRIOR, np.zeros(2)).descend(np.ones(size, bool))[0] == np.inf
    np.testing.assert_array_equal(
        ao.outlier_mask(y, design, NO_PRIOR, np.zeros(2), np.ones(size, bool)), ~hit)


def test_no_admissible_mask_keeps_everything_and_warns(caplog):
    y = np.array([0.0, 1e3] * 10)                                             # half the data disagrees
    assert ao.outlier_mask(y, np.ones((20, 1)), np.zeros((0, 1)), np.zeros(1), np.ones(20, bool)).all()
    assert "all are kept" in caplog.text


# ---------------------------------------------------------------- fits with a prior

def _robust(y: np.ndarray, design: np.ndarray, prior: np.ndarray) -> ao.RobustFit:
    def rows(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        return y - design @ xi, design

    def solve(active: np.ndarray, factor: np.ndarray, start: np.ndarray) -> ah.MapFit:
        return ah.map_fit(lambda xi: (active * (y - design @ xi), active[:, None] * design), factor, start)
    return ao.robust_map_fit(rows, solve, y.size, prior, np.zeros(2))


def test_a_prior_that_agrees_is_kept_and_the_outliers_go():
    y, design, hit = _line(3)
    y = y - design @ [5.0, -3.0]                                              # truth at the prior mean
    prior = np.diag([2.0, 2.0])
    y = np.where(hit, y, 0.5 * y)                                             # good data stays below 3 sigma
    result = _robust(y, design, prior)
    assert result.prior_kept and result.fit.converged
    np.testing.assert_array_equal(result.active, ~hit)
    rows, rhs = np.vstack([design[~hit], prior]), np.concatenate([y[~hit], np.zeros(2)])
    # the fit stops at 0.01 sigma, but a linear problem is solved by its first step
    np.testing.assert_allclose(result.fit.xi, np.linalg.lstsq(rows, rhs, rcond=None)[0], atol=1e-9)


@pytest.mark.parametrize("factor, kept", [(0.98, True), (1.02, False)])
def test_prior_is_dropped_at_the_chi_square_limit(factor, kept, caplog):
    """Noise-free data and a prior at a known cost difference just inside or outside the limit."""
    size, scale = 12, 1.0
    design = np.column_stack([np.ones(size), np.linspace(-1.0, 1.0, size)])
    prior = scale * np.eye(2)
    # cost of data at a with the prior at 0: a' (N^-1 + P)^-1 a, with N = design' design, P = I
    unit = np.linalg.inv(np.linalg.inv(design.T @ design) + np.linalg.inv(prior.T @ prior))[0, 0]
    offset = np.sqrt(factor * chi2.isf(ao.PRIOR_FALSE_ALARM, 2) / unit)
    result = _robust(design @ [offset, 0.0], design, prior)
    assert result.prior_kept == kept and result.active.all()
    assert ("the prior is dropped" in caplog.text) != kept
    if not kept:
        np.testing.assert_allclose(result.fit.xi, [offset, 0.0], atol=1e-9)
        assert result.fit.rows.shape == (size, 2)                             # no prior rows in the posterior


def test_an_arc_with_little_data_cannot_drop_its_prior():
    design = np.array([[1.0, -1.0], [1.0, 0.0], [1.0, 1.0]])
    assert design.shape[0] < ao.COMPONENTS_PER_UNKNOWN * design.shape[1]
    assert _robust(design @ [100.0, 0.0], design, np.eye(2)).prior_kept


def test_a_mask_that_never_repeats_is_not_converged(monkeypatch):
    y, design, _ = _line(1)
    monkeypatch.setattr(ao, "outlier_mask", lambda *args: ~args[-1])
    costs = iter(range(100, 0, -1))

    def solve(active, factor, start):
        return ah.MapFit(np.zeros(2), design, np.zeros(2), 1e3 * next(costs), True, 1, 0, 0.0, "DECREMENT")
    result = ao._fit_with_mask(lambda xi: (y, design), solve, y.size, NO_PRIOR, np.zeros(2))
    assert not result.fit.converged and result.fit.detail == "OUTLIER_MASK_NOT_STABLE"
