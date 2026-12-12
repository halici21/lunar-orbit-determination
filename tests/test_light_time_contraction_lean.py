"""One-way light-time iteration: v/c contraction and residual error bound (Lean-proved).

`solve_one_way_light_time` iterates ``tau <- g(tau) = |x(t_r - tau) - o| / c``.
For a target whose speed is at most ``v < c``, linear algebra gives:

* LT-1/LT-2: ``g`` is a contraction with constant ``k = v/c``; successive
  updates shrink by at least ``k``.
* LT-3/LT-5: the light-time equation has one solution ``tau*``, and for ANY
  value ``tau`` the error obeys ``|tau - tau*| <= |tau - g(tau)| / (1 - k)``:
  the FA-03A equation residual is an honest error bound, converged or not.
* LT-7: the number of iterations to reach the update tolerance follows the
  geometric bound ``k**(i-1) * |first update| <= tol``.
* LT-8: with ``v <= 30 km/s`` and the production equation tolerance
  ``1e-11 s`` the error is below ``1.0002e-11 s``.

These are machine-checked in Lean 4 + Mathlib (project ``lean_spec``, outside
this repository): ``LunarSpec.lightTimeMap_dist_le``,
``LunarSpec.lightTime_contracting``, ``LunarSpec.lightTime_existsUnique``,
``LunarSpec.lightTime_error_le_residual``, ``LunarSpec.lightTime_apriori_le``
and ``LunarSpec.lightTime_production_tolerance``. These tests check that the
production solver behaves as the theorems describe.

Oracle: for a target in uniform linear motion ``x(t) = x0 + u t`` the light-time
equation ``|d - u tau| = c tau`` with ``d = x0 + u t_r - o`` is the quadratic
``(c**2 - v**2) tau**2 + 2 (d . u) tau - |d|**2 = 0``; its positive root is
evaluated in 60-digit ``decimal`` arithmetic from the exact float inputs. The
oracle shares no code with the iterative solver.

Units: SI (m, m/s, s). Geometry: Earth-Moon distance scale (|d| ~ 3.84e8 m,
tau ~ 1.28 s). Kernel-free.
"""
from __future__ import annotations

import math
from decimal import Decimal, getcontext

import numpy as np
import numpy.typing as npt
import pytest

from lunar_od.constants import SPEED_OF_LIGHT_M_S as C_LIGHT_MPS
from lunar_od.measurements import (
    ONE_WAY_LIGHT_TIME_EQUATION_TOLERANCE_S,
    ONE_WAY_LIGHT_TIME_TOLERANCE_S,
    solve_one_way_light_time,
)

RECEIVE_TIME_S = 1000.0
OBSERVER_M = np.array([6.378e6, -1.2e5, 3.0e4])
TARGET_AT_ZERO_M = np.array([3.84e8, 2.0e7, -1.5e7])

# float64 rounding of the solver's own arithmetic: |r|/c for |r| ~ 3.84e8 m
# carries a few ulp (eps = 2.2e-16) relative error, ~1e-15 s on tau ~ 1.28 s;
# the target position x0 + u t rounds at ulp(3.84e8 m) = 6e-8 m = 2e-16 s.
# 1e-14 s keeps a factor ~8 margin. It is added to every exact-arithmetic bound.
ROUND_S = 1e-14

# Target speeds: lunar orbiter in a Moon-centred frame (2 km/s), the LT-8 bound
# (30 km/s) and an extreme 0.01 c that makes k large enough to observe.
SPEEDS_MPS = [2.0e3, 3.0e4, 0.01 * C_LIGHT_MPS]


def _velocity(speed: float, seed: int) -> npt.NDArray[np.float64]:
    rng = np.random.default_rng(seed)
    direction = rng.standard_normal(3)
    return speed * direction / np.linalg.norm(direction)


def _trajectory(velocity: npt.NDArray[np.float64], log: list[float] | None = None):
    def position(t: float) -> npt.NDArray[np.float64]:
        if log is not None:
            log.append(float(t))
        return TARGET_AT_ZERO_M + velocity * t
    return position


def _exact_light_time(velocity: npt.NDArray[np.float64]) -> float:
    """Positive root of (c^2 - v^2) tau^2 + 2 (d.u) tau - |d|^2 = 0, 60 digits."""
    getcontext().prec = 60
    c = Decimal(C_LIGHT_MPS)
    tr = Decimal(RECEIVE_TIME_S)
    u = [Decimal(float(x)) for x in velocity]
    d = [Decimal(float(x0)) + ui * tr - Decimal(float(o))
         for x0, ui, o in zip(TARGET_AT_ZERO_M, u, OBSERVER_M)]
    a = c * c - sum(ui * ui for ui in u)
    b = sum(di * ui for di, ui in zip(d, u))
    cc = sum(di * di for di in d)
    return float((-b + (b * b + a * cc).sqrt()) / a)


@pytest.mark.parametrize("speed", SPEEDS_MPS)
def test_converged_light_time_error_is_bounded_by_the_equation_residual(speed):
    """LT-3/LT-5/LT-8: |tau - tau*| <= residual / (1 - v/c), and < 1.0002e-11 s."""
    velocity = _velocity(speed, seed=7)
    k = speed / C_LIGHT_MPS
    sol = solve_one_way_light_time(RECEIVE_TIME_S, OBSERVER_M, _trajectory(velocity))
    exact = _exact_light_time(velocity)
    assert sol.converged
    assert sol.equation_residual_s <= ONE_WAY_LIGHT_TIME_EQUATION_TOLERANCE_S
    error = abs(sol.light_time_s - exact)
    assert error <= sol.equation_residual_s / (1.0 - k) + ROUND_S
    if speed <= 3.0e4:
        assert error < 1.0002e-11


def test_residual_bounds_the_error_of_an_unconverged_iterate():
    """LT-5 holds for any tau: stop after one iteration at 0.01 c."""
    speed = 0.01 * C_LIGHT_MPS
    velocity = _velocity(speed, seed=7)
    k = speed / C_LIGHT_MPS
    sol = solve_one_way_light_time(
        RECEIVE_TIME_S, OBSERVER_M, _trajectory(velocity), max_iter=1)
    exact = _exact_light_time(velocity)
    assert not sol.converged
    error = abs(sol.light_time_s - exact)
    # The iterate is far from converged (the bound is not tested on noise).
    assert error > 1e3 * ROUND_S
    assert error <= sol.equation_residual_s / (1.0 - k) + ROUND_S


def _iterates(log: list[float]) -> list[float]:
    """Light-time iterates from the epochs the solver queried.

    Query order: t_r (start, tau = 0), then t_r - tau_i for each loop iterate,
    then one final re-query at the accepted epoch (a repeat, dropped).
    """
    return [RECEIVE_TIME_S - t for t in log[:-1]]


@pytest.mark.parametrize("speed", SPEEDS_MPS)
@pytest.mark.parametrize("radial", [False, True])
def test_successive_updates_contract_by_v_over_c(speed, radial):
    """LT-1/LT-2: |Delta_{i+1}| <= (v/c) |Delta_i|; radial motion attains v/c.

    For motion along the line of sight g(tau) = (|d| - v tau)/c is affine with
    slope -v/c, so the update ratio equals v/c: the bound is sharp.
    """
    if radial:
        d = TARGET_AT_ZERO_M - OBSERVER_M
        velocity = speed * d / np.linalg.norm(d)
    else:
        velocity = _velocity(speed, seed=11)
    k = speed / C_LIGHT_MPS
    log: list[float] = []
    sol = solve_one_way_light_time(RECEIVE_TIME_S, OBSERVER_M, _trajectory(velocity, log))
    assert sol.converged
    taus = _iterates(log)
    deltas = [abs(b - a) for a, b in zip(taus, taus[1:])]
    # The start value tau = 0 is a point like any other, so contraction applies
    # to every step. Iterates are recovered from the queried epochs t_r - tau,
    # which round at ulp(1e3 s) = 1.1e-13 s each: additive 2 ulp per difference.
    ulp_epoch = math.ulp(RECEIVE_TIME_S)
    for prev, nxt in zip(deltas, deltas[1:]):
        assert nxt <= k * prev + 2.0 * ulp_epoch
    if radial:
        # Ratio error from epoch rounding: 2 ulp in deltas[2], 2 ulp in deltas[1].
        ratio = deltas[2] / deltas[1]
        assert abs(ratio - k) <= 4.0 * ulp_epoch / deltas[1] * (1.0 + k)


@pytest.mark.parametrize("speed", SPEEDS_MPS)
def test_iteration_count_follows_the_geometric_bound(speed):
    """LT-7: iterations <= smallest i with k**(i-1) * |first loop update| <= tol."""
    velocity = _velocity(speed, seed=7)
    k = speed / C_LIGHT_MPS
    log: list[float] = []
    sol = solve_one_way_light_time(RECEIVE_TIME_S, OBSERVER_M, _trajectory(velocity, log))
    taus = _iterates(log)
    first_update = abs(taus[2] - taus[1])
    tol = ONE_WAY_LIGHT_TIME_TOLERANCE_S
    bound = 1
    while k ** (bound - 1) * first_update > tol:
        bound += 1
    assert sol.iterations <= bound
