"""Gaussian cubature rules for sigma-point filters: third degree (2n points) and fifth degree (2n^2 + 1).

A rule is a set of unit points ``u_i`` and weights ``w_i`` with ``sum_i w_i f(u_i) = E[f(u)]`` for
``u ~ N(0, I_n)`` and every polynomial ``f`` up to the rule's degree. Placed on ``N(m, P)`` with any square
root ``P = S S^T`` the points are ``m + S u_i``; mean and covariance weights are the same.

* ``cubature3``: ``u = +/- sqrt(n) e_i``, ``w = 1/(2n)`` (Arasaratnam & Haykin 2009, Section IV;
  reference key ``arasaratnam2009``). All weights are positive. There is no centre point.
* ``cubature5``: the centre, the axis points ``+/- sqrt(n+2) e_i`` and the pair points
  ``sqrt((n+2)/2) (+/- e_i +/- e_j)``, ``i < j``: ``2n^2 + 1`` points, the point count of the
  fifth-degree spherical-radial rule of Jia, Xin & Cheng (2013, Section 3; key ``jia2013``). The weights

      w_centre = 2/(n+2),   w_axis = (4-n)/(2(n+2)^2),   w_pair = 1/(n+2)^2

  were derived here from the moment equations ``sum w = 1``, ``E u_1^2 = 1``, ``E u_1^4 = 3`` and
  ``E u_1^2 u_2^2 = 1`` (odd moments vanish by symmetry); ``tests/test_cubature_rules.py`` checks every
  monomial up to degree 5. The axis weight is negative for ``n > 4``; the square-root filter handles
  negative weights with Cholesky downdates (``filters._unscented_sqrt_covariance``).

Compared with the scaled unscented transform (``filters.UnscentedTransformConfig``) these rules have no
tuning parameter: ``alpha``, ``beta`` and ``kappa`` are not used. ``cubature3`` is a third-degree rule like
the unscented transform with ``kappa = 0``; ``cubature5`` integrates fourth- and fifth-degree terms exactly,
so the difference between the two measures the nonlinearity that a third-degree rule misses.

Units: the points carry the units of the mean (m, m/s, ...); the weights are dimensionless.
"""
from __future__ import annotations

import itertools
import math
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray

__all__ = ["CUBATURE_RULE_NAMES", "CubatureRuleName", "UnitCubatureRule", "cubature_points", "unit_cubature_rule"]

CubatureRuleName = Literal["cubature3", "cubature5"]
CUBATURE_RULE_NAMES: tuple[str, ...] = ("cubature3", "cubature5")


@dataclass(frozen=True)
class UnitCubatureRule:
    """Points ``(N, n)`` and weights ``(N,)`` of a rule for ``N(0, I_n)``, exact up to ``degree``."""

    name: str
    degree: int
    points: NDArray[np.float64]
    weights: NDArray[np.float64]

    def __post_init__(self) -> None:
        if self.points.ndim != 2 or self.weights.shape != (self.points.shape[0],):
            raise ValueError("points must be (N, n) and weights (N,).")
        # sum w = 1 to 1e-14: at most 2n^2 + 1 = 99 terms (n <= 7 in this project) of size <= 1, so the
        # float64 sum carries a few hundred eps at most; a larger error is a wrong rule, not round-off.
        if abs(float(math.fsum(self.weights)) - 1.0) > 1e-14:
            raise ValueError("cubature weights must sum to one.")


def _cubature3(n: int) -> UnitCubatureRule:
    radius = math.sqrt(n)
    eye = np.eye(n)
    points = np.vstack([radius * eye, -radius * eye])
    return UnitCubatureRule("cubature3", 3, points, np.full(2 * n, 1.0 / (2 * n)))


def _cubature5(n: int) -> UnitCubatureRule:
    m = n + 2.0
    eye = np.eye(n)
    axis = math.sqrt(m) * np.vstack([eye, -eye])
    pairs = [
        math.sqrt(m / 2.0) * (si * eye[i] + sj * eye[j])
        for i, j in itertools.combinations(range(n), 2)
        for si, sj in ((1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0))
    ]
    pair_points = np.asarray(pairs, dtype=float).reshape(len(pairs), n)
    points = np.vstack([np.zeros((1, n)), axis, pair_points])
    weights = np.concatenate([
        [2.0 / m],
        np.full(2 * n, (4.0 - n) / (2.0 * m * m)),
        np.full(pair_points.shape[0], 1.0 / (m * m)),
    ])
    return UnitCubatureRule("cubature5", 5, points, weights)


def unit_cubature_rule(name: str, dimension: int) -> UnitCubatureRule:
    """Return the named rule for ``N(0, I_dimension)``."""
    if isinstance(dimension, bool) or not isinstance(dimension, (int, np.integer)) or dimension < 1:
        raise ValueError("dimension must be a positive integer.")
    if name == "cubature3":
        return _cubature3(int(dimension))
    if name == "cubature5":
        return _cubature5(int(dimension))
    raise ValueError(f"unknown cubature rule {name!r}; expected one of {CUBATURE_RULE_NAMES}.")


def cubature_points(
    mean: ArrayLike,
    sqrt_covariance: ArrayLike,
    name: str,
) -> tuple[NDArray[np.float64], NDArray[np.float64], NDArray[np.float64]]:
    """Return ``(points, wm, wc)`` of the named rule on ``N(mean, S S^T)``, ``S = sqrt_covariance``.

    The return layout is that of ``filters.sigma_points``; ``wm`` and ``wc`` are equal (separate arrays).
    """
    x = np.asarray(mean, dtype=float).reshape(-1)
    s = np.asarray(sqrt_covariance, dtype=float)
    if s.shape != (x.size, x.size):
        raise ValueError("sqrt_covariance shape must match mean size.")
    rule = unit_cubature_rule(name, x.size)
    points = x[None, :] + rule.points @ s.T
    return points, rule.weights.copy(), rule.weights.copy()
