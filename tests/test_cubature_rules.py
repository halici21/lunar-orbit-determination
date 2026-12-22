"""L0 tests of the Gaussian cubature rules and of the ``point_rule`` hook of the sigma-point filters.

Oracles:
* standard-normal moments ``E prod u_i^k_i = prod (k_i - 1)!!`` for even ``k_i`` and 0 otherwise;
* on a linear model every rule reproduces the exact Kalman moments, so all rules agree with the
  unscented transform there;
* for ``y = x^2`` with ``x ~ N(m, s^2)``: ``E y = m^2 + s^2`` and ``Var y = 4 m^2 s^2 + 2 s^4``.
"""
from __future__ import annotations

import itertools
import math

import numpy as np
import pytest

from lunar_od.cubature_rules import cubature_points, unit_cubature_rule
from lunar_od.filters import (
    SquareRootUKFState,
    UKFState,
    UnscentedTransformConfig,
    sigma_points,
    square_root_ukf_predict,
    square_root_ukf_update,
    ukf_predict,
    ukf_update,
    unscented_mean_and_covariance,
)

RULES = (("cubature3", 3), ("cubature5", 5))
DIMENSIONS = range(1, 8)  # the filters run n = 6 (state), 7 (K_SRP) and more with bias states


def _gaussian_moment(exponents):
    return math.prod(0.0 if k % 2 else float(math.prod(range(k - 1, 0, -2))) for k in exponents)


def _multi_indices(n, max_degree):
    for degree in range(max_degree + 1):
        for combo in itertools.combinations_with_replacement(range(n), degree):
            yield tuple(combo.count(i) for i in range(n))


@pytest.mark.parametrize(("name", "degree"), RULES)
@pytest.mark.parametrize("n", DIMENSIONS)
def test_rule_integrates_every_monomial_up_to_its_degree(name, degree, n):
    rule = unit_cubature_rule(name, n)
    assert rule.degree == degree
    for exponents in _multi_indices(n, degree):
        value = float(np.sum(rule.weights * np.prod(rule.points ** np.asarray(exponents), axis=1)))
        # 1e-12 absolute: the moments are at most 3 and the sums have at most 99 terms of size
        # <= (n+2)^2 (pair points), so float64 round-off stays below ~1e-13.
        assert value == pytest.approx(_gaussian_moment(exponents), abs=1e-12), exponents


@pytest.mark.parametrize(("name", "degree"), RULES)
def test_rule_is_not_exact_one_even_degree_higher(name, degree):
    """The degree claim is sharp: the next even moment E u_1^(degree+1) is missed (n = 2).

    n = 2 because cubature3 gives E u_1^4 = n, which equals the Gaussian value 3 by coincidence at n = 3.
    """
    rule = unit_cubature_rule(name, 2)
    k = degree + 1
    value = float(np.sum(rule.weights * rule.points[:, 0] ** k))
    assert abs(value - _gaussian_moment((k, 0))) > 0.1


def test_weight_signs_and_point_counts():
    for n in DIMENSIONS:
        c3, c5 = unit_cubature_rule("cubature3", n), unit_cubature_rule("cubature5", n)
        assert c3.points.shape == (2 * n, n) and np.all(c3.weights > 0.0)
        assert c5.points.shape == (2 * n * n + 1, n)
        axis = c5.weights[1:2 * n + 1]
        assert np.all(axis < 0.0) if n > 4 else np.all(axis >= 0.0)


def test_points_reproduce_mean_and_covariance_for_any_square_root():
    rng = np.random.default_rng(5)
    a = rng.normal(size=(5, 5))
    p = a @ a.T + 5.0 * np.eye(5)
    mean = rng.normal(size=5) * 1e3
    roots = (np.linalg.cholesky(p), np.linalg.cholesky(p) @ np.linalg.qr(rng.normal(size=(5, 5)))[0])
    for name, _ in RULES:
        for root in roots:
            pts, wm, wc = cubature_points(mean, root, name)
            m, c = unscented_mean_and_covariance(pts, wm, wc)
            # 1e-10 relative: degree >= 2 makes both moments exact; round-off of ~1e3-sized points.
            np.testing.assert_allclose(m, mean, rtol=1e-12, atol=1e-9)
            np.testing.assert_allclose(c, p, rtol=1e-10, atol=1e-10)


def test_quadratic_map_variance_needs_the_fifth_degree_rule():
    m, s = 2.0, 0.5
    exact_mean, exact_var = m * m + s * s, 4 * m * m * s * s + 2 * s**4
    results = {}
    for name, _ in RULES:
        pts, wm, wc = cubature_points([m], [[s]], name)
        mean, cov = unscented_mean_and_covariance(pts ** 2, wm, wc)
        results[name] = (float(mean[0]), float(cov[0, 0]))
    assert results["cubature5"][0] == pytest.approx(exact_mean, rel=1e-14, abs=0.0)  # exact, few-term sums
    assert results["cubature5"][1] == pytest.approx(exact_var, rel=1e-13, abs=0.0)
    assert results["cubature3"][0] == pytest.approx(exact_mean, rel=1e-14, abs=0.0)  # degree 2 suffices for the mean
    # the third-degree rule gets E x^4 = 1 instead of 3 in one dimension: variance short by 2 s^4
    assert results["cubature3"][1] == pytest.approx(exact_var - 2 * s**4, rel=1e-13, abs=0.0)


def test_default_config_still_gives_the_unscented_layout():
    p = np.diag([4.0, 9.0, 1.0])
    default_pts, default_wm, default_wc = sigma_points(np.zeros(3), p, UnscentedTransformConfig())
    explicit = sigma_points(np.zeros(3), p, UnscentedTransformConfig(point_rule="unscented"))
    assert default_pts.shape == (7, 3)
    for got, want in zip(explicit, (default_pts, default_wm, default_wc)):
        assert np.array_equal(got, want)


def test_invalid_rule_and_dimension_are_rejected():
    with pytest.raises(ValueError, match="point_rule"):
        UnscentedTransformConfig(point_rule="cubature7")
    with pytest.raises(ValueError, match="unknown cubature rule"):
        unit_cubature_rule("gauss_hermite", 3)
    with pytest.raises(ValueError, match="positive integer"):
        unit_cubature_rule("cubature3", 0)
    with pytest.raises(ValueError, match="shape"):
        cubature_points(np.zeros(2), np.eye(3), "cubature3")


def _linear_problem():
    rng = np.random.default_rng(8)
    n = 6
    phi = np.eye(n) + 0.05 * rng.normal(size=(n, n))
    h = rng.normal(size=(2, n))
    a = rng.normal(size=(n, n))
    p = a @ a.T + np.eye(n)
    return phi, h, p, rng.normal(size=n), 0.01 * np.eye(n), np.diag([0.5, 2.0]), rng.normal(size=2)


@pytest.mark.parametrize("rule", ["cubature3", "cubature5"])
def test_rules_agree_with_the_unscented_filter_on_a_linear_model(rule):
    phi, h, p, x, q, r, z = _linear_problem()
    results = {}
    for name in ("unscented", rule):
        cfg = UnscentedTransformConfig(alpha=0.5, point_rule=name)
        pred, pts, wm, wc = ukf_predict(UKFState(x, p), lambda v: phi @ v, process_noise=q, config=cfg)
        upd, _ = ukf_update(pred, pts, wm, wc, z, lambda v: h @ v, r, config=cfg)
        sq_pred, sq_pts, swm, swc = square_root_ukf_predict(
            SquareRootUKFState(x, np.linalg.cholesky(p)), lambda v: phi @ v, process_noise=q, config=cfg)
        sq_upd, _ = square_root_ukf_update(sq_pred, sq_pts, swm, swc, z, lambda v: h @ v, r, config=cfg)
        results[name] = (upd.x, upd.p, sq_upd.x, sq_upd.sqrt_p @ sq_upd.sqrt_p.T)
    kalman_p = phi @ p @ phi.T + q
    gain = kalman_p @ h.T @ np.linalg.inv(h @ kalman_p @ h.T + r)
    kalman = (phi @ x + gain @ (z - h @ phi @ x), (np.eye(6) - gain @ h) @ kalman_p)
    for name in ("unscented", rule):
        x_std, p_std, x_sq, p_sq = results[name]
        # 1e-9: every rule is exact on a linear model; the bound covers the round-off of the
        # alpha = 0.5 unscented weights, Cholesky downdates and the explicit inverse of the oracle.
        for got_x, got_p in ((x_std, p_std), (x_sq, p_sq)):
            np.testing.assert_allclose(got_x, kalman[0], rtol=1e-9, atol=1e-9)
            np.testing.assert_allclose(got_p, kalman[1], rtol=1e-9, atol=1e-9)
