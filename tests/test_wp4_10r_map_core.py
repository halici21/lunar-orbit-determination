"""WP4.10-R: orbit-frame state map, the MAP solver and the verdict rule.

Oracles: the inverse map of WP4.10, central differences, the linear least-squares
solution and a closed-form curved valley. No SPICE.
"""
from __future__ import annotations

import json

import numpy as np
import pytest

import wp4_10_handoff_core as core
import wp4_10r_formal_handoff as driver
import wp4_10r_map_core as mapcore
from lunar_od.estimators import _safe_information_from_covariance
from lunar_od.ephemeris_generation import gravitational_parameters
from lunar_od.orbit import coe2rv

SPEC = driver.load_spec()
LIMITS = SPEC["thresholds"]
LLO = np.array([1.2e6, -1.1e6, 0.8e6, 700.0, 1100.0, 450.0])      # low lunar orbit, m and m/s
XI = np.array([2e-2, -1e-2, 3e-2, 250.0, 0.4, -0.3])              # rad, m, m/s


@pytest.mark.parametrize("scale", [0.0, 1e-4, 1.0])
def test_state_map_inverts_the_coordinates(scale):
    xi = core.orbit_frame_coordinates(mapcore.orbit_frame_state(scale * XI, LLO), LLO)
    np.testing.assert_allclose(xi[:3], scale * XI[:3], rtol=0, atol=1e-14)    # rad, float64 round-off
    np.testing.assert_allclose(xi[3:], scale * XI[3:], rtol=0, atol=2e-9)     # m, eps * 2e6 m


@pytest.mark.parametrize("scale", [0.0, 1e-4, 1.0])
def test_state_jacobian_matches_central_differences(scale):
    """scale 1e-4 uses the small-angle series, scale 1 the closed form."""
    jac = mapcore.orbit_frame_state_jacobian(scale * XI, LLO)
    size = np.array([np.linalg.norm(LLO[:3])] * 3 + [np.linalg.norm(LLO[3:])] * 3)
    for i, h in enumerate([1e-5] * 3 + [10.0, 1e-2, 1e-2]):
        e = np.zeros(6)
        e[i] = h
        fd = (mapcore.orbit_frame_state(scale * XI + e, LLO) - mapcore.orbit_frame_state(scale * XI - e, LLO)) / (2 * h)
        # relative to the state: truncation h^2/6 = 2e-11, round-off eps/h = 2e-11
        np.testing.assert_allclose(jac[:, i] / size, fd / size, rtol=0, atol=1e-10)


def test_linear_problem_gives_the_least_squares_solution_and_covariance():
    rng = np.random.default_rng(11)
    units = np.array([1e-6, 1e-6, 1e-5, 10.0, 1e-2, 1e-3])
    design, y = rng.standard_normal((20, 6)) / units, rng.standard_normal(20)
    r = np.triu(rng.standard_normal((6, 6)) + 3.0 * np.eye(6)) / units
    fit = mapcore.map_fit(lambda xi: (y - design @ xi, design), r, max_iter=10, tol_sigma=1e-6)
    information = design.T @ design + r.T @ r
    expected = np.linalg.solve(information, design.T @ y)
    sigma = np.sqrt(np.diag(np.linalg.inv(information)))
    assert fit.converged and fit.rejected == 0
    # normal equations in units spread over 1e7: their own error is about 1e-9 sigma
    np.testing.assert_allclose(fit.xi / sigma, expected / sigma, atol=1e-7)
    np.testing.assert_allclose(fit.covariance / np.outer(sigma, sigma),
                               np.linalg.inv(information) / np.outer(sigma, sigma), atol=1e-7)


def test_step_control_follows_a_curved_valley_that_full_steps_leave():
    """Rosenbrock valley with a weak prior: full steps raise the cost; the solver rejects them."""
    def model(xi: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        x, y = xi
        return np.array([1.0 - x, 10.0 * (x * x - y)]), np.array([[1.0, 0.0], [-20.0 * x, 10.0]])

    prior = 1e-6 * np.eye(2)
    fits = [mapcore.map_fit(model, prior, max_iter=200, tol_sigma=1e-8, start=np.array(s))
            for s in ([0.0, 0.0], [-1.2, 1.0])]
    for fit in fits:
        assert fit.converged
        assert fit.rejected > 0
        np.testing.assert_allclose(fit.xi, [1.0, 1.0], atol=1e-6)     # prior pull is about 1e-12


def test_unconverged_fit_is_reported():
    fit = mapcore.map_fit(lambda xi: (np.array([1.0 - xi[0] ** 3]), np.array([[3.0 * xi[0] ** 2]])),
                          np.array([[1e-3]]), max_iter=1, tol_sigma=1e-9, start=np.array([5.0]))
    assert not fit.converged


XI_SIGMA = [1e-3, 5e-4, 1e-3, 1e-1, 1e-5, 1e-5]                  # rad, m, m/s


def _covariance() -> np.ndarray:
    """Cartesian covariance of a weak rotation and tight in-plane terms; the production floor is active."""
    to_state = mapcore.orbit_frame_state_jacobian(np.zeros(6), LLO)
    sigma = np.array(XI_SIGMA)
    return to_state @ np.diag(sigma**2) @ to_state.T


def test_prior_factor_recovers_the_orbit_frame_sigmas_where_the_floor_does_not():
    p = _covariance()
    assert core.floor_ratio(p) < 1.0
    r = driver.prior_factor(p, LLO)
    sigma = np.sqrt(np.diag(np.linalg.inv(r.T @ r)))
    # P is rounded in Cartesian components: eps * (1.6 m/s)^2 / (1e-5 m/s)^2 is 6e-6 relative
    np.testing.assert_allclose(sigma, XI_SIGMA, rtol=1e-4)
    to_state = mapcore.orbit_frame_state_jacobian(np.zeros(6), LLO)
    floored = np.linalg.inv(to_state.T @ _safe_information_from_covariance(p) @ to_state)
    assert np.sqrt(floored[5, 5]) > 10.0 * XI_SIGMA[5]


def test_prior_factor_does_not_depend_on_units():
    assert driver.unit_error(_covariance(), LLO) <= LIMITS["unit_invariance_max"]


def test_v0_needs_both_bounds_inside_the_limits():
    z, limits = LIMITS["v0_z_one_sided"], LIMITS["v0_limits"]
    spread = np.tile([-0.5, 0.5], 500)                                # standard error 0.0158
    assert driver.equivalence(1.06 + spread, limits, z)["pass"]
    assert not driver.equivalence(1.14 + spread, limits, z)["pass"]   # upper bound 1.166
    assert not driver.equivalence(0.86 + spread, limits, z)["pass"]
    assert not driver.equivalence(1.0 + 10.0 * spread, limits, z)["pass"]     # too uncertain to claim


def _records(bad_arc: int | None = None) -> dict[str, dict[str, np.ndarray]]:
    trials, arcs = 20, 12
    out = {}
    for v in SPEC["design"]["variants"]:
        good = np.ones((trials, arcs), bool)
        if v == "M1_MAP" and bad_arc is not None:
            good[:2, bad_arc] = False                                 # 10 % at one arc, 0.8 % overall
        out[v] = {"error": np.ones((trials, arcs, 6)), "nees": np.ones((trials, arcs)),
                  "nees_cartesian": np.ones((trials, arcs)), "converged": good,
                  "unit_error": np.zeros((trials, arcs - 1))}
    out["A_FLOOR_Q0"]["nees"] = np.full((trials, arcs), 3.0)
    return out


def _evaluate(records: dict, restart: float = 0.0) -> dict:
    first = 1.0 + np.tile([-0.5, 0.5], 500)
    return driver.evaluate(records, first, True, np.zeros(3), np.array([restart]), LIMITS)


def test_convergence_gate_looks_at_every_arc():
    result = _evaluate(_records(bad_arc=1))
    assert not result["candidates"]["M1_MAP"]["gates"]["G5_convergence"]
    assert result["candidates"]["M2_MAP_QSMALL"]["pass"]


def test_verdict_uses_the_gated_scenarios_and_the_predeclared_order():
    order = SPEC["decision"]["preference"]
    ok, second, invalid = _evaluate(_records()), _evaluate(_records(bad_arc=1)), _evaluate(_records(), restart=1.0)
    assert driver.verdict({"S1": ok, "S3": ok}, ["S1", "S3"], order) == "QUALIFIED_M1_MAP"
    assert driver.verdict({"S1": ok, "S3": second}, ["S1", "S3"], order) == "QUALIFIED_M2_MAP_QSMALL"
    assert driver.verdict({"S1": ok, "S3": invalid}, ["S1", "S3"], order) == "INVALID_SETUP"
    assert driver.verdict({"S1": ok, "S3": invalid}, ["S1"], order) == "QUALIFIED_M1_MAP"
    quiet = {**ok, "defect_seen": False}
    assert driver.verdict({"S1": quiet}, ["S1"], order) == "DEFECT_NOT_REPRODUCED"


def test_held_out_state_matches_the_declared_elements():
    radius, rad = 1737.4e3, np.radians
    peri, apo = radius + 50e3, radius + 300e3
    r, v = coe2rv((peri + apo) / 2, (apo - peri) / (apo + peri), rad(30), rad(60), rad(45), rad(90),
                  gravitational_parameters()[0])
    declared = SPEC["design"]["scenarios"]["S3_HELD_OUT"]["initial_state_mci_m_mps"]
    np.testing.assert_allclose(declared[:3], r, rtol=0, atol=1e-3)    # declared to 1 mm
    np.testing.assert_allclose(declared[3:], v, rtol=0, atol=1e-6)    # declared to 1e-6 m/s


def test_confirmation_uses_seeds_that_no_earlier_run_used():
    seeds = SPEC["design"]["seeds"]
    spent = {41001, 41002, 41003, 41004}
    new = {seeds["confirmation_base"], seeds["confirmation_v0_base"], LIMITS["bootstrap_seed"]}
    assert len(new) == 3 and not new & spent
    assert {seeds["development_base"], seeds["development_v0_base"]} <= spent


def test_confirmation_is_refused_without_owner_approval(monkeypatch, capsys):
    spec = json.loads(json.dumps(SPEC))
    spec["owner_approval"] = None
    monkeypatch.setattr(driver, "load_spec", lambda: spec)
    with pytest.raises(SystemExit):
        driver.main(["confirmation"])
    assert "owner approval" in capsys.readouterr().err
