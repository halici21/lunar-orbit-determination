"""WP4.10 handoff core: factorisation, orbit-frame prior and gate arithmetic.

Oracles: an exact rational inverse (the R1M test matrix of ``test_eigen_floor_lean``)
and the closed-form rotations of an orbit. No SPICE.
"""
from __future__ import annotations

import json
from fractions import Fraction

import numpy as np
import pytest
from scipy.spatial.transform import Rotation

import wp4_10_formal_handoff as driver
import wp4_10_handoff_core as core
from lunar_od.estimators import _safe_information_from_covariance
from tests.test_eigen_floor_lean import _matrix
from tests.test_square_root_covariance_lean_contracts import _exact_inverse

LIMITS = driver.load_spec()["thresholds"]


def _handoff_like_covariance() -> np.ndarray:
    """Correlated m, m/s covariance whose smallest eigenvalue is below the production floor."""
    rng = np.random.default_rng(5)
    a = rng.standard_normal((6, 6))
    sigma = np.array([2e3, 1e3, 5e2, 1e-4, 1e-4, 1e-5])
    c = a @ a.T + 6.0 * np.eye(6)
    d = np.sqrt(np.diag(c))
    return sigma[:, None] * (c / d[:, None] / d[None, :]) * sigma[None, :]


def test_equilibrated_factor_matches_exact_inverse_where_the_floor_does_not():
    """diag scaling of an exact matrix: the correlation matrix stays well conditioned."""
    n, exact = _matrix([0, -1, -2, -3])
    scale = [Fraction(2) ** e for e in (10, 5, -12, -20)]        # spread 2^60 in variance
    p = n * np.outer([float(s) for s in scale], [float(s) for s in scale])
    true = _exact_inverse([[exact[i][j] * scale[i] * scale[j] for j in range(4)] for i in range(4)])
    true = np.array([[float(x) for x in row] for row in true])
    r = core.equilibrated_sqrt_information(p)
    norm = np.sqrt(np.outer(np.diag(true), np.diag(true)))
    assert np.array_equal(r, np.triu(r))
    # cond of the correlation matrix < 100: error about 100 eps, 1e-12 keeps a wide margin
    assert np.max(np.abs(r.T @ r - true) / norm) < 1e-12
    assert core.floor_ratio(p) < 1.0
    assert np.max(np.abs(_safe_information_from_covariance(p) - true) / norm) > 0.5


def test_prior_information_does_not_depend_on_units():
    p = _handoff_like_covariance()
    assert core.floor_ratio(p) < 1.0
    assert driver._unit_error(p) < 1e-12                          # float64 round-off, cond < 100
    assert driver._unit_error(p, _safe_information_from_covariance) > LIMITS["unit_invariance_max"]


def test_not_positive_definite_covariance_is_refused():
    p = np.diag([1.0, 1.0, 1.0]) + 0.0
    p[0, 1] = p[1, 0] = 1.5
    with pytest.raises(np.linalg.LinAlgError):
        core.equilibrated_sqrt_information(p)
    with pytest.raises(np.linalg.LinAlgError):
        core.equilibrated_sqrt_information(np.diag([1.0, 0.0]))


LLO = np.array([1.2e6, -1.1e6, 0.8e6, 700.0, 1100.0, 450.0])      # low lunar orbit, m and m/s


def _rotated(state: np.ndarray, rotvec: np.ndarray) -> np.ndarray:
    m = Rotation.from_rotvec(rotvec).as_matrix()
    return np.concatenate([m @ state[:3], m @ state[3:]])


def test_a_rotation_of_the_orbit_is_a_straight_line():
    axis = np.array([0.3, -0.5, 0.8])
    for scale in (1e-5, 1e-3, 0.1):
        c = core.orbit_frame_coordinates(_rotated(LLO, scale * axis), LLO)
        np.testing.assert_allclose(c[:3], scale * axis, rtol=0, atol=1e-14)     # rad, float64 round-off
        np.testing.assert_allclose(c[3:], 0.0, atol=2e-9)                       # m, eps * 2e6 m


def test_orbit_frame_jacobian_predicts_small_displacements():
    g = core.orbit_frame_jacobian(LLO, LLO)
    dx = np.array([0.3, -0.2, 0.1, 2e-4, 1e-4, -3e-4])
    c = core.orbit_frame_coordinates(LLO + dx, LLO)
    scale = np.abs(g) @ np.abs(dx)
    assert np.max(np.abs(c - g @ dx) / scale) < 1e-6                 # second order: |dx|/|x| is 2e-7


def test_orbit_frame_nees_sees_a_rotation_error_that_cartesian_nees_misreads():
    """A 1 sigma error along the loose rotation is 1 sigma, not many."""
    axis = LLO[:3] / np.linalg.norm(LLO[:3]) + np.array([0.0, 0.5, 0.0])
    axis /= np.linalg.norm(axis)
    theta = 3e-5                                                     # rad, about 50 m at LLO radius
    others = np.linalg.svd(axis[None, :])[2][1:]
    info = np.zeros((6, 6))
    info[:3, :3] = np.outer(axis, axis) / theta**2 + others.T @ others / 1e-9**2
    info[3:, 3:] = np.diag([1e4, 1e7, 1e7]) ** 2                 # tight in-plane terms, m and m/s
    g = core.orbit_frame_jacobian(LLO, LLO)
    p = np.linalg.solve(g, np.linalg.solve(g, np.linalg.inv(info)).T)
    p = 0.5 * (p + p.T)
    truth = _rotated(LLO, theta * axis)
    assert core.orbit_frame_nees(LLO, truth, p) == pytest.approx(1.0, rel=0.01)
    assert core.nees(truth - LLO, p) > 20.0                          # theta^2 r / 2 is 0.8 mm, 8 sigma


def test_relinearised_prior_matches_the_orbit_frame_cost():
    """Value and gradient of the two costs agree at the linearisation point."""
    r0 = core.equilibrated_sqrt_information(np.diag([30.0, 40.0, 20.0, 0.02, 0.03, 0.01]) ** 2)
    point = _rotated(LLO, np.array([2e-5, -1e-5, 3e-5])) + np.array([5.0, 3.0, -4.0, 1e-3, 2e-3, 0.0])
    mean, r = core.relinearised_prior(point, LLO, r0)
    g0 = core.orbit_frame_jacobian(LLO, LLO)

    def cost(x: np.ndarray) -> float:
        return float(np.sum((r0 @ np.linalg.solve(g0, core.orbit_frame_coordinates(x, LLO))) ** 2))

    assert float(np.sum((r @ (point - mean)) ** 2)) == pytest.approx(cost(point), rel=1e-9)
    gradient = 2.0 * r.T @ r @ (point - mean)
    for i, h in enumerate([0.1] * 3 + [1e-4] * 3):                  # central differences, error O(h^2)
        e = np.zeros(6)
        e[i] = h
        assert gradient[i] == pytest.approx((cost(point + e) - cost(point - e)) / (2 * h), rel=1e-5, abs=1e-5)
    assert np.array_equal(r, np.triu(r))


def test_prior_cost_difference_finds_the_worst_direction():
    """Reference cost times 1.02 along one axis only, in a rotated basis: 2 %."""
    r = core.equilibrated_sqrt_information(_handoff_like_covariance())
    q = np.linalg.qr(np.random.default_rng(3).standard_normal((6, 6)))[0]
    changed = q @ np.diag([1.0, 1.0, 1.0, np.sqrt(1.02), 1.0, 1.0]) @ q.T @ r
    assert core.prior_cost_difference(r, changed) == pytest.approx(0.02, rel=1e-6)
    assert core.prior_cost_difference(r, r) < 1e-12


def _gates(nees_level: float, ratio: float, *, converged: float = 1.0, unit: float = 0.0) -> dict:
    ones = np.ones(20)
    rms = {"A_FLOOR_Q0": ones, "H_HOT": ones, "X": ratio * ones}
    return core.evaluate_candidate(np.full((20, 11), nees_level), rms, "X", converged, unit, LIMITS)


def test_gates_fail_one_at_a_time():
    assert _gates(1.0, 1.0)["pass"]
    cases = {"G1_not_overconfident": _gates(1.51, 1.0), "G2_not_overconservative": _gates(0.49, 1.0),
             "G3_accuracy": _gates(1.0, 1.06), "G4_unit_invariance": _gates(1.0, 1.0, unit=2e-4),
             "G5_convergence": _gates(1.0, 1.0, converged=0.94)}
    for gate, result in cases.items():
        assert not result["pass"]
        assert [k for k, ok in result["gates"].items() if not ok] == [gate]


def test_one_overconfident_arc_is_not_averaged_away():
    level = np.ones((20, 11))
    level[:, 0] = 5.0
    ones = np.ones(20)
    result = core.evaluate_candidate(level, {"A_FLOOR_Q0": ones, "H_HOT": ones, "X": ones}, "X", 1.0, 0.0, LIMITS)
    assert not result["gates"]["G1_not_overconfident"]


def test_selection_follows_the_predeclared_order_and_needs_every_scenario():
    order = driver.load_spec()["decision"]["preference"]
    ok, bad = {"pass": True}, {"pass": False}
    both = {"S1": {c: ok for c in order}, "S2": {c: ok for c in order}}
    assert core.select_candidate(both, order) == f"QUALIFIED_{order[0]}"
    both["S2"] = {**both["S2"], order[0]: bad}
    assert core.select_candidate(both, order) == f"QUALIFIED_{order[1]}"
    assert core.select_candidate({"S1": {c: bad for c in order}}, order) == "NONE_QUALIFIED"


def test_confirmation_is_refused_without_owner_approval(monkeypatch, capsys):
    spec = json.loads(json.dumps(driver.load_spec()))
    spec["owner_approval"] = None
    monkeypatch.setattr(driver, "load_spec", lambda: spec)
    with pytest.raises(SystemExit):
        driver.main(["confirmation"])
    assert "owner approval" in capsys.readouterr().err
