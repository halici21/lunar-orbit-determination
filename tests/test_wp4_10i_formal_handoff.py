"""WP4.10-I driver: gates, verdict rule, seeds and refusals on synthetic records. No SPICE."""
from __future__ import annotations

import json

import numpy as np
import pytest

import wp4_10i_formal_handoff as driver

SPEC = driver.load_spec()
LIMITS = SPEC["thresholds"]
LLO = np.array([1.2e6, -1.1e6, 0.8e6, 700.0, 1100.0, 450.0])      # low lunar orbit, m and m/s


def _records(**new) -> dict[str, dict[str, np.ndarray]]:
    trials, arcs = 20, 12

    def record(error: float, nees: float) -> dict[str, np.ndarray]:
        return {"error": np.full((trials, arcs, 6), error), "nees": np.full((trials, arcs), nees),
                "converged": np.ones((trials, arcs), bool), "iterations": np.ones((trials, arcs), int),
                "unit_error": np.zeros((trials, arcs - 1)), "arc_1": np.ones((trials, 7, 6))}

    return {"NEW": {**record(1.0, 1.0), **new}, "BASE": record(1.0, 3.0), "HOT": record(1.0, float("nan"))}


def _evaluate(name: str = "P1_RANGE_RATE", **new) -> dict:
    return driver.evaluate(_records(**new), name, LIMITS, seed=1)


def _worst_arc(good: float, bad: float, hits: int = 20) -> np.ndarray:
    out = np.full((20, 12), good)
    out[:hits, 5] = bad
    return out


@pytest.mark.parametrize("gate, change", [
    ("G1_not_overconfident", {"nees": _worst_arc(1.0, 1.6)}),
    ("G1_not_overconfident", {"nees": _worst_arc(1.0, float("nan"), hits=1)}),       # one failed trial
    ("G2_not_overconservative", {"nees": np.full((20, 12), 0.4)}),
    ("G3_accuracy", {"error": np.full((20, 12, 6), 1.1)}),
    ("G4_unit_invariance", {"unit_error": np.full((20, 11), 1e-3)}),
    ("G5_convergence", {"converged": _worst_arc(1.0, 0.0, hits=2).astype(bool)}),    # 90 % at one arc
])
def test_each_gate_rejects_its_own_defect(gate, change):
    assert _evaluate()["pass"]
    result = _evaluate(**change)
    assert not result["gates"][gate] and not result["pass"]


def test_only_p7_against_the_former_handoff_has_the_wider_accuracy_limit():
    worse = {"error": np.full((20, 12, 6), 1.3)}
    assert not _evaluate("P7_28_DAY_BLS", **worse)["gates"]["G3_accuracy"]           # HOT keeps 1.05
    records = _records(**worse)
    records["HOT"]["error"] = np.full((20, 12, 6), 2.0)
    assert driver.evaluate(records, "P7_28_DAY_BLS", LIMITS, 1)["gates"]["G3_accuracy"]
    assert not driver.evaluate(records, "P1_RANGE_RATE", LIMITS, 1)["gates"]["G3_accuracy"]


def test_pairing_needs_bitwise_equal_first_arcs():
    first = np.ones((20, 7, 6))
    first[3, 0, 0] = np.nextafter(1.0, 2.0)
    assert _evaluate()["V1_pairing"] and not _evaluate(arc_1=first)["V1_pairing"]


def test_verdict_rule():
    good, bad = _evaluate(), _evaluate(nees=np.full((20, 12), 2.0))
    unpaired, quiet = {**good, "V1_pairing": False}, {**good, "defect_seen": False}
    assert driver.verdict({"P1": good}, True, True, True) == "QUALIFIED_FOR_PRODUCTION"
    assert driver.verdict({"P1": good}, True, True, None) == "PENDING_G7"
    assert driver.verdict({"P1": good}, True, True, False) == "NOT_QUALIFIED"
    assert driver.verdict({"P1": good}, True, False, True) == "NOT_QUALIFIED"
    assert driver.verdict({"P1": good, "P8": bad}, True, True, True) == "NOT_QUALIFIED"
    assert driver.verdict({"P1": good, "P8": unpaired}, True, True, True) == "INVALID_SETUP"
    assert driver.verdict({"P1": good}, False, True, True) == "INVALID_SETUP"
    assert driver.verdict({"P1": quiet}, True, True, True) == "DEFECT_NOT_REPRODUCED"


@pytest.mark.parametrize("biases", [0, 4])
def test_unit_error_is_small_for_the_production_prior(biases):
    rng = np.random.default_rng(4)
    sigma = np.array([50.0] * 3 + [0.05] * 3 + [100.0, 1e-2, 1e-3, 1e-3])[:6 + biases]
    a = rng.standard_normal((6 + biases, 6 + biases)) + 3.0 * np.eye(6 + biases)
    p = np.diag(sigma) @ a @ a.T @ np.diag(sigma)
    assert driver._unit_error(p, np.concatenate([LLO, np.zeros(biases)])) <= 1e-9    # round-off only


def test_confirmation_uses_seeds_that_no_earlier_run_used():
    seeds, spent = SPEC["design"]["seeds"], set(range(41001, 41008))
    assert seeds["development_base"] in spent
    assert not {seeds["confirmation_base"], seeds["bootstrap_seed"]} & spent


@pytest.mark.parametrize("commit, approval, dirty, message", [
    ("0" * 40, True, False, "clean checkout"), (SPEC["base_commit"], False, False, "owner approval"),
    (SPEC["base_commit"], True, True, "clean committed"),
])
def test_confirmation_is_refused(monkeypatch, capsys, tmp_path, commit, approval, dirty, message):
    spec = json.loads(json.dumps(SPEC))
    spec["owner_approval"] = spec["owner_approval"] if approval else None
    monkeypatch.setattr(driver, "load_spec", lambda: spec)
    monkeypatch.setattr(driver, "source_revision", lambda root: (
        {"git_commit": commit, "git_dirty": False} if root == tmp_path else {"git_commit": "1" * 40, "git_dirty": dirty}))
    with pytest.raises(SystemExit):
        driver.main(["run", "confirmation", "--base-tree", str(tmp_path)])
    assert message in capsys.readouterr().err
