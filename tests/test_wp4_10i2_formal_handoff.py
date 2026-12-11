"""WP4.10-I2 driver: refused trials, diagnostic scenarios, seeds and refusals on synthetic records. No SPICE.

The gates G1 to G5 and the rest of the verdict rule are those of the WP4.10-I driver
(``test_wp4_10i_formal_handoff.py``).
"""
from __future__ import annotations

import json

import numpy as np
import pytest

import wp4_10i2_formal_handoff as driver
import wp4_10i_formal_handoff as first

SPEC = driver.load_spec()
LIMITS, DESIGN = SPEC["thresholds"], SPEC["design"]


def _records(trials: int = 200) -> dict[str, dict[str, np.ndarray]]:
    def record(nees: float) -> dict[str, np.ndarray]:
        return {"error": np.ones((trials, 12, 6)), "nees": np.full((trials, 12), nees),
                "converged": np.ones((trials, 12), bool), "iterations": np.ones((trials, 12), int),
                "unit_error": np.zeros((trials, 11)), "arc_1": np.ones((trials, 7, 6)),
                "refused": np.zeros(trials, bool), "prior_dropped": np.zeros((trials, 12), bool),
                "rejected": np.zeros((trials, 12), int)}
    return {"NEW": record(1.0), "BASE": record(3.0), "HOT": record(float("nan"))}


def _fail(record: dict[str, np.ndarray], trials: list[int], refused: bool) -> None:
    for key in ("error", "nees", "arc_1", "unit_error"):
        record[key][trials] = np.nan
    record["converged"][trials] = False
    record["refused"][trials] = refused


def _evaluate(records: dict) -> dict:
    return driver.evaluate(records, "P6_OUTLIERS", LIMITS, seed=1)


def test_a_trial_that_both_trees_refuse_is_left_out_and_counted():
    records = _records()
    for variant in ("NEW", "BASE"):
        _fail(records[variant], [3, 7], refused=True)
    result = _evaluate(records)
    assert result["pass"] and result["V1_pairing"]
    assert (result["trials"], result["refused_trials"], result["refused_inside_limit"]) == (198, 2, True)
    _fail(records["NEW"], [8], refused=True)
    _fail(records["BASE"], [8], refused=True)                                 # 3 of 200 is more than 1 %
    over = _evaluate(records)
    assert over["pass"] and not over["refused_inside_limit"]
    assert driver.verdict({"P6": over}, True, True, True) == "INVALID_SETUP"


@pytest.mark.parametrize("refused_by", ["NEW", "none"])
def test_any_other_failure_of_the_candidate_fails_its_gates(refused_by):
    records = _records()
    _fail(records["NEW"], [3], refused=refused_by == "NEW")
    result = _evaluate(records)
    assert result["refused_trials"] == 0 and not result["pass"] and not result["gates"]["G1_not_overconfident"]
    assert result["diagnostic"]["failed_trials"]["NEW"] == 1


def test_diagnostic_scenarios_are_not_gated():
    assert not set(DESIGN["scenarios"]) & set(DESIGN["diagnostic_scenarios"])
    assert {n for n in driver._all_scenarios(DESIGN) if n.startswith("D")} == set(DESIGN["diagnostic_scenarios"])
    assert all(s.get("robust_outlier_rejection") for s in DESIGN["diagnostic_scenarios"].values())


def test_limits_are_those_of_wp4_10i():
    former = first.load_spec()["thresholds"]
    assert {k: LIMITS[k] for k in former} == former
    assert set(LIMITS) - set(former) == {"refused_fraction_max"}


def test_confirmation_uses_seeds_and_orbits_that_no_earlier_run_used():
    seeds, spent = DESIGN["seeds"], set(range(41001, 41010))
    assert set(seeds["development_bases"]) <= spent
    assert not {seeds["confirmation_base"], seeds["bootstrap_seed"]} & spent
    former = {tuple(s.get("initial_state_mci_m_mps", ())) for s in first.load_spec()["design"]["scenarios"].values()}
    held_out = [s for s in DESIGN["scenarios"].values() if s.get("held_out")]
    assert len(held_out) == 2 and not {tuple(s["initial_state_mci_m_mps"]) for s in held_out} & former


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


def test_development_refuses_the_confirmation_seeds(monkeypatch, capsys, tmp_path):
    monkeypatch.setattr(driver, "source_revision", lambda root: {"git_commit": SPEC["base_commit"], "git_dirty": False})
    with pytest.raises(SystemExit):
        driver.main(["run", "development", "--base-tree", str(tmp_path), "--checkpoints", str(tmp_path),
                     "--seed-base", str(DESIGN["seeds"]["confirmation_base"])])
    assert "spent bases" in capsys.readouterr().err
