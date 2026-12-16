"""WP4.10-I3 driver: G4 over the arcs with a prior, diagnostics, seeds, orbits and refusals on synthetic records.

No SPICE. The other gates and the verdict rule are those of the WP4.10-I and WP4.10-I2
drivers (``test_wp4_10i_formal_handoff.py``, ``test_wp4_10i2_formal_handoff.py``).
"""
from __future__ import annotations

import json

import numpy as np
import pytest

import wp4_10i2_formal_handoff as second
import wp4_10i3_formal_handoff as driver
import wp4_10i_formal_handoff as first
from lunar_od import arc_handoff

SPEC = driver.load_spec()
LIMITS, DESIGN = SPEC["thresholds"], SPEC["design"]
BASE_COMMIT = SPEC["base"]["commit"]


def _records(trials: int = 200) -> dict[str, dict[str, np.ndarray]]:
    def record(nees: float, unit: float, joint: bool) -> dict[str, np.ndarray]:
        has_prior = np.ones((trials, 11), bool)
        has_prior[:, 0] = not joint                                           # arc 2 is inside the joint fit
        return {"error": np.ones((trials, 12, 6)), "nees": np.full((trials, 12), nees),
                "converged": np.ones((trials, 12), bool), "iterations": np.ones((trials, 12), int),
                "unit_error": np.where(has_prior, unit, np.nan), "has_prior": has_prior,
                "arc_1": np.ones((trials, 7, 6)), "refused": np.zeros(trials, bool),
                "prior_dropped": np.zeros((trials, 12), bool), "rejected": np.zeros((trials, 12), int),
                "joint": np.full(trials, joint), "seconds": np.full(trials, 2.0)}
    return {"NEW": record(1.0, 0.0, True), "BASE": record(3.0, np.nan, False),
            "HOT": record(float("nan"), np.nan, False)}


def _evaluate(records: dict) -> dict:
    return driver.evaluate(records, "P6_OUTLIERS", LIMITS, seed=1)


def test_g4_is_measured_at_every_arc_with_a_prior_and_only_there():
    records = _records()
    result = _evaluate(records)
    assert result["pass"] and result["gates"]["G4_unit_invariance"] and result["unit_error_max"] == 0.0
    records["NEW"]["unit_error"][5, 3] = 2.0 * LIMITS["unit_invariance_max"]
    assert not _evaluate(records)["gates"]["G4_unit_invariance"]
    records = _records()
    records["NEW"]["unit_error"][5, 3] = np.nan                               # an arc with a prior, no value
    assert not _evaluate(records)["gates"]["G4_unit_invariance"]


def test_a_chain_that_fell_back_is_counted_and_its_arc_2_prior_is_measured():
    records = _records()
    records["NEW"]["joint"][[4, 9]] = False
    records["NEW"]["has_prior"][[4, 9], 0] = True
    records["NEW"]["unit_error"][[4, 9], 0] = 2.0 * LIMITS["unit_invariance_max"]
    result = _evaluate(records)
    assert result["diagnostic"]["chains_without_joint_fit"] == 2 and not result["gates"]["G4_unit_invariance"]


def test_every_trial_arc_above_twenty_is_listed_with_its_trial_and_arc():
    records = _records()
    records["NEW"]["nees"][6, 4] = 70.69
    records["NEW"]["nees"][6, 0] = 99.0                                       # arc 1 is not handed over
    result = _evaluate(records)
    assert result["diagnostic"]["nees_over_6_above_20"]["NEW"] == [[7, 5, 70.69]]
    assert result["diagnostic"]["seconds_per_trial_median"]["NEW"] == 2.0


def test_process_noise_of_the_parity_chain_is_the_predeclared_default():
    """V2 (a) adds the candidate's process noise: 0.01 m and 1e-6 m/s (plan decision K2 = A)."""
    np.testing.assert_array_equal(driver.Q_I3, np.diag([0.01**2] * 3 + [1e-6**2] * 3))
    np.testing.assert_array_equal(driver.Q_I3, arc_handoff.handoff_process_noise(None))


def test_parity_records_are_the_ones_amendment_a4_names():
    text = SPEC["validity_controls"]["V2_parity_A4"]
    names = {"P3_ELLIPTIC": "P3", "P5_GLOBAL_BIAS": "P5", "P6_OUTLIERS": "P6", "P11_POSITION_OUTLIERS": "P11"}
    assert all(f"{names[n]} {digest[:8]}" in text for n, digest in driver.C2TA_SHA256.items())
    assert str(driver.PARITY_BASE) in text and driver.PARITY_TRIALS == 20
    folder = "results/wp4_10i3_c2ta_41010"
    assert folder in text and driver.C2TA_RECORDS.as_posix().endswith(folder)


def test_limits_are_those_of_wp4_10i2():
    assert LIMITS == second.load_spec()["thresholds"]


def test_confirmation_uses_seeds_and_orbits_that_no_earlier_run_used():
    seeds = DESIGN["seeds"]
    spent = set(range(41001, 41012))                                          # WP4.10-R, -I, -I2 and C2/C2W/C2T/C2TH/C2TA
    assert set(seeds["development_bases"]) <= spent and seeds["spent_bootstrap_seed"] in spent
    assert not {seeds["confirmation_base"], seeds["bootstrap_seed"]} & spent
    former = {tuple(s.get("initial_state_mci_m_mps", ())) for spec in (first.load_spec(), second.load_spec())
              for s in spec["design"]["scenarios"].values()}
    held_out = {n: s for n, s in DESIGN["scenarios"].items() if s.get("held_out")}
    assert set(held_out) == {"P13_HELD_OUT", "P14_HELD_OUT_OUTLIERS"}
    assert not {tuple(s["initial_state_mci_m_mps"]) for s in held_out.values()} & former


@pytest.mark.parametrize("commit, approval, dirty, message", [
    ("0" * 40, True, False, "clean checkout"), (BASE_COMMIT, False, False, "owner approval"),
    (BASE_COMMIT, True, True, "clean committed"),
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
    monkeypatch.setattr(driver, "source_revision", lambda root: {"git_commit": BASE_COMMIT, "git_dirty": False})
    with pytest.raises(SystemExit):
        driver.main(["run", "development", "--base-tree", str(tmp_path), "--checkpoints", str(tmp_path),
                     "--seed-base", str(DESIGN["seeds"]["confirmation_base"])])
    assert "spent bases" in capsys.readouterr().err
