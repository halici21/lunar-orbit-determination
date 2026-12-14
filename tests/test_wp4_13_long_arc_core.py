"""WP4.13: mechanism tests, verdict, covariance comparison and evaluation of the SR-UKF long-arc study.

Oracles: exact chi-square quantiles as NEES samples, paired samples with a known order, matrices
with known generalised eigenvalues, and invariance under a change of units. No SPICE.
"""
from __future__ import annotations

import numpy as np
import pytest
from scipy import stats

import wp4_13_long_arc_core as core
import wp4_13_long_arc_evaluation as evaluation
import wp4_13_srukf_long_arc as driver

SPEC = driver.load_spec()
CELLS = SPEC["design"]["cells"]
ESTIMATORS = ("REF", *SPEC["design"]["estimators"])
TRIALS = SPEC["design"]["trials_per_cell"]
LEVEL = SPEC["thresholds"]["dose_test_level"]


# --- the dose test ---------------------------------------------------------------------------

def _paired(shift: float, n: int = 300, seed: int = 3) -> tuple[np.ndarray, np.ndarray]:
    base = stats.chi2.rvs(6, size=n, random_state=np.random.default_rng(seed))
    noise = np.exp(0.05 * np.random.default_rng(seed + 1).standard_normal(n))
    return base * np.exp(shift) * noise, base


def test_dose_test_finds_a_clear_order():
    larger, smaller = _paired(0.2)
    out = core.dose_test(larger, smaller, np.ones(larger.size, bool), LEVEL)
    assert out["pass"] and out["pairs"] == larger.size
    assert out["median_log_ratio"] == pytest.approx(0.2, abs=0.02)      # 0.05 log noise, 300 pairs


def test_dose_test_rejects_the_wrong_order_and_no_difference():
    larger, smaller = _paired(0.2)
    assert not core.dose_test(smaller, larger, np.ones(larger.size, bool), LEVEL)["pass"]
    same, _ = _paired(0.0)
    assert core.dose_test(same, _, np.ones(same.size, bool), LEVEL)["p_value"] > LEVEL


def test_dose_test_uses_only_trials_where_both_succeeded():
    larger, smaller = _paired(0.2)
    ok = np.zeros(larger.size, bool)
    ok[:40] = True
    assert core.dose_test(larger, smaller, ok, LEVEL)["pairs"] == 40
    with pytest.raises(ValueError, match="two paired trials"):
        core.dose_test(larger, smaller, np.eye(1, larger.size, dtype=bool)[0], LEVEL)


# --- mechanism and verdict ------------------------------------------------------------------

def test_mechanism_names_every_failed_part():
    good = [{"pass": True}, {"pass": True}]
    assert core.mechanism("OPTIMISTIC", good, 1.02, 1.00)["verdict"] == "SUPPORTED"
    out = core.mechanism("UNRESOLVED", [{"pass": True}, {"pass": False}], 1.10, 1.00)
    assert out["verdict"] == "NOT_SUPPORTED"
    assert out["failed_parts"] == ["M1_problem", "M2_dose", "M3_linear_prediction"]
    assert core.mechanism("OPTIMISTIC", good, 0.951, 1.00)["M3_linear_prediction"]     # 1.05 - 1.00 is not 0.05 in float64
    assert not core.mechanism("OPTIMISTIC", good, 1.051, 1.00)["M3_linear_prediction"]


@pytest.mark.parametrize(("stm", "t13", "valid", "expected"), [
    (True, True, True, "QUALIFIED_BOTH"), (True, False, True, "QUALIFIED_STM"),
    (False, True, True, "QUALIFIED_T13"), (False, False, True, "NOT_QUALIFIED"),
    (True, True, False, "INVALID_SETUP")])
def test_verdict_table(stm, t13, valid, expected):
    assert core.verdict({"SRUKF_STM": stm, "SRUKF_T13": t13}, valid) == expected


# --- covariance comparison -------------------------------------------------------------------

def test_generalised_eigenvalues_of_a_shrunk_direction():
    rng = np.random.default_rng(8)
    a = rng.standard_normal((6, 6))
    reference = a @ a.T + 6 * np.eye(6)
    root = np.linalg.cholesky(reference)
    shrink = np.diag([1 / 13.7, 1 / 4.1, 1, 1, 1, 1])                       # the WP4.11 C6 pattern
    values = core.generalised_eigenvalues(root @ shrink @ root.T, reference)
    np.testing.assert_allclose(values, np.sort(np.diag(shrink)), rtol=1e-10)   # float64 round-off


def test_generalised_eigenvalues_do_not_depend_on_the_units():
    rng = np.random.default_rng(9)
    a, b = rng.standard_normal((2, 6, 6))
    p, q = a @ a.T + np.eye(6), b @ b.T + np.eye(6)
    units = np.diag([1e3, 1e3, 1e3, 1.0, 1.0, 1.0])                          # km to m on position
    np.testing.assert_allclose(core.generalised_eigenvalues(units @ p @ units, units @ q @ units),
                               core.generalised_eigenvalues(p, q), rtol=1e-9)    # conditioning 1e6 * eps


# --- the evaluation ----------------------------------------------------------------------------

def _cell(name: str, scale: dict[str, float]) -> dict[str, np.ndarray]:
    """One synthetic cell: exact chi-square quantiles times ``scale`` as NEES, matching errors."""
    quantiles = stats.chi2.ppf((np.arange(TRIALS) + 0.5) / TRIALS, 6)
    wobble = np.exp(0.01 * np.random.default_rng(len(name)).standard_normal(TRIALS))
    ones = np.ones(TRIALS)
    a: dict[str, np.ndarray] = {}
    for e in ESTIMATORS:
        nees = quantiles * scale.get(e, 1.0) * (wobble if e != "REF" else 1.0)
        error = np.zeros((TRIALS, 6))
        error[:, 0], error[:, 3] = np.sqrt(quantiles), 1e-3
        a.update({f"{e}/{k}": v for k, v in {
            "nees": nees, "ok": ones.astype(bool), "error": error,
            "error_orbit": error + 1e-3 * np.eye(6)[np.arange(TRIALS) % 6],
            "covariance_orbit": np.tile(np.eye(6), (TRIALS, 1, 1)), "nees_cartesian": nees, "log_score": ones,
            "energy_score_m": ones, "prediction_nees": ones, "prediction_error_m": ones, "elapsed_s": ones,
            "warnings": 0 * ones, "failure": np.full(TRIALS, "")}.items()})
        if e.startswith("SRUKF"):
            a[f"{e}/eigen_vs_ekf"] = np.tile(np.linspace(0.5, 1.0, 6), (TRIALS, 1))
    a["REF/decrement"] = 0.01 * ones
    a["control/residual_at_truth_sigma"], a["control/bound_position_rms_m"] = np.array(1e-3), np.array(1.0)
    if name == driver.REPEAT_CELL:
        a["control/v5_repeat"] = np.ones(3, bool)
    return a


MECHANISM = {"SRUKF_T11": 6.0, "SRUKF_T12": 5.0, "SRUKF_T13": 1.2}           # the development pattern of L24


def _study(**change: dict[str, float]) -> dict[str, dict[str, np.ndarray]]:
    return {n: _cell(n, {**(MECHANISM if n == "L24" else {}), **change.get(n, {})}) for n in CELLS}


def test_development_pattern_gives_qualified_stm_and_a_supported_mechanism():
    out = evaluation.evaluate(SPEC, _study())
    assert out["verdict"] == "QUALIFIED_STM"
    assert out["mechanism"]["verdict"] == "SUPPORTED"
    assert out["hypotheses"] == {"H1": True, "H2": True, "H3": False, "H4": True}
    assert out["cells"]["L24"]["estimators"]["SRUKF_T12"]["report_only"]["eigen_vs_ekf"]["smallest_median"] == 0.5


@pytest.mark.parametrize(("change", "expected"), [
    ({"L24": {**MECHANISM, "SRUKF_T13": 1.0}}, "QUALIFIED_BOTH"),
    ({"L12H": {"SRUKF_STM": 1.6}}, "NOT_QUALIFIED"),                         # the held-out cell is gated (K4 = A)
    ({"S4": {"REF": 1.6}}, "INVALID_SETUP")])
def test_evaluation_applies_gates_and_controls(change, expected):
    assert evaluation.evaluate(SPEC, _study(**change))["verdict"] == expected


def test_accuracy_gate_is_separate_from_the_consistency_gate():
    study = _study(L24={**MECHANISM, "SRUKF_T13": 1.0})
    study["S4P"]["SRUKF_STM/error"][:, 0] *= 1.3
    out = evaluation.evaluate(SPEC, study)
    gate = out["cells"]["S4P"]["gates"]["SRUKF_STM"]
    assert gate["G1"] and not gate["G2"]
    assert out["verdict"] == "QUALIFIED_T13"


def test_mechanism_fails_when_the_dose_order_breaks():
    out = evaluation.evaluate(SPEC, _study(L24={**MECHANISM, "SRUKF_T11": 4.0}))
    assert out["mechanism"]["failed_parts"] == ["M2_dose"]


def test_missing_cell_gives_no_verdict_but_reports_the_mechanism():
    study = _study()
    del study["L12H"]
    out = evaluation.evaluate(SPEC, study)
    assert out["verdict"] == "INCOMPLETE" and out["mechanism"]["verdict"] == "SUPPORTED"


def test_predeclaration_matches_the_code():
    assert SPEC["design"]["gated_pairs"] == 2 * len(CELLS) == 12
    assert {e for e, v in SPEC["design"]["estimators"].items() if v["role"] == "candidate"} == {"SRUKF_STM", "SRUKF_T13"}
    assert evaluation.MECHANISM_CELL in CELLS and driver.REPEAT_CELL in CELLS
    assert [c for c, v in driver.wp11.resolved_cells(SPEC).items() if v["orbit"] != "O1"] == ["L12H"]


def test_development_never_opens_the_held_out_orbit():
    with pytest.raises(SystemExit):
        driver.main(["development", "--cells", "L12H"])
