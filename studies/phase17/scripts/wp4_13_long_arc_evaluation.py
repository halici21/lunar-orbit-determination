"""WP4.13: labels, gates, validity controls, mechanism, verdict and report-only numbers.

Input: the arrays of every finished cell, ``estimator/key`` over trials plus ``control/key``.
Rules and thresholds: ``studies/phase17/configs/wp4_13_srukf_long_arc_predeclaration.json``.
Units: m, m/s, s; NEES values are dimensionless.
"""
from __future__ import annotations

from typing import Any

import numpy as np

import wp4_11_stress_core as stress
import wp4_12_handover_core as handover
import wp4_13_long_arc_core as core
from wp4_11_stress_evaluation import REF, _pair_report

Arrays = dict[str, np.ndarray]
MECHANISM_CELL = "L24"
DOSE = (("SRUKF_T11", "SRUKF_T12"), ("SRUKF_T12", "SRUKF_T13"))       # larger NEES first


def _controls(limits: dict[str, Any], a: Arrays, reference_label: str) -> dict[str, Any]:
    good = float(np.mean(a[f"{REF}/decrement"] <= limits["v1_sigma_max"]))
    residual = float(a["control/residual_at_truth_sigma"])
    out: dict[str, Any] = {
        "V0_reference": {"label": reference_label, "pass": reference_label == "CONSISTENT"},
        "V1_solver": {"fraction": good, "pass": good >= limits["v1_fraction_min"]},
        "V4_model_identity": {"max_sigma": residual, "pass": residual <= limits["v4_sigma_max"]}}
    if "control/v5_repeat" in a:
        out["V5_repeat"] = {"pass": bool(np.all(a["control/v5_repeat"]))}
    return out


def _gates(limits: dict[str, Any], a: Arrays, label: str, consistency: str, seed: int) -> dict[str, Any]:
    both = a[f"{label}/ok"].astype(bool) & a[f"{REF}/ok"].astype(bool)
    out: dict[str, Any] = {"G1": consistency == "CONSISTENT", "G2": False}
    if both.sum() >= 2:
        position, reference = (np.linalg.norm(a[f"{e}/error"][both][:, :3], axis=1) for e in (label, REF))
        out["rms_position_over_ref"] = handover.rms_ratio(position, reference, seed=seed)
        out["G2"] = out["rms_position_over_ref"]["upper_97.5"] <= limits["g2_rms_ratio_max"]
    out["pass"] = out["G1"] and out["G2"]
    return out


def _eigen_report(a: Arrays, label: str) -> dict[str, Any]:
    """Generalised eigenvalues of the final covariance against that of the EKF, over successful trials."""
    key = f"{label}/eigen_vs_ekf"
    if key not in a:
        return {}
    values = a[key][a[f"{label}/ok"].astype(bool)]
    return {"smallest_median": float(np.nanmedian(values[:, 0])), "largest_median": float(np.nanmedian(values[:, -1])),
            "smallest_min": float(np.nanmin(values[:, 0]))}


def _mechanism(spec: dict[str, Any], cell: dict[str, Any], a: Arrays) -> dict[str, Any]:
    level = spec["thresholds"]["dose_test_level"]
    ok = lambda e: a[f"{e}/ok"].astype(bool)                                     # noqa: E731
    dose = [{"larger": hi, "smaller": lo,
             **core.dose_test(a[f"{hi}/nees"], a[f"{lo}/nees"], ok(hi) & ok(lo), level)} for hi, lo in DOSE]
    r = lambda e: cell["estimators"][e].get("r_mean", float("nan"))              # noqa: E731
    return core.mechanism(cell["estimators"]["SRUKF_T12"]["label"], dose, r("SRUKF_STM"), r("EKF")) | {"dose": dose}


def evaluate(spec: dict[str, Any], results: dict[str, Arrays]) -> dict[str, Any]:
    """Labels, gates, controls, verdict, mechanism and hypotheses exactly as predeclared."""
    limits, design = spec["thresholds"], spec["design"]
    error, seed = stress.per_bound_error(limits, design["gated_pairs"]), design["seeds"]["bootstrap_seed"]
    candidates = [e for e, v in design["estimators"].items() if v["role"] == "candidate"]
    cells: dict[str, Any] = {}
    for name, a in results.items():
        blank = np.full(a[f"{REF}/ok"].size, np.nan)                     # an estimator that failed in every trial
        pairs = {e: stress.consistency(a.get(f"{e}/nees", blank), a[f"{e}/ok"].astype(bool), limits, error)
                 for e in (REF, *design["estimators"])}
        controls = _controls(limits, a, pairs[REF]["label"])
        for e in pairs:
            pairs[e]["report_only"] = _pair_report(a, e, seed) | {"eigen_vs_ekf": _eigen_report(a, e)}
        cells[name] = {"name": design["cells"][name]["name"], "valid": all(c["pass"] for c in controls.values()),
                       "controls": controls, "estimators": pairs,
                       "gates": {e: _gates(limits, a, e, pairs[e]["label"], seed) for e in candidates}}
    out: dict[str, Any] = {"per_bound_error": error, "cells": cells}
    if MECHANISM_CELL in results:
        out["mechanism"] = _mechanism(spec, cells[MECHANISM_CELL], results[MECHANISM_CELL])
    if set(results) != set(design["cells"]):
        return {**out, "verdict": "INCOMPLETE"}
    valid = all(c["valid"] for c in cells.values())
    passes = {e: all(c["gates"][e]["pass"] for c in cells.values()) for e in candidates}
    label = lambda e, c: cells[c]["estimators"][e]["label"]                      # noqa: E731
    out.update(verdict=core.verdict(passes, valid), candidate_passes=passes,
               hypotheses={"H1": passes["SRUKF_STM"],
                           "H2": label("SRUKF_T13", "L24") != "CONSISTENT",
                           "H3": label("SRUKF_T12", "L12P") != "CONSISTENT",
                           "H4": out["mechanism"]["verdict"] == "SUPPORTED"} if valid else "not evaluated")
    return out
