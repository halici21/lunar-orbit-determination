"""WP4.12: labels, gates, validity controls, verdict and report-only numbers.

Input: the arrays of every finished cell, ``estimator/key`` over trials plus ``control/key``.
Rules and thresholds: ``studies/phase17/configs/wp4_12_ieks_start_predeclaration.json``.
Units: m, m/s, s; NEES values are dimensionless.
"""
from __future__ import annotations

from collections import Counter
from typing import Any

import numpy as np

import wp4_11_stress_core as stress
import wp4_12_handover_core as core
from wp4_11_stress_evaluation import REF, _pair_report

HANDOVER = "HANDOVER"
Arrays = dict[str, np.ndarray]


def _controls(limits: dict[str, Any], a: Arrays, labels: dict[str, str], name: str) -> dict[str, Any]:
    good = float(np.mean(a[f"{REF}/decrement"] <= limits["v1_sigma_max"]))
    residual = float(a["control/residual_at_truth_sigma"])
    out: dict[str, Any] = {
        "V0_reference": {"label": labels[REF], "pass": labels[REF] == "CONSISTENT"},
        "V1_solver": {"fraction": good, "pass": good >= limits["v1_fraction_min"]},
        "V4_model_identity": {"max_sigma": residual, "pass": residual <= limits["v4_sigma_max"]}}
    if "control/v2_restart_sigma" in a:
        worst = float(np.max(a["control/v2_restart_sigma"]))             # NaN (no handover) fails
        out["V2_restart"] = {"max_sigma": worst, "pass": worst <= limits["v2_restart_sigma_max"]}
    if name == "W2":
        out["V3_problem_exists"] = {"label": labels["SRUKF"], "pass": labels["SRUKF"] == "OPTIMISTIC"}
    if "control/v5_repeat" in a:
        out["V5_repeat"] = {"pass": bool(np.all(a["control/v5_repeat"]))}
    return out


def _handover_report(a: Arrays) -> dict[str, Any]:
    """Report-only numbers of the handover rule over all trials of one cell."""
    get = lambda key: a[f"{HANDOVER}/{key}"]                                     # noqa: E731
    done = get("ok").astype(bool)
    converged, rejected = get("window_converged") == 1.0, get("window_cost") > get("window_cost_limit")
    blocked = converged & ~rejected & (get("window_covariance_ok") == 1.0) & (get("window_nu") > 0)
    blocked[np.flatnonzero(done), get("windows")[done].astype(int) - 1] = False   # the accepted window itself
    nu = get("window_nu")[blocked]
    return {
        "trials_without_handover": int(np.sum(~done)),
        "time_min": {f"{k:g}": v for k, v in sorted(Counter(get("time_min")[done].tolist()).items())},
        "r_at_handover_mean": float(np.mean(get("nees")[done]) / stress.DOF) if done.any() else float("nan"),
        "nu_at_handover": {"median": float(np.median(get("nu")[done])), "max": float(np.max(get("nu")[done]))}
        if done.any() else {},
        "smallest_nu_that_blocked_a_window": float(nu.min()) if nu.size else None,
        "windows_solved": int(np.sum(np.isfinite(get("window_converged")))),
        "windows_not_converged": int(np.sum(get("window_converged") == 0.0)),
        "converged_windows_rejected_by_cost": int(np.sum(converged & rejected)),
        "trials_with_a_rejected_converged_window": int(np.sum(np.any(converged & rejected, axis=1))),
        "elapsed_mean_s": float(np.mean(get("elapsed_s")))}


def _gates(limits: dict[str, Any], a: Arrays, label: str, consistency: str, seed: int) -> dict[str, Any]:
    both = a[f"{label}/ok"].astype(bool) & a[f"{REF}/ok"].astype(bool)
    out: dict[str, Any] = {"G1": consistency == "CONSISTENT", "G2": False}
    if both.sum() >= 2:
        position, reference = (np.linalg.norm(a[f"{e}/error"][both][:, :3], axis=1) for e in (label, REF))
        out["rms_position_over_ref"] = core.rms_ratio(position, reference, seed=seed)
        out["G2"] = out["rms_position_over_ref"]["upper_97.5"] <= limits["g2_rms_ratio_max"]
    out["pass"] = out["G1"] and out["G2"]
    return out


def evaluate(spec: dict[str, Any], results: dict[str, Arrays]) -> dict[str, Any]:
    """Labels, gates, controls, verdict and hypotheses exactly as predeclared."""
    limits, design = spec["thresholds"], spec["design"]
    error, seed = stress.per_bound_error(limits, design["gated_pairs"]), design["seeds"]["bootstrap_seed"]
    candidates = [e for e, v in design["estimators"].items() if v["role"] == "candidate"]
    cells: dict[str, Any] = {}
    for name, a in results.items():
        blank = np.full(a[f"{REF}/ok"].size, np.nan)                     # an estimator that failed in every trial
        pairs = {e: stress.consistency(a.get(f"{e}/nees", blank), a[f"{e}/ok"].astype(bool), limits, error)
                 for e in (REF, *design["estimators"])}
        controls = _controls(limits, a, {e: v["label"] for e, v in pairs.items()}, name)
        for e in pairs:
            pairs[e]["report_only"] = _pair_report(a, e, seed)
        cells[name] = {"name": design["cells"][name]["name"], "in_verdict": design["cells"][name]["in_verdict"],
                       "valid": all(c["pass"] for c in controls.values()), "controls": controls,
                       "gates": {e: _gates(limits, a, e, pairs[e]["label"], seed) for e in candidates},
                       "handover": _handover_report(a), "estimators": pairs}
    out: dict[str, Any] = {"per_bound_error": error, "cells": cells}
    if set(results) != set(design["cells"]):
        return {**out, "verdict": "INCOMPLETE"}
    gated = [c for c in cells.values() if c["in_verdict"]]
    valid = all(c["valid"] for c in gated)
    passes = {e: all(c["gates"][e]["pass"] for c in gated) for e in candidates}
    w3, label = cells["W3"], lambda e, c: cells[c]["estimators"][e]["label"]
    range_rate = [n for n, c in design["cells"].items()
                  if c["in_verdict"] and c["changes"].get("measurement_type") != "position"]
    out.update(
        verdict=core.verdict(passes, valid), candidate_passes=passes,
        domain_20km={e: "INVALID" if not w3["valid"] else bool(w3["gates"][e]["pass"]) for e in candidates},
        hypotheses={"H1": passes["WARM_EKF"],
                    "H2": any(label("WARM_SRUKF", c) != "CONSISTENT" for c in range_rate),
                    "H3": label("SHORT_SRUKF", "W2") == "OPTIMISTIC"} if valid else "not evaluated")
    return out
