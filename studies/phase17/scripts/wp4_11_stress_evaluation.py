"""WP4.11: labels, validity controls, decisions and report-only numbers of the stress matrix.

Input: the arrays of every finished cell, ``estimator/key`` over trials plus ``control/key``.
Rules and thresholds: ``studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.json``.
Units: m, m/s, s; NEES values are dimensionless.
"""
from __future__ import annotations

from typing import Any

import numpy as np

import wp4_11_stress_core as core

REF = "REF"


def _controls(spec: dict[str, Any], name: str, kind: str, a: dict[str, np.ndarray], ref: dict[str, Any]) -> dict[str, Any]:
    limits, out = spec["thresholds"], {}
    if kind == "matched":
        out["V0_reference"] = {"label": ref["label"], "pass": ref["label"] == "CONSISTENT"}
        residual = float(a["control/residual_at_truth_sigma"])
        out["V4_model_identity"] = {"max_sigma": residual, "pass": residual <= limits["v4_sigma_max"]}
    good = float(np.mean(a[f"{REF}/decrement"] <= limits["v1_sigma_max"]))
    out["V1_solver"] = {"fraction": good, "two_starts_within_0.05_sigma": float(
        np.mean(a[f"{REF}/start_difference"] <= limits["v1_sigma_max"])), "pass": good >= limits["v1_fraction_min"]}
    if "control/expected_nees" in a:
        nees = a[f"{REF}/nees"][a[f"{REF}/ok"].astype(bool)]
        expected, se = float(a["control/expected_nees"]), float(nees.std(ddof=1) / np.sqrt(nees.size))
        out["V2_known_answer"] = {"mean_nees": float(nees.mean()), "standard_error": se, "expected": expected,
                                  "pass": abs(float(nees.mean()) - expected) <= limits["v2_standard_errors_max"] * se}
    if "control/v3_r" in a:
        r = float(a["control/v3_r"].mean())
        out["V3_stressor"] = {"r_mean": r, "pass": limits["v3_r_limits"][0] <= r <= limits["v3_r_limits"][1]}
    if "control/v5_repeat" in a:
        out["V5_repeat"] = {"pass": bool(np.all(a["control/v5_repeat"]))}
    return out


def _pair_report(a: dict[str, np.ndarray], label: str, seed: int) -> dict[str, Any]:
    """Report-only numbers of one estimator in one cell, over its successful trials."""
    ok = a[f"{label}/ok"].astype(bool)
    both = ok & a[f"{REF}/ok"].astype(bool)
    out: dict[str, Any] = {"elapsed_mean_s": float(np.nanmean(a[f"{label}/elapsed_s"])),
                           "warnings_total": int(np.nansum(a[f"{label}/warnings"]))}
    reasons, counts = np.unique(a[f"{label}/failure"][~ok], return_counts=True)
    out["failures"] = {str(k): int(v) for k, v in zip(reasons, counts)}
    if both.sum() < 2:
        return out
    get = lambda key: a[f"{label}/{key}"][both]                                  # noqa: E731
    position = np.linalg.norm(get("error")[:, :3], axis=1)
    reference = np.linalg.norm(a[f"{REF}/error"][both][:, :3], axis=1)
    out["position"] = core.summarise_position(position, reference, seed=seed)
    out["velocity_median_mps"] = float(np.median(np.linalg.norm(get("error")[:, 3:], axis=1)))
    out["efficiency_rms_over_bound"] = out["position"]["rms_m"] / float(a["control/bound_position_rms_m"])
    out["cartesian_nees"] = {"mean": float(get("nees_cartesian").mean()), "median": float(np.median(get("nees_cartesian")))}
    out["log_score_mean"] = float(get("log_score").mean())
    out["energy_score_mean_m"] = float(get("energy_score_m").mean())
    out.update(core.noncredibility(get("error_orbit"), get("covariance_orbit")))
    out["prediction_24h"] = {"nees_mean": float(get("prediction_nees").mean()),
                             "nees_median": float(np.median(get("prediction_nees"))),
                             "position_median_m": float(np.median(get("prediction_error_m")))}
    if f"{label}/iterations" in a:
        out["iterations_median"] = float(np.median(get("iterations")))
    if f"{label}/nis" in a:
        out["nis_per_component"] = get("nis").mean(axis=0).tolist()
        epoch = get("nees_epoch").mean(axis=0) / core.DOF
        out["r_over_updates"] = {"max": float(epoch.max()), "fraction_outside_0.8_1.25": float(
            np.mean((epoch < 0.8) | (epoch > 1.25)))}
    if f"{label}/ljung_box_p" in a:
        out["ljung_box_reject_fraction_1pct"] = float(np.mean(get("ljung_box_p") < 0.01))
    return out


def evaluate(spec: dict[str, Any], results: dict[str, dict[str, np.ndarray]]) -> dict[str, Any]:
    """Labels, validity controls, decisions and hypotheses exactly as predeclared."""
    limits, design = spec["thresholds"], spec["design"]
    error = core.per_bound_error(limits, design["gated_pairs"])
    cells, labels = {}, {}
    for name, a in results.items():
        present = list(dict.fromkeys(k.split("/")[0] for k in a if not k.startswith("control/")))
        pairs = {e: core.consistency(a[f"{e}/nees"], a[f"{e}/ok"].astype(bool), limits, error) for e in present}
        kind = design["cells"][name]["kind"]
        controls = _controls(spec, name, kind, a, pairs[REF])
        valid = all(c["pass"] for c in controls.values())
        for e in present:
            pairs[e]["report_only"] = _pair_report(a, e, design["seeds"]["bootstrap_seed"])
            if e != REF:
                labels[e, name] = pairs[e]["label"] if valid else "INVALID"
        cells[name] = {"name": design["cells"][name]["name"], "kind": kind, "valid": valid, "controls": controls,
                       "estimators": pairs}
    out: dict[str, Any] = {"per_bound_error": error, "cells": cells}
    if set(results) != set(design["cells"]):
        return {**out, "verdict": "INCOMPLETE"}
    setup_ok = cells["C0"]["valid"] and all(
        c["controls"][k]["pass"] for c in cells.values() for k in ("V4_model_identity", "V5_repeat") if k in c["controls"])
    out["verdict"] = "MATRIX_COMPLETE" if setup_ok else "INVALID_SETUP"
    out["domain"] = {e: [c for c in v["cells"] if labels[e, c] == "CONSISTENT"] for e, v in design["estimators"].items()}
    out["decisions"] = core.decide(labels) if setup_ok else "not evaluated"
    srukf = cells["C9"]["estimators"]["SRUKF"]["report_only"]
    out["hypotheses"] = {
        "H1": (cells["C2"]["estimators"][REF]["label"] == "CONSISTENT" and labels["IEKS", "C2"] == "CONSISTENT"
               and labels["SRUKF", "C2"] != "CONSISTENT" and labels["EKF", "C2"] != "CONSISTENT"),
        "H2": all(0.9 <= v <= 1.1 for v in srukf["nis_per_component"]),
        "H3": srukf["ljung_box_reject_fraction_1pct"] >= 0.9,
        "H4": not all(labels["SRUKF_DMC", c] == "CONSISTENT" for c in ("C11", "C12"))}
    return out
