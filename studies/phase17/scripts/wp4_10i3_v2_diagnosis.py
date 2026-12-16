"""WP4.10-I3 V2 (b) failure in P3: where the production chain and the C2T record part (spent seeds only).

V2 (development, base 41010, candidate eeaf38f) failed in P3_ELLIPTIC only (0.179 posterior sigma at
arc 3; limit 0.05). This script recomputes, for four P3 trials of base 41010:

* the joint fit of arcs 1 and 2 from the production start (arc-1 batch estimate) and from the C2T
  start (batch estimate of the joined window, rebuilt with ``wp4_10i3_c2_development.merge``);
* their Mahalanobis gap at the first epoch of arc 1, and after propagation to arcs 2 and 3 at the
  handoff tolerances (rtol 1e-11, atol 1e-12) and at the joint-fit tolerances (1e-13, 1e-14);
* the integration error of one fit propagated at 1e-11 against 1e-13 (Mahalanobis and mm).

No new seed is used and no gate is computed.

    python studies/phase17/scripts/wp4_10i3_v2_diagnosis.py

Units: m, m/s; Mahalanobis gaps are sqrt(d^T P^-1 d) with the production covariance at that epoch.
"""
from __future__ import annotations

import glob
import json
import sys
from pathlib import Path

import numpy as np

import lunar_od as lod
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i3_c2_development as development
import wp4_10i3_formal_handoff as driver
from lunar_od import arc_handoff as ah
from lunar_od import scenarios
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

NAME, TRIALS, TOLERANCES = "P3_ELLIPTIC", (3, 5, 8, 19), {"handoff": (1e-11, 1e-12), "joint": (1e-13, 1e-14)}
OUT = base.RESULTS / "wp4_10i3_v2_diagnosis.json"


def _gap(a: np.ndarray, b: np.ndarray, covariance: np.ndarray) -> float:
    d = a - b
    return float(np.sqrt(d @ np.linalg.solve(covariance, d)))


def trial(k: int, seed: int, design: dict) -> dict:
    scenario, settings = design["scenarios"][NAME], design["settings"]
    result, arcs, setup = driver.second.run_chain((NAME, scenario, settings, seed, "formal", scenario["estimator_type"]))
    eph, forces = setup["ephemeris"], (*setup["mu"], setup["ephemeris"].earth_position, setup["ephemeris"].sun_position)
    window = development.merge(setup, scenario, arcs[0], arcs[1])
    alone = lod.run_batch_arc_sequence(
        (window,), scenario["measurement_type"], "cold", scenario["estimator_type"], *setup["mu"],
        eph.earth_position, eph.sun_position, cold_start_bank=[base._cold_start(seed)],
        max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"])
    arc = [ah.HandoffArc(scenario["measurement_type"], a.t_pass_s, a.obs_data, a.pass_geo) for a in arcs[:2]]
    dynamics = ah.HandoffDynamics(tuple(setup["mu"]), eph.earth_position, eph.sun_position, *TOLERANCES["handoff"])
    fits = {start: ah.refit_first_arcs(*arc, dynamics, x)[:2] for start, x in (
        ("production", result.arc_results[0].estimated_state), ("c2t", alone.arc_results[0].estimated_state))}
    (x, p), (x_c2t, _) = fits["production"], fits["c2t"]
    out = {"trial": k + 1, "seed": seed, "joint_gap_at_arc_1": _gap(x, x_c2t, p)}
    t0 = float(arcs[0].t_pass_s[0])
    for j in (1, 2):
        moved = {(tol, start): scenarios._propagate_formal_handoff(
            x0, p0, t0, float(arcs[j].t_pass_s[0]), *forces, None, rtol=rt, atol=at)
            for tol, (rt, at) in TOLERANCES.items() for start, (x0, p0) in fits.items()}
        truth = arcs[j].truth_state_history_mci[0, :6]
        key = f"arc_{j + 1}"
        out[key] = {tol: {"gap_production_c2t": _gap(moved[(tol, "production")][0], moved[(tol, "c2t")][0],
                                                     moved[(tol, "production")][1]),
                          "nees_over_6": {s: core.orbit_frame_nees(moved[(tol, s)][0], truth,
                                                                   moved[(tol, s)][1]) / 6.0 for s in fits}}
                    for tol in TOLERANCES}
        loose, tight = moved[("handoff", "production")], moved[("joint", "production")]
        out[key]["integration_error_handoff_vs_joint"] = {
            "gap": _gap(loose[0], tight[0], tight[1]), "position_mm": float(np.linalg.norm(loose[0][:3] - tight[0][:3]) * 1e3)}
    return out


def main() -> int:
    design = driver.load_spec()["design"]
    seeds = [t.seed for t in make_trial_specs(20, driver.PARITY_BASE)]
    (parity_file,) = glob.glob(str(driver.ROOT / "results/wp4_10i3_checkpoints/development_eeaf38fa326a/parity.npz"))
    with np.load(parity_file) as parity:
        worst = {key: float(parity[key].max()) for key in parity.files}
        p3 = parity[f"c2t/{NAME}"]
    record = {
        "id": "WP4.10-I3 V2 diagnosis", "stage": "development, spent seeds (base 41010)",
        "v2_result": {"candidate": "eeaf38f", "limit_sigma": 0.05, "max_sigma": worst, "pass": False,
                      "p3_trials_above_limit": int((p3.max(axis=1) > 0.05).sum()),
                      "p3_max_per_arc_from_arc_2": p3.max(axis=0).round(4).tolist()},
        "trials": [trial(k, seeds[k], design) for k in TRIALS],
        "provenance": {"source": source_revision(driver.ROOT), "python": sys.version.split()[0]},
    }
    OUT.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    for t in record["trials"]:
        print(t["trial"], round(t["joint_gap_at_arc_1"], 4),
              {a: {tol: round(t[a][tol]["gap_production_c2t"], 3) for tol in TOLERANCES} for a in ("arc_2", "arc_3")},
              {a: round(t[a]["integration_error_handoff_vs_joint"]["gap"], 3) for a in ("arc_2", "arc_3")})
    print(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
