"""WP4.10-R exploratory diagnosis, written after the verdict. It changes no verdict.

    python studies/phase17/scripts/wp4_10r_exploratory.py

Question: why does M1 (no process noise) fail G1 in S3? Tested explanation: the
integration error of the estimator at rtol = atol = 1e-12. The first 40 confirmation
trials of S3 are repeated at 3e-14; truth, noise and cold starts stay the same.
The arc-to-arc propagation error against the truth history is recorded at both tolerances.
Units: m, m/s, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np

from lunar_od import scenarios as sc
from lunar_od.monte_carlo import make_trial_specs

import wp4_10_formal_handoff as base
import wp4_10r_formal_handoff as driver

SPEC = driver.load_spec()["design"]
TOLERANCES = (1e-12, 3e-14)        # 3e-14 is just above the DOP853 floor of 100 eps
TRIALS, WORKERS = 40, 10


def handoff_error(job: tuple[str, float]) -> list[float]:
    """Position error (m) of one true arc-start state propagated to the next arc start."""
    name, tol = job
    scenario = SPEC["scenarios"][name]
    setup = base._setup(name, scenario)
    eph, arcs = setup["ephemeris"], base._arcs(setup, scenario, 1)
    out = []
    for a, b in zip(arcs, arcs[1:]):
        x, _ = sc._propagate_formal_handoff(
            a.truth_state_history_mci[0, :6], np.eye(6), float(a.t_pass_s[0]), float(b.t_pass_s[0]), *setup["mu"],
            eph.earth_position, eph.sun_position, None, rtol=tol, atol=tol)
        out.append(float(np.linalg.norm(x[:3] - b.truth_state_history_mci[0, :3])))
    return out


def main() -> int:
    name = "S3_HELD_OUT"
    seeds = [t.seed for t in make_trial_specs(TRIALS, SPEC["seeds"]["confirmation_base"])]
    record: dict[str, Any] = {"status": "exploratory, after the verdict", "trials": TRIALS,
                              "handoff_position_error_m": {}, "m1_s3": {}}
    with ProcessPoolExecutor(WORKERS) as pool:
        for tol in TOLERANCES:
            for scenario in SPEC["scenarios"]:
                record["handoff_position_error_m"][f"{scenario}/{tol:g}"] = pool.submit(
                    handoff_error, (scenario, tol)).result()
            est = {**SPEC["estimator"], "rtol": tol, "atol": tol}
            rows = list(pool.map(driver.run_trial, [
                (name, SPEC["scenarios"][name], est, s, "M1_MAP", False) for s in seeds]))
            nees, error = np.stack([r["nees"] for r in rows]), np.stack([r["error"] for r in rows])
            sigma = np.median(np.stack([r["sigma"] for r in rows]), axis=0)
            record["m1_s3"][f"{tol:g}"] = {
                "anees_over_6_per_arc": nees.mean(axis=0).tolist(),
                "mean_error_over_sigma_last_arc": (error.mean(axis=0)[-1] / sigma[-1]).tolist()}
    path = base.RESULTS / "wp4_10r_formal_handoff_exploratory.json"
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps(record["m1_s3"], indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
