"""WP4.10 exploratory diagnosis, written after the verdict. It changes no verdict.

    python studies/phase17/scripts/wp4_10_exploratory.py

v0       arc-1 orbit-frame NEES/6 with 1000 new seeds (base 41004): is the V0 miss chance?
trace    C3 relinearisation at the first handoff of S2, up to 60 passes, spent confirmation seeds
damping  the same handoff, all 100 trials, with half of each relinearisation step

Scenarios and estimator settings come from the WP4.10 predeclaration.
Units: m, m/s, s; epochs are seconds from the scenario epoch (TDB).
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np
from scipy.stats import chi2

import wp4_10_formal_handoff as driver
import wp4_10_handoff_core as core

SPEC = driver.load_spec()["design"]
SCENARIO = "S2_POSITION"
V0_BASE, V0_TRIALS = 41004, 1000
TRACE_TRIALS = (0, 1, 2, 3, 7, 14, 15, 66, 82, 99)   # 2 and 3 settle; the others do not
PASSES = 60
WORKERS = 10


def first_arc(job: tuple[str, int]) -> float:
    """Orbit-frame NEES/6 of one cold-started arc; no handoff."""
    name, seed = job
    scenario = SPEC["scenarios"][name]
    setup = driver._setup(name, scenario)
    arc = driver._arcs(setup, scenario, seed)[0]
    truth = arc.truth_state_history_mci[0, :6]
    x, _, stats, _ = driver._fit("H_HOT", setup, scenario, SPEC["estimator"], arc,
                                 truth + driver._cold_start(seed), {}, "srif")
    return core.orbit_frame_nees(x, truth, stats.posterior_covariance) / 6.0


def relinearise(job: tuple[int, str, float]) -> dict[str, Any]:
    """Second arc of one S2 trial: relinearisation steps (sigma) and NEES/6 per pass."""
    seed, variant, damping = job
    scenario, est = SPEC["scenarios"][SCENARIO], SPEC["estimator"]
    setup = driver._setup(SCENARIO, scenario)
    first, second = driver._arcs(setup, scenario, seed)[:2]
    start = first.truth_state_history_mci[0, :6] + driver._cold_start(seed)
    x, _, stats, _ = driver._fit(variant, setup, scenario, est, first, start, {}, "srif")
    x0, prior, _ = driver._handoff(variant, setup, est, x, stats,
                                   float(first.t_pass_s[0]), float(second.t_pass_s[0]))
    truth = second.truth_state_history_mci[0, :6]
    point = driver._estimate(setup, scenario, est, second, x0, prior, "srif")[0][:6]
    steps, nees = [], []
    for _ in range(2, PASSES + 1):
        mean, r = core.relinearised_prior(point, x0, prior["prior_sqrt_information"])
        x, _, stats = driver._estimate(setup, scenario, est, second, mean, {"prior_sqrt_information": r}, "srif")
        p = stats.posterior_covariance
        steps.append(float(np.max(np.abs(x[:6] - point) / np.sqrt(np.diag(p)))))
        nees.append(core.orbit_frame_nees(x[:6], truth, p) / 6.0)
        if steps[-1] <= driver.OUTER_TOL_SIGMA:
            break
        point = point + damping * (x[:6] - point)
    return {"settled": steps[-1] <= driver.OUTER_TOL_SIGMA, "steps_sigma": steps, "nees_over_6": nees}


def main() -> int:
    seeds = [t.seed for t in driver.make_trial_specs(100, SPEC["seeds"]["confirmation_base"])]
    record: dict[str, Any] = {"status": "exploratory, after the verdict", "v0": {}, "damping": {}}
    with ProcessPoolExecutor(WORKERS) as pool:
        new = [t.seed for t in driver.make_trial_specs(V0_TRIALS, V0_BASE)]
        for name in SPEC["scenarios"]:
            v = np.array(list(pool.map(first_arc, [(name, s) for s in new], chunksize=20)))
            total, dof = 6.0 * v.sum(), 6 * v.size
            record["v0"][name] = {
                "trials": v.size, "mean": float(v.mean()), "standard_error": float(v.std(ddof=1) / v.size**0.5),
                "chi2_p_two_sided": float(2.0 * min(chi2.sf(total, dof), chi2.cdf(total, dof))),
                "fraction_above_99pct": float(np.mean(6.0 * v > chi2.ppf(0.99, 6)))}
        traces = pool.map(relinearise, [(seeds[k], "C3_EQ_ORBIT_FRAME", 1.0) for k in TRACE_TRIALS])
        record["trace"] = {str(k): t for k, t in zip(TRACE_TRIALS, traces)}
        for variant in driver.ORBIT_FRAME:
            rows = list(pool.map(relinearise, [(s, variant, 0.5) for s in seeds]))
            last = np.array([r["nees_over_6"][-1] for r in rows])
            good = np.array([r["settled"] for r in rows])
            record["damping"][variant] = {
                "damping": 0.5, "settled_fraction": float(good.mean()), "mean_nees_over_6": float(last.mean()),
                "mean_nees_over_6_settled": float(last[good].mean()),
                "max_nees_over_6_settled": float(last[good].max()),
                "unsettled_trials": np.flatnonzero(~good).tolist()}
    path = driver.RESULTS / "wp4_10_formal_handoff_exploratory.json"
    path.write_text(json.dumps(record, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(json.dumps({k: record[k] for k in ("v0", "damping")}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
