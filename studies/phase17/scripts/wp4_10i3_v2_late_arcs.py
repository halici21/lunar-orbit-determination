"""WP4.10-I3 V2 after amendment A3: why production and the C2TH record still part at late P3 arcs.

V2 on candidate 2c62f22 (development, spent seeds) failed in P3 only: V2 (b) 0.060 posterior
sigma at arc 12, limit 0.05; arcs 2 and 3 now agree within 0.0025. The gap grows along the
chain. This script reruns both chains of the 20 V2 (b) trials of P3 (base 41010) under one
numerical setting at a time, the same for both chains:

* ``E0``: the candidate as it is (handoff tolerances rtol 1e-11, atol 1e-12; stop at 0.01 sigma);
* ``E1``: every handoff integration at 1e-13 / 1e-14 (arc fits and prior propagations);
* ``E2``: the arc fits stop at 1e-4 sigma instead of 0.01 (``arc_handoff.STEP_TOL_SIGMA``);
* ``E4``: only the prior propagations at 1e-13 / 1e-14; the arc fits keep 1e-11 / 1e-12;
* ``E5``: only the arc fits at 1e-13 / 1e-14; propagations after arc 3 keep 1e-11 / 1e-12.

Each value is the largest orbit-frame gap of the C2TH chain from the production estimate in
the production posterior sigmas (the V2 (b) statistic). Exploration on spent seeds: no gate,
no verdict, no production change.

    python studies/phase17/scripts/wp4_10i3_v2_late_arcs.py --workers 12

Units: posterior sigma; tolerances are the integrator's rtol / atol.
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np

import wp4_10i3_c2_development as development
import wp4_10i3_formal_handoff as driver
from lunar_od import arc_handoff as ah
from lunar_od import scenarios
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

NAME = "P3_ELLIPTIC"
TIGHT, HANDOFF = (1e-13, 1e-14), (1e-11, 1e-12)
#: setting -> (fit tolerances tight, prior propagations tight, stop limit in sigma)
SETTINGS = {"E0": (False, False, 0.01), "E1": (True, True, 0.01), "E2": (False, False, 1e-4),
            "E4": (False, True, 0.01), "E5": (True, False, 0.01)}
OUT = driver.base.RESULTS / "wp4_10i3_v2_late_arcs.json"


def _chains(job: tuple[str, int, int]) -> list[float]:
    """Both chains of one trial under one setting; module state is restored afterwards."""
    label, index, seed = job
    fits_tight, propagation_tight, stop = SETTINGS[label]
    design = driver.load_spec()["design"]
    scenario, settings = design["scenarios"][NAME], design["settings"]
    saved = (scenarios.handoff_tolerances, scenarios._propagate_formal_handoff, scenarios.refit_first_arcs,
             scenarios.refit_first_arc, development._ORIGINAL_PROPAGATE, ah.STEP_TOL_SIGMA)
    original = saved[1]
    first_epoch = float(driver.base._arcs(driver.base._setup(NAME, scenario), scenario, seed)[0].t_pass_s[0])

    def propagate(x: Any, p: Any, t0: float, t1: float, *args: Any, rtol: float, atol: float, **kwargs: Any) -> Any:
        if propagation_tight:
            rtol, atol = TIGHT
        elif t0 != first_epoch:             # after arc 3: the handoff tolerances, whatever the fits use
            rtol, atol = HANDOFF
        return original(x, p, t0, t1, *args, rtol=rtol, atol=atol, **kwargs)

    try:
        if fits_tight:
            scenarios.handoff_tolerances = lambda rtol, atol: TIGHT
        ah.STEP_TOL_SIGMA = stop
        scenarios._propagate_formal_handoff = propagate
        development._ORIGINAL_PROPAGATE = propagate
        result, arcs, _ = driver.second.run_chain((NAME, scenario, settings, seed, "formal", scenario["estimator_type"]))
        if result.numerical_profile["handoff_first_arc"] != driver.JOINT:
            raise RuntimeError("production did not fit arcs 1 and 2 together")
        record = development.run_trial((NAME, scenario, settings, seed, "C2TH"))
    finally:
        (scenarios.handoff_tolerances, scenarios._propagate_formal_handoff, scenarios.refit_first_arcs,
         scenarios.refit_first_arc, development._ORIGINAL_PROPAGATE, ah.STEP_TOL_SIGMA) = saved
    return [driver._sigma_gap(row, arc.truth_state_history_mci[0, :6] + error[:6])
            for row, arc, error in zip(result.arc_results[1:], arcs[1:], record["error"][1:])]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    seeds = [t.seed for t in make_trial_specs(driver.PARITY_TRIALS, driver.PARITY_BASE)]
    jobs = [(label, k, seed) for label in SETTINGS for k, seed in enumerate(seeds)]
    with ProcessPoolExecutor(args.workers) as pool:
        gaps = list(pool.map(_chains, jobs))
    summary = {}
    for label in SETTINGS:
        table = np.array([g for (name, _, _), g in zip(jobs, gaps) if name == label])
        summary[label] = {"max_sigma": float(table.max()), "trials_above_0.05": int((table.max(axis=1) > 0.05).sum()),
                          "max_per_arc_from_arc_2": table.max(axis=0).round(4).tolist(),
                          "max_per_trial": table.max(axis=1).round(4).tolist()}
        print(label, "max %.4f" % summary[label]["max_sigma"], "above 0.05:", summary[label]["trials_above_0.05"],
              flush=True)
    OUT.write_text(json.dumps({
        "id": "WP4.10-I3 V2 late-arc diagnosis", "stage": "exploration, spent seeds (base 41010), no verdict",
        "scenario": NAME, "trials": driver.PARITY_TRIALS, "limit_sigma": 0.05,
        "settings": {k: {"fit_tolerances": TIGHT if v[0] else HANDOFF,
                         "prior_propagation_tolerances_after_arc_3": TIGHT if v[1] else HANDOFF,
                         "stop_sigma": v[2]} for k, v in SETTINGS.items()},
        "results": summary,
        "provenance": {"source": source_revision(driver.ROOT), "python": sys.version.split()[0]},
    }, indent=1) + "\n", encoding="utf-8", newline="\n")
    print(OUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
