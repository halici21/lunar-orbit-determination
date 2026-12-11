"""WP4.10-I post-hoc diagnosis of the G1 failures. Not a predeclared run; gives no verdict.

Question: do the G1 failures of P3, P5 and P6 come from a first-arc fit that stopped at the
production limit of 10 iterations? The candidate runs again on the spent confirmation seeds
with ``max_iter`` 40. That limit reaches the first arc only; the handoff fit has its own.

    python studies/phase17/scripts/wp4_10i_arc1_diagnosis.py
"""
from __future__ import annotations

import json
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import wp4_10i_formal_handoff as driver
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

SCENARIOS = ("P3_ELLIPTIC", "P5_GLOBAL_BIAS", "P6_OUTLIERS")
MAX_ITER = 40
HIGH = 5.0      # NEES/6 above 5 has chi-square(6) probability 4e-5


def summary(nees: np.ndarray, converged: np.ndarray) -> dict[str, object]:
    """Per-arc mean NEES/6 and its split by the outcome of the first arc (trials by arcs)."""
    stopped, high = ~converged[:, 0], nees[:, 0] > HIGH
    return {
        "arc_1_not_converged": int(stopped.sum()), "arc_1_nees_over_6_above_5": int(high.sum()),
        "arc_1_mean": float(nees[:, 0].mean()), "later_arc_max_of_mean": float(nees[:, 1:].mean(0).max()),
        "later_arc_max_of_mean_without_high_arc_1": float(nees[~high, 1:].mean(0).max()),
        "later_arc_max_of_mean_arc_1_converged": float(nees[~stopped, 1:].mean(0).max()) if (~stopped).any() else None,
        "trials_high_at_a_later_arc": np.flatnonzero((nees[:, 1:] > HIGH).any(1)).tolist()}


def main() -> None:
    design = driver.load_spec()["design"]
    settings = {**design["settings"], "max_iter": MAX_ITER}
    recorded = np.load(driver.base.RESULTS / "wp4_10i_formal_handoff_confirmation.npz")
    out = {"status": "post-hoc, spent seeds, no verdict", "max_iter": {"recorded": 10, "repeat": MAX_ITER},
           "source": source_revision(driver.ROOT), "scenarios": {}}
    with ProcessPoolExecutor(8) as pool:
        for name in SCENARIOS:
            s = design["scenarios"][name]
            seeds = [t.seed for t in make_trial_specs(s["trials"], design["seeds"]["confirmation_base"])]
            rows = list(pool.map(driver.run_trial, [(name, s, settings, x, "NEW", s["estimator_type"]) for x in seeds]))
            out["scenarios"][name] = {
                "recorded": summary(recorded[f"{name}/NEW/nees"], recorded[f"{name}/NEW/converged"]),
                "repeat": summary(np.stack([r["nees"] for r in rows]), np.stack([r["converged"] for r in rows]))}
            print(name, json.dumps(out["scenarios"][name], indent=1), flush=True)
    path = driver.base.RESULTS / "wp4_10i_arc1_diagnosis.json"
    path.write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
