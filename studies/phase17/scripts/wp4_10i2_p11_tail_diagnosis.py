"""WP4.10-I2 exploratory diagnosis: where does the arc-2 NEES tail of P11 come from?

With the handoff process noise 0.01 m / 1e-6 m/s (part 2 of ``wp4_10i2_q_diagnosis.py``) P11
(position measurements with outliers) fails G1 at arc 2 only: mean NEES/6 1.61 over 200
trials, from five trials with NEES/6 > 5. In those trials the first arc is already
overconfident, and the first-arc NEES/6 is high in every outlier scenario (P11 mean 7.11,
P6 7.40) but not without outliers (P2 0.96).

This script repeats the first three arcs of P11 on the SAME, spent, trials, with that
process noise, and records what the handoff does inside: the refit of arc 1, the prior of
arcs 2 and 3 (propagated estimate and covariance, process noise included), which injected
outliers each robust fit kept, which good components it rejected, and whether it dropped
its prior. Two counterfactual runs remove the injected outliers of arc 1, or of arc 2 only.
No verdict; nothing here changes the WP4.10-I2 verdict, and no production code is changed.

Validity control: ``AS_RUN`` must reproduce the part-2 NEES of arcs 1 to 3 bit for bit.
The predictions below were written and committed before the first run.

    python studies/phase17/scripts/wp4_10i2_p11_tail_diagnosis.py --workers 8

Units: m, m/s; NEES is in orbit-frame coordinates, divided by 6.
"""
from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np

import lunar_od as lod
import lunar_od.arc_handoff as arc_handoff
import lunar_od.scenarios as scenarios
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
import wp4_10i2_formal_handoff as i2
import wp4_10i2_q_diagnosis as qdiag
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
NAME, ARCS, Q = "P11_POSITION_OUTLIERS", 3, "Q_SMALL"
PART2_CHECKPOINT = qdiag.CHECKPOINTS / f"{NAME}_{Q}.npz"
OUTPUT = ROOT / "studies/phase17/results/wp4_10i2_p11_tail_diagnosis.json"
#: Arc (0-based) whose injected outliers are removed again; None keeps them all.
VARIANTS: dict[str, int | None] = {"AS_RUN": None, "CLEAN_ARC1": 0, "CLEAN_ARC2": 1}
TAIL = 5.0          # a trial is in the tail when its arc-2 NEES/6 exceeds this
PREDICTIONS = {
    "written": "2026-12-12, before any run of this script",
    "H1_first_arc": "the tail starts in the robust refit of arc 1, which has no prior: in the tail trials the refit "
                    "NEES/6 and the arc-2 prior NEES/6 exceed 5, arc 1 keeps an injected outlier or rejects good "
                    "components, and CLEAN_ARC1 brings the arc-2 mean NEES/6 to <= 1.2 with no trial above 5",
    "H2_second_arc": "the tail starts in arc 2: the arc-2 prior NEES/6 is <= 2 in the tail trials, arc 2 keeps an "
                     "injected outlier, and CLEAN_ARC2 removes the tail",
    "H3_prior_dropped": "arc 2 drops its prior in the tail trials and its fit alone is overconfident; trial 1 has the "
                        "same arc-2 NEES/6 (57.6) under every process noise, which points to this",
    "expected": "H1 for most tail trials, H3 for trial 1; if no hypothesis fits, the cause stays BILINMIYOR",
}

_LOG: list[dict[str, Any]] = []
_ORIGINAL = {"robust": arc_handoff.robust_map_fit, "refit": scenarios.refit_first_arc,
             "solve": scenarios.solve_handoff_arc}


def _robust(*args: Any, **kwargs: Any) -> Any:
    fit = _ORIGINAL["robust"](*args, **kwargs)
    _LOG.append({"active": fit.active.copy(), "prior_kept": fit.prior_kept})
    return fit


def _refit(*args: Any) -> Any:
    out = _ORIGINAL["refit"](*args)
    _LOG[-1].update(kind="refit", estimate=out[0][:6].copy(), covariance=out[1][:6, :6].copy())
    return out


def _solve(arc: Any, dynamics: Any, reference: Any, prior_covariance: Any) -> Any:
    out = _ORIGINAL["solve"](arc, dynamics, reference, prior_covariance)
    _LOG[-1].update(kind="handoff", prior_mean=np.asarray(reference, float)[:6].copy(),
                    prior_covariance=np.asarray(prior_covariance, float)[:6, :6].copy())
    return out


arc_handoff.robust_map_fit, scenarios.refit_first_arc, scenarios.solve_handoff_arc = _robust, _refit, _solve


def run_trial(job: tuple[dict[str, Any], dict[str, Any], int, str]) -> dict[str, np.ndarray]:
    """First three arcs of one P11 chain with the handoff recorded from inside."""
    scenario, settings, seed, variant = job
    setup = base._setup(NAME, scenario)
    arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
    prototype.corrupt({"bias": False}, arcs, seed)
    clean = [a.obs_data.copy() for a in arcs]
    i2.add_outliers(arcs, scenario["measurement_type"], seed)          # drawn for all arcs, as in the run
    cols = slice(1, 1 + i2.COMPONENTS[scenario["measurement_type"]])
    hits = [(a.obs_data[:, cols] != c[:, cols]).ravel() for a, c in zip(arcs, clean)]
    if VARIANTS[variant] is not None:
        arcs[VARIANTS[variant]].obs_data[:] = clean[VARIANTS[variant]]
        hits[VARIANTS[variant]][:] = False
    arcs, hits = arcs[:ARCS], hits[:ARCS]
    _LOG.clear()
    result = lod.run_batch_arc_sequence(
        arcs, scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
        eph.earth_position, eph.sun_position, robust_outlier_rejection=True,
        cold_start_bank=[base._cold_start(seed)] + [np.zeros(6)] * (ARCS - 1),
        max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"],
        process_noise_covariance=qdiag._covariance(qdiag.VARIANTS[Q]))
    truth = [a.truth_state_history_mci[0, :6] for a in arcs]
    assert all(h.size == e["active"].size for h, e in zip(hits, _LOG))
    assert [e["kind"] for e in _LOG] == ["refit"] + ["handoff"] * (ARCS - 1), [e.get("kind") for e in _LOG]
    rows = result.arc_results
    out: dict[str, Any] = {
        "nees": [core.orbit_frame_nees(r.estimated_state, x, r.posterior_covariance[:6, :6]) / 6.0
                 for r, x in zip(rows, truth)],
        "position_error_m": [float(np.linalg.norm(r.estimated_state[:3] - x[:3])) for r, x in zip(rows, truth)],
        "refit_nees": core.orbit_frame_nees(_LOG[0]["estimate"], truth[0], _LOG[0]["covariance"]) / 6.0,
        "refit_position_error_m": float(np.linalg.norm(_LOG[0]["estimate"][:3] - truth[0][:3])),
        "prior_nees": [np.nan] + [core.orbit_frame_nees(e["prior_mean"], x, e["prior_covariance"]) / 6.0
                                  for e, x in zip(_LOG[1:], truth[1:])],
        "outliers": [int(h.sum()) for h in hits],
        "missed": [int(np.sum(h & e["active"])) for h, e in zip(hits, _LOG)],
        "good_rejected": [int(np.sum(~h & ~e["active"])) for h, e in zip(hits, _LOG)],
        "prior_kept": [True] + [bool(e["prior_kept"]) for e in _LOG[1:]],
    }
    return {k: np.asarray(v) for k, v in out.items()}


def _summary(record: dict[str, np.ndarray], tail: np.ndarray) -> dict[str, Any]:
    def per(mask: np.ndarray) -> dict[str, Any]:
        return ({k: np.round(v[mask].astype(float), 3).tolist() for k, v in record.items()}
                | {"trial": np.flatnonzero(mask).tolist()})
    n = record["nees"]
    return {
        "arc_mean_nees_over_6": np.round(n.mean(axis=0), 3).tolist(),
        "trials_above_5_per_arc": (n > TAIL).sum(axis=0).tolist(),
        "refit_nees_mean_median": [float(record["refit_nees"].mean()), float(np.median(record["refit_nees"]))],
        "trials_refit_above_5": int((record["refit_nees"] > TAIL).sum()),
        "trials_with_missed_outlier_per_arc": (record["missed"] > 0).sum(axis=0).tolist(),
        "trials_with_good_rejected_per_arc": (record["good_rejected"] > 0).sum(axis=0).tolist(),
        "trials_prior_dropped_per_arc": (~record["prior_kept"]).sum(axis=0).tolist(),
        "tail_trials_of_AS_RUN": per(tail),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    design = i2.load_spec()["design"]
    scenario = design["scenarios"][NAME]
    seeds = [t.seed for t in make_trial_specs(scenario["trials"], design["seeds"]["confirmation_base"])]
    with np.load(PART2_CHECKPOINT) as data:
        part2 = data["nees"][:, :ARCS]
    records: dict[str, dict[str, np.ndarray]] = {}
    with ProcessPoolExecutor(args.workers) as pool:
        for variant in VARIANTS:
            rows = list(pool.map(run_trial, [(scenario, design["settings"], s, variant) for s in seeds]))
            records[variant] = {k: np.stack([r[k] for r in rows]) for k in rows[0]}
            print("done", variant, np.round(records[variant]["nees"].mean(axis=0), 3), flush=True)
    tail = records["AS_RUN"]["nees"][:, 1] > TAIL
    OUTPUT.write_text(json.dumps({
        "id": "WP4.10-I2-P11-TAIL", "kind": "exploratory, spent seeds, no verdict", "scenario": NAME,
        "arcs": ARCS, "process_noise_sigma_position_m_velocity_mps": qdiag.VARIANTS[Q],
        "predictions": PREDICTIONS, "tail_threshold_nees_over_6": TAIL,
        "validity_AS_RUN_reproduces_part2": bool(np.array_equal(records["AS_RUN"]["nees"], part2, equal_nan=True)),
        "variants": {v: _summary(r, tail) for v, r in records.items()},
        "provenance": {"source": source_revision(ROOT)},
    }, indent=1), encoding="utf-8")
    print(OUTPUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
