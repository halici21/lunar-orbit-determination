"""WP4.10-I3 D0 diagnosis: is the wrong outlier mask of a no-prior arc a search failure or a cost failure?

WP4.10-I2 traced the P11 arc-2 NEES tail to the robust refit of arc 1, which has no prior:
it sometimes keeps an injected outlier or rejects good components, and its covariance does
not show the error. The mask minimises the truncated quadratic loss
``F(xi) = sum(min(r_i(xi)**2, 9))`` (Hinich and Talwar 1975) by a local search.

For every refit of arc 1 this script also fits the oracle mask (the injected outliers
removed), refines it by the same mask-and-fit rule while ``F`` falls, and compares ``F`` at
both points. ``F(oracle) < F(found)`` means a better point of the same loss exists and the
search missed it (search failure, candidate C1). ``F(oracle) >= F(found)`` means the loss
itself prefers the wrong point (cost failure; by the approved plan, K1 = A, I then stop and
return to the owner). A ``CLEAN_ARC1`` counterfactual (arc-1 outliers removed) checks the
mechanism in P6, P10 and P12. Spent seeds (41010), first three arcs, handoff process noise
0.01 m / 1e-6 m/s. No verdict and no production change.

Validity control: ``AS_RUN`` must reproduce the WP4.10-I2 Q-diagnosis NEES of arcs 1 to 3
bit for bit. The predictions and the decision rule were committed before the first run.

    python studies/phase17/scripts/wp4_10i3_d0_diagnosis.py --workers 8

Units: m, m/s; NEES is in orbit-frame coordinates, divided by 6; F is dimensionless.
"""
from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from typing import Any

import numpy as np
from scipy.stats import chi2

import lunar_od as lod
import lunar_od.arc_handoff as arc_handoff
import lunar_od.scenarios as scenarios
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
import wp4_10i2_formal_handoff as i2
import wp4_10i2_q_diagnosis as qdiag
from lunar_od.arc_outliers import OUTLIER_SIGMA
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
SCENARIOS = ("P11_POSITION_OUTLIERS", "P6_OUTLIERS", "P10_HELD_OUT_OUTLIERS", "P12_ELLIPTIC_OUTLIERS")
ARCS, Q, BAD = 3, "Q_SMALL", 5.0       # BAD: a refit with NEES/6 above this is a wrong solution
VARIANTS = ("AS_RUN", "CLEAN_ARC1")
OUTPUT = ROOT / "studies/phase17/results/wp4_10i3_d0_diagnosis.json"
MARGIN = 1e-6                          # F differences below this are ties (dimensionless)
PREDICTIONS = {
    "written": "2026-12-13, before any run of this script",
    "decision_rule": "C1 (search repair) if F(oracle) < F(found) - 1e-6 in more than half of the wrong refits "
                     "(refit NEES/6 > 5) in BOTH P11 and P6; otherwise cost failure: stop and return to the owner "
                     "(K1 = A)",
    "expected": "search failure in at least 60 % of the wrong refits of P11 and P6: the search starts from the "
                "fit with every component, where one large outlier on a 24 to 32 component arc can push good "
                "components past 3 sigma",
    "clean_arc1": "in P6, P10 and P12 CLEAN_ARC1 lowers the arc-1 estimator mean NEES/6 to <= 1.2 and lowers "
                  "the arc-2 mean NEES/6",
    "trial_79": "the P11 trial 79 arc-2 value 5.10 is a chi-square tail draw; P2 (position, no outliers, same "
                "noise) shows trial-arcs above 5 at a rate of the same order",
}

_HIT0: dict[str, np.ndarray] = {}
_LOG: list[dict[str, Any]] = []
_ROBUST, _REFIT = arc_handoff.robust_map_fit, scenarios.refit_first_arc


def _loss(rows: Any, xi: np.ndarray) -> float:
    residual = rows(xi)[0]
    return float(np.sum(np.minimum(residual**2, OUTLIER_SIGMA**2)))


def _robust(rows: Any, solve: Any, components: int, prior_factor: np.ndarray, start: np.ndarray) -> Any:
    """The production fit; for a fit without a prior also the refined oracle mask and both losses."""
    found = _ROBUST(rows, solve, components, prior_factor, start)
    if len(prior_factor) == 0:
        active = ~_HIT0["hit"]
        fit = raw = solve(active, prior_factor, start)
        for _ in range(10):
            new = np.abs(rows(fit.xi)[0]) <= OUTLIER_SIGMA
            if np.array_equal(new, active):
                break
            trial = solve(new, prior_factor, fit.xi)
            if not _loss(rows, trial.xi) < _loss(rows, fit.xi):
                break
            active, fit = new, trial
        _LOG.append({"F_found": _loss(rows, found.fit.xi), "F_oracle_raw": _loss(rows, raw.xi),
                     "F_oracle": _loss(rows, fit.xi), "oracle_converged": bool(fit.converged),
                     "found_active": found.active.copy()})
    return found


def _refit(*args: Any) -> Any:
    out = _REFIT(*args)
    _LOG[-1].update(estimate=out[0][:6].copy(), covariance=out[1][:6, :6].copy())
    return out


arc_handoff.robust_map_fit, scenarios.refit_first_arc = _robust, _refit


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, str]) -> dict[str, np.ndarray]:
    """First three arcs of one chain; for AS_RUN also the losses of the arc-1 refit."""
    name, scenario, settings, seed, variant = job
    setup = base._setup(name, scenario)
    arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
    prototype.corrupt({"bias": False}, arcs, seed)
    clean = arcs[0].obs_data.copy()
    i2.add_outliers(arcs, scenario["measurement_type"], seed)          # drawn for all arcs, as in the run
    cols = slice(1, 1 + i2.COMPONENTS[scenario["measurement_type"]])
    _HIT0["hit"] = (arcs[0].obs_data[:, cols] != clean[:, cols]).ravel()
    if variant == "CLEAN_ARC1":
        arcs[0].obs_data[:] = clean
        _HIT0["hit"][:] = False
    arcs = arcs[:ARCS]
    _LOG.clear()
    result = lod.run_batch_arc_sequence(
        arcs, scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
        eph.earth_position, eph.sun_position, robust_outlier_rejection=True,
        cold_start_bank=[base._cold_start(seed)] + [np.zeros(6)] * (ARCS - 1),
        max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"],
        process_noise_covariance=qdiag._covariance(qdiag.VARIANTS[Q]))
    assert len(_LOG) == 1 and _LOG[0]["found_active"].size == _HIT0["hit"].size
    truth = [a.truth_state_history_mci[0, :6] for a in arcs]
    log, hit = _LOG[0], _HIT0["hit"]
    return {
        "nees": np.array([core.orbit_frame_nees(r.estimated_state, x, r.posterior_covariance[:6, :6]) / 6.0
                          for r, x in zip(result.arc_results, truth)]),
        "refit_nees": np.array(core.orbit_frame_nees(log["estimate"], truth[0], log["covariance"]) / 6.0),
        "F": np.array([log["F_found"], log["F_oracle_raw"], log["F_oracle"]]),
        "oracle_converged": np.array(log["oracle_converged"]),
        "outliers": np.array(int(hit.sum())),
        "missed": np.array(int(np.sum(hit & log["found_active"]))),
    }


def _verdict(record: dict[str, np.ndarray], wrong: np.ndarray) -> dict[str, Any]:
    f = record["F"]
    search = wrong & (f[:, 2] < f[:, 0] - MARGIN)
    return {"wrong_refits": int(wrong.sum()), "search_failures": int(search.sum()),
            "search_failure_fraction": float(search.sum() / max(wrong.sum(), 1)),
            "raw_oracle_better": int(np.sum(wrong & (f[:, 1] < f[:, 0] - MARGIN))),
            "oracle_not_converged": int(np.sum(wrong & ~record["oracle_converged"])),
            "F_found_minus_F_oracle_of_wrong_refits": np.round(f[wrong, 0] - f[wrong, 2], 3).tolist()}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    args = parser.parse_args(argv)
    design = i2.load_spec()["design"]
    out: dict[str, Any] = {}
    validity: dict[str, bool] = {}
    with ProcessPoolExecutor(args.workers) as pool:
        for name in SCENARIOS:
            scenario = design["scenarios"][name]
            seeds = [t.seed for t in make_trial_specs(scenario["trials"], design["seeds"]["confirmation_base"])]
            records = {}
            for variant in VARIANTS:
                rows = list(pool.map(run_trial, [(name, scenario, design["settings"], s, variant) for s in seeds]))
                records[variant] = {k: np.stack([r[k] for r in rows]) for k in rows[0]}
                print("done", name, variant, np.round(records[variant]["nees"].mean(axis=0), 3), flush=True)
            with np.load(qdiag.CHECKPOINTS / f"{name}_{Q}.npz") as data:
                validity[name] = bool(np.array_equal(records["AS_RUN"]["nees"], data["nees"][:, :ARCS],
                                                     equal_nan=True))
            run = records["AS_RUN"]
            out[name] = {
                "arc_mean_nees_over_6": {v: np.round(r["nees"].mean(axis=0), 3).tolist() for v, r in records.items()},
                "trials_above_5_per_arc": {v: (r["nees"] > BAD).sum(axis=0).tolist() for v, r in records.items()},
                "trials_with_missed_outlier_arc1": int((run["missed"] > 0).sum()),
                "refit_mean_nees_over_6": {v: float(r["refit_nees"].mean()) for v, r in records.items()},
                "search_vs_cost": {"refit_nees_above_5": _verdict(run, run["refit_nees"] > BAD),
                                   "by_missed_outlier": _verdict(run, run["missed"] > 0),
                                   "by_estimator_arc1_nees_above_5": _verdict(run, run["nees"][:, 0] > BAD)},
            }
    with np.load(qdiag.CHECKPOINTS / f"P2_POSITION_{Q}.npz") as data:
        p2 = data["nees"][:, 1:]
    out["trial_79_reference_P2"] = {
        "trial_arcs": int(np.isfinite(p2).sum()), "trial_arcs_above_5": int((p2 > BAD).sum()),
        "chi2_6_expected_fraction_above_5": float(chi2.sf(6 * BAD, 6)),
    }
    OUTPUT.write_text(json.dumps({
        "id": "WP4.10-I3-D0", "kind": "exploratory, spent seeds, no verdict", "arcs": ARCS,
        "process_noise_sigma_position_m_velocity_mps": qdiag.VARIANTS[Q], "predictions": PREDICTIONS,
        "validity_AS_RUN_reproduces_q_diagnosis": validity, "scenarios": out,
        "provenance": {"source": source_revision(ROOT)},
    }, indent=1), encoding="utf-8")
    print(OUTPUT)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
