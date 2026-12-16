"""WP4.10-I2 exploratory diagnosis: does the fixed handoff process noise cause the G3 loss in P9?

After the WP4.10-I2 confirmation (``NOT_QUALIFIED``: G3 fails in the held-out P9 orbit) the
repaired handoff's position error levels off near 0.25 m after arc 6, while today's handoff
keeps falling. The candidate cause is the process noise added at every handoff
(0.1 m, 1e-5 m/s, 1 sigma; ``arc_handoff.handoff_process_noise``). This script repeats the
repaired handoff with smaller process noise on the SAME, now spent, confirmation trials and
compares with today's handoff recorded in the confirmation file. No verdict; nothing here
changes the WP4.10-I2 verdict, and no production code is changed.

Validity control: ``Q_DEFAULT`` must reproduce the confirmation NEW errors bit for bit.
The predictions of each part were written and committed before that part was run.
Part 1 (``PREDICTIONS``): four scenarios, five process noises. Part 2 (``PREDICTIONS_2``,
asked by the owner after part 1): the other eight scenarios with the part-1 candidate
0.01 m / 1e-6 m/s and one value between it and the default.

    python studies/phase17/scripts/wp4_10i2_q_diagnosis.py --workers 8 --part 1
    python studies/phase17/scripts/wp4_10i2_q_diagnosis.py --workers 8 --part 2

Units: m, m/s; NEES is in orbit-frame coordinates, divided by 6.
"""
from __future__ import annotations

import argparse
import json
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np

import lunar_od as lod
import wp4_10_formal_handoff as base
import wp4_10_handoff_core as core
import wp4_10i_exploratory as prototype
import wp4_10i2_formal_handoff as i2
from lunar_od.monte_carlo import make_trial_specs
from lunar_od.run_provenance import source_revision

ROOT = base.ROOT
CONFIRMATION = ROOT / "studies/phase17/results/wp4_10i2_formal_handoff_confirmation.npz"
OUTPUT = {1: ROOT / "studies/phase17/results/wp4_10i2_q_diagnosis.json",
          2: ROOT / "studies/phase17/results/wp4_10i2_q_diagnosis_part2.json"}
CHECKPOINTS = ROOT / "results/wp4_10i2_q_diagnosis"
SCENARIOS = {1: ("P9_HELD_OUT", "P10_HELD_OUT_OUTLIERS", "P3_ELLIPTIC", "P1_RANGE_RATE"),
             2: ("P6_OUTLIERS", "P11_POSITION_OUTLIERS", "P12_ELLIPTIC_OUTLIERS", "P7_28_DAY_BLS",
                 "P2_POSITION", "P4_TWO_WAY_RANGE", "P5_GLOBAL_BIAS", "P8_200_KM")}
#: Handoff process noise, 1 sigma per axis: (position m, velocity m/s); None = the production default.
VARIANTS: dict[str, tuple[float, float] | None] = {
    "Q_DEFAULT": None,
    "Q_ZERO": (0.0, 0.0),
    "Q_POSITION_ONLY": (0.1, 0.0),
    "Q_VELOCITY_1E-6": (0.1, 1e-6),
    "Q_SMALL": (0.01, 1e-6),
    "Q_MID": (0.03, 1e-6),
}
PART_VARIANTS = {1: ("Q_DEFAULT", "Q_ZERO", "Q_POSITION_ONLY", "Q_VELOCITY_1E-6", "Q_SMALL"),
                 2: ("Q_DEFAULT", "Q_SMALL", "Q_MID")}
PREDICTIONS = {
    "written": "2026-12-12, before any run of this script",
    "if_cause": "in P9 the NEW/BASE ratio falls as the process noise falls, and Q_ZERO gives an upper bound <= 1.05 "
                "and a median error at arc 12 <= 0.15 m",
    "partly": "the ratio falls with the process noise but every variant keeps an upper bound > 1.05",
    "not_cause": "Q_ZERO keeps a ratio >= 1.25 in P9",
    "expected_risk": "smaller process noise may raise NEES/6 above 1.5 (WP4.10-R: M1 without process noise "
                     "failed G1 in its held-out orbit through integration error)",
}

PREDICTIONS_2 = {
    "written": "2026-12-12, after part 1 and before any run of part 2",
    "candidate": "Q_SMALL = 0.01 m, 1e-6 m/s (1 sigma), chosen in part 1 on spent seeds",
    "supports_candidate": "Q_SMALL keeps every gate G1, G3 and G5 in all eight scenarios (G3 against today's handoff; "
                          "P7 against the I3 limit 1.5)",
    "expected_risk": "G1 in the outlier scenarios P6, P11, P12, whose margin under the default is already thin "
                     "(1.35 to 1.40), and in the 112-arc P7 chain",
    "fallback": "if Q_SMALL fails only G1 there, Q_MID (0.03 m, 1e-6 m/s) shows whether a value between the "
                "two keeps both gates; part 1 did not run Q_MID",
}


def _covariance(sigmas: tuple[float, float] | None) -> np.ndarray | None:
    if sigmas is None:
        return None
    return np.diag([sigmas[0] ** 2] * 3 + [sigmas[1] ** 2] * 3)


def run_trial(job: tuple[str, dict[str, Any], dict[str, Any], int, str]) -> dict[str, np.ndarray]:
    """One seeded chain of the repaired handoff with the variant's process noise."""
    name, scenario, settings, seed, variant = job
    n = scenario["arcs"]
    try:
        setup = base._setup(name, scenario)
        arcs, eph = base._arcs(setup, scenario, seed), setup["ephemeris"]
        robust = bool(scenario.get("robust_outlier_rejection"))
        prototype.corrupt({"bias": "bias_mode" in scenario}, arcs, seed)
        if robust:
            i2.add_outliers(arcs, scenario["measurement_type"], seed)
        options = {} if "bias_mode" not in scenario else {      # as in wp4_10i2_formal_handoff.run_chain
            "bias_mode": scenario["bias_mode"], "initial_bias": np.zeros(len(scenario["true_bias_sigma"]))}
        result = lod.run_batch_arc_sequence(
            arcs, scenario["measurement_type"], "formal", scenario["estimator_type"], *setup["mu"],
            eph.earth_position, eph.sun_position, robust_outlier_rejection=robust,
            cold_start_bank=[base._cold_start(seed)] + [np.zeros(6)] * (len(arcs) - 1),
            max_iter=settings["max_iter"], rtol=settings["rtol"], atol=settings["atol"],
            process_noise_covariance=_covariance(VARIANTS[variant]), **options)
    except Exception as exc:                 # recorded as a failed trial
        print("FAILED TRIAL", name, variant, seed, repr(exc)[:300], flush=True)
        return {"error": np.full((n, 6), np.nan), "nees": np.full(n, np.nan), "converged": np.zeros(n, bool)}
    rows, truth = result.arc_results, [a.truth_state_history_mci[0, :6] for a in arcs]
    return {
        "error": np.array([r.estimated_state - x for r, x in zip(rows, truth)]),
        "nees": np.array([np.nan if r.posterior_covariance is None else
                          core.orbit_frame_nees(r.estimated_state, x, r.posterior_covariance[:6, :6]) / 6.0
                          for r, x in zip(rows, truth)]),
        "converged": np.array([r.algorithmic_success for r in rows]),
    }


def _records(name: str, variant: str, scenario: dict[str, Any], settings: dict[str, Any],
             seeds: list[int], pool: ProcessPoolExecutor) -> dict[str, np.ndarray]:
    out = CHECKPOINTS / f"{name}_{variant}.npz"
    if not out.exists():
        rows = list(pool.map(run_trial, [(name, scenario, settings, s, variant) for s in seeds]))
        out.parent.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out, **{k: np.stack([r[k] for r in rows]) for k in rows[0]})
        print("done", name, variant, flush=True)
    with np.load(out) as data:
        return {k: data[k] for k in data.files}


def summarise(record: dict[str, np.ndarray], reference: dict[str, np.ndarray], boot: dict[str, Any]) -> dict[str, Any]:
    """Ratio to today's handoff, NEES per arc and median position error per arc."""
    failed = np.isnan(record["error"]).any(axis=(1, 2))
    rms, ref = base._rms_position(record), base._rms_position(reference)
    keep = ~failed & np.isfinite(ref)
    per_arc = np.nanmean(record["nees"][keep, 1:], axis=0)
    position = np.linalg.norm(record["error"][keep, :, :3], axis=2)
    return {
        "failed_trials": int(failed.sum()),
        "ratio_and_upper_bound_vs_BASE": list(core.accuracy_ratio_upper(rms[keep], ref[keep], **boot)),
        "anees_over_6_max": float(per_arc.max()), "anees_over_6_mean": float(per_arc.mean()),
        "anees_over_6_per_arc": per_arc.round(4).tolist(),
        "median_position_error_per_arc_m": np.median(position, axis=0).round(4).tolist(),
        "converged_fraction_worst_arc": float(record["converged"][keep, 1:].mean(axis=0).min()),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--part", type=int, choices=(1, 2), default=1)
    args = parser.parse_args(argv)
    spec = i2.load_spec()
    design, limits = spec["design"], spec["thresholds"]
    seed_base = design["seeds"]["confirmation_base"]
    boot = dict(seed=design["seeds"]["bootstrap_seed"], resamples=limits["bootstrap_resamples"],
                confidence=limits["bootstrap_confidence"])
    confirmation = np.load(CONFIRMATION)
    limit_p7 = limits["accuracy_ratio_upper_max_P7_vs_BASE"]
    summary: dict[str, Any] = {}
    validity: dict[str, bool] = {}
    with ProcessPoolExecutor(args.workers) as pool:
        for name in SCENARIOS[args.part]:
            scenario = design["scenarios"][name]
            seeds = [t.seed for t in make_trial_specs(scenario["trials"], seed_base)]
            reference = {k: confirmation[f"{name}/BASE/{k}"] for k in ("error", "nees", "converged")}
            recorded_new = confirmation[f"{name}/NEW/error"]
            summary[name] = {"BASE": summarise(reference, reference, boot)}
            for variant in PART_VARIANTS[args.part]:
                record = _records(name, variant, scenario, design["settings"], seeds, pool)
                if variant == "Q_DEFAULT":
                    validity[name] = bool(np.array_equal(record["error"], recorded_new, equal_nan=True))
                summary[name][variant] = summarise(record, reference, boot)
                s = summary[name][variant]
                print(name, variant, "ratio %.3f / %.3f" % tuple(s["ratio_and_upper_bound_vs_BASE"]),
                      "NEES/6 max %.3f" % s["anees_over_6_max"], flush=True)
    OUTPUT[args.part].write_text(json.dumps({
        "id": "WP4.10-I2-Q-DIAGNOSIS", "part": args.part, "kind": "exploratory, spent seeds, no verdict",
        "seed_base": seed_base,
        "variants_sigma_position_m_velocity_mps": {v: VARIANTS[v] for v in PART_VARIANTS[args.part]},
        "predictions": PREDICTIONS if args.part == 1 else PREDICTIONS_2,
        "limits": {"anees_over_6_per_arc_max": limits["anees_over_6_per_arc_max"],
                   "accuracy_ratio_upper_max": limits["accuracy_ratio_upper_max"],
                   "accuracy_ratio_upper_max_P7_vs_BASE": limit_p7,
                   "converged_fraction_min": limits["converged_fraction_min"]},
        "validity_Q_DEFAULT_reproduces_confirmation": validity,
        "scenarios": summary, "provenance": {"source": source_revision(ROOT)},
    }, indent=1), encoding="utf-8")
    print(OUTPUT[args.part])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
