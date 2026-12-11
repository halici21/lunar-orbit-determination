"""SR-UKF default alpha study: is alpha 0.35 chi-square consistent and less optimistic than 1e-3?

Predeclaration: ``studies/phase17/configs/f4_ukf_alpha_default_predeclaration.json``.
The script refuses to run until the owner has approved it.  The problem (arc, prior,
noise, integration tolerances) is imported from ``f4_phase_gate.py`` so that it is the
F4 G3 problem; only the base seed and the trial count differ.  Synthetic Level-0 data
only; no LRO tracking data is read.

Run from the repository root with the package installed::

    python studies/phase17/scripts/f4_ukf_alpha_default.py

Statistics: average NEES/NIS against ``chi_square_average_interval`` (WP4.6;
Bar-Shalom, Li & Kirubarajan 2001, s5.4).  Units: SI.
"""
from __future__ import annotations

import json
import logging
import time
from collections import Counter

import numpy as np

# Run as a script: the directory of this file is on sys.path, and f4_phase_gate adds
# the repository root for the shared arc fixture in tests/test_ekf_smoother.py.
from f4_phase_gate import (MU_MOON, P0, ROOT, TOL, _add_noise, _arc, _earth, _sun, _ukf_trial,
                           _WarningCounter)
from lunar_od.diagnostics import chi_square_average_interval
from lunar_od.estimators import estimate_position_bls_lm
from lunar_od.filters import UnscentedTransformConfig
from lunar_od.run_provenance import package_versions, source_revision

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "f4_ukf_alpha_default_predeclaration.json"
RESULT = ROOT / "studies" / "phase17" / "results" / "f4_ukf_alpha_default.json"

BASE_SEED = 20261211
TRIALS = 500
CANDIDATE = "alpha_0.35"
PRESENT = "alpha_1e-3"
ALPHAS = {CANDIDATE: 0.35, PRESENT: 1e-3}
GATE_CONFIDENCE = 0.99
REPORT_CONFIDENCE = 0.95
PAIRED_Z_MIN = 2.326  # one-sided 99 % normal quantile
MEDIAN_POSITION_REL_LIMIT = 0.20  # hypothesis H3 only, not a gate

LOGGER = logging.getLogger("f4_ukf_alpha_default")


def run_trials(base_seed: int, trials: int) -> dict:
    """Run BLS-LM and the SR-UKF at each alpha on common random numbers."""
    counter = _WarningCounter()
    logging.getLogger("lunar_od.filters").addHandler(counter)
    x0, t, truth, geo, clean = _arc("position", duration_s=3601.0)
    bls: list[dict] = []
    ukf = {name: {"alpha": alpha, "trials": [], "fallback_warnings": 0, "wall_s": 0.0}
           for name, alpha in ALPHAS.items()}
    bls_wall_s = 0.0
    for trial in range(trials):
        noise_rng, start_rng = (np.random.default_rng(s)
                                for s in np.random.SeedSequence([base_seed, trial]).spawn(2))
        obs = _add_noise(clean, "position", noise_rng)
        guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)

        start = time.perf_counter()
        x, status, stats = estimate_position_bls_lm(t, obs, guess, geo, MU_MOON, 0.0, 0.0, _earth, _sun,
                                                    return_posterior=True, **TOL)
        bls_wall_s += time.perf_counter() - start
        err = x - x0
        bls.append({"trial": trial, "status": status,
                    "nees": float(err @ np.linalg.solve(stats.posterior_covariance, err))})

        for variant in ukf.values():
            before, start = counter.count, time.perf_counter()
            row, run, finite = _ukf_trial(t, obs, guess, geo, UnscentedTransformConfig(alpha=variant["alpha"]))
            variant["wall_s"] += time.perf_counter() - start
            variant["fallback_warnings"] += counter.count - before
            row["trial"] = trial
            if run is not None and finite:
                err = run.final_state - truth[-1]
                row["nees"] = float(err @ np.linalg.solve(run.final_covariance, err))
                row["position_error_m"] = float(np.linalg.norm(err[:3]))
                row["nis_sum"] = float(np.sum(run.normalized_innovation_squared))
                row["nis_components"] = 3 * int(run.normalized_innovation_squared.size)
            variant["trials"].append(row)
        if (trial + 1) % 50 == 0:
            LOGGER.info("%d/%d trials done", trial + 1, trials)  # progress only, no statistic
    return {"base_seed": base_seed, "trials": trials, "bls": bls, "bls_wall_s": bls_wall_s, "ukf": ukf}


def _average_statistic(value: float, dimension: int, count: int) -> dict:
    gate = chi_square_average_interval(dimension, count, confidence=GATE_CONFIDENCE)
    report = chi_square_average_interval(dimension, count, confidence=REPORT_CONFIDENCE)
    return {"value": value, "count": count,
            "interval_99": list(gate), "inside_99": bool(gate[0] < value < gate[1]),
            "interval_95": list(report), "inside_95": bool(report[0] < value < report[1])}


def _score_variant(variant: dict) -> dict:
    rows = variant["trials"]
    valid = [r for r in rows if "nees" in r]
    out = {"alpha": variant["alpha"],
           "exceptions": sum(r["exception"] is not None for r in rows),
           "non_finite": sum(r["exception"] is None and not r["finite"] for r in rows),
           "all_updates_accepted": all(r.get("all_updates_accepted", False) for r in rows),
           "fallback_warnings": variant["fallback_warnings"], "wall_s": variant["wall_s"]}
    if valid:
        components = sum(r["nis_components"] for r in valid)
        position = [r["position_error_m"] for r in valid]
        out["anees"] = _average_statistic(float(np.mean([r["nees"] for r in valid])), 6, len(valid))
        out["anis"] = _average_statistic(sum(r["nis_sum"] for r in valid) / components, 1, components)
        out["position_error_m"] = {"median": float(np.median(position)), "p95": float(np.percentile(position, 95))}
    return out


def score(raw: dict) -> dict:
    """Apply the predeclared gates G1-G3 and the stated hypotheses."""
    variants = {name: _score_variant(v) for name, v in raw["ukf"].items()}
    candidate, present = variants[CANDIDATE], variants[PRESENT]
    nees = {name: {r["trial"]: r["nees"] for r in v["trials"] if "nees" in r} for name, v in raw["ukf"].items()}
    common = sorted(nees[CANDIDATE].keys() & nees[PRESENT].keys())
    diff = np.array([nees[PRESENT][k] - nees[CANDIDATE][k] for k in common])
    if diff.size > 1:
        standard_error = float(np.std(diff, ddof=1) / np.sqrt(diff.size))
        paired = {"count": int(diff.size), "mean": float(np.mean(diff)), "standard_error": standard_error,
                  "z": float(np.mean(diff) / standard_error)}
    else:
        paired = {"count": int(diff.size), "mean": None, "standard_error": None, "z": None}

    gates = {
        "G1_robustness": candidate["exceptions"] == 0 and candidate["non_finite"] == 0
        and candidate["all_updates_accepted"],
        "G2_chi_square_consistency": "anees" in candidate and candidate["anees"]["inside_99"]
        and candidate["anis"]["inside_99"],
        "G3_less_optimistic_than_present_default": paired["z"] is not None and paired["z"] > PAIRED_Z_MIN,
    }
    hypotheses = {"H1_candidate_consistent": gates["G2_chi_square_consistency"]}
    if "anees" in candidate and "anees" in present:
        ratio = present["position_error_m"]["median"] / candidate["position_error_m"]["median"]
        hypotheses["H2_present_default_optimistic"] = present["anees"]["value"] > present["anees"]["interval_99"][1]
        hypotheses["H3_median_position_error_similar"] = abs(ratio - 1.0) <= MEDIAN_POSITION_REL_LIMIT
    bls_nees = [r["nees"] for r in raw["bls"]]
    return {"gates": gates, "verdict": "PASS" if all(gates.values()) else "FAIL", "hypotheses": hypotheses,
            "variants": variants, "paired_nees_present_minus_candidate": paired,
            "bls": {"status_counts": dict(Counter(r["status"] for r in raw["bls"])),
                    "anees": _average_statistic(float(np.mean(bls_nees)), 6, len(bls_nees)),
                    "wall_s": raw["bls_wall_s"]}}


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    status = json.loads(PREDECLARATION.read_text(encoding="utf-8"))["status"]
    if status != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {status}; the owner must approve it before any computation")
    source = source_revision()
    raw = run_trials(BASE_SEED, TRIALS)
    result = {"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "source": source,
              "packages": package_versions(), "scores": score(raw), "raw": raw}
    RESULT.write_text(json.dumps(result, indent=1) + "\n", encoding="utf-8")
    print(json.dumps({"verdict": result["scores"]["verdict"], **result["scores"]["gates"]}))


if __name__ == "__main__":
    main()
