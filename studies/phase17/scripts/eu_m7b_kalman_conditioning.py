"""EU M7b study: the corrected EKF loss estimate of ``lunar_od.kalman_conditioning``, judged wherever a run may end.

Predeclaration: ``studies/phase17/configs/eu_m7b_kalman_conditioning_predeclaration.json``. The gate seed runs only
when that file says ``APPROVED_BY_OWNER``. No measurement value and no LRO data is read. The covariance recursions
and the 100-digit reference are those of ``eu_m7_kalman_conditioning.py``; the gates are evaluated after every update
as if the run ended there, and a third stratum updates with the range component only.

Every finished case is written to ``studies/phase17/generated/eu_m7b_kalman_conditioning/<commit>/`` (gitignored); a
restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m7b_kalman_conditioning.py --smoke        # 8 cases per stratum of seed 7
    python studies/phase17/scripts/eu_m7b_kalman_conditioning.py --workers 8    # gate run
"""
from __future__ import annotations

import argparse
import json
import logging
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eu_m7_kalman_conditioning as m7  # noqa: E402  (pins one BLAS thread; import before numpy)

import numpy as np  # noqa: E402

from lunar_od.kalman_conditioning import DEGRADED_TOLERANCE, kalman_conditioning, prediction_loss  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

ROOT = m7.ROOT
PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m7b_kalman_conditioning_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m7b_kalman_conditioning.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m7b_kalman_conditioning"
BASE_SEED, SMOKE_SEED = 20261216, 7
STRATA = {"wide": 400, "range_only": 200, "project": 100}
D_MATTERS, D_HARMLESS, MIN_CASES = m7.D_MATTERS, m7.D_HARMLESS, m7.MIN_CASES
FILTERS = ("ekf", "sr_ukf")


def case_inputs(base_seed, stratum, index):
    """The drawn parameters and the update steps; the range-only stratum keeps the first measurement component."""
    rng = np.random.default_rng([base_seed, list(STRATA).index(stratum), index])
    case = {"stratum": stratum, "case": index} | m7.draw_parameters(rng, index, stratum != "project")
    keep = slice(0, 1) if stratum == "range_only" else slice(None)
    steps = [(phi, dt, h[keep], (r * case["r_factor"])[keep, keep]) for phi, dt, h, r in m7.arc_model(case["kind"])]
    return case, steps


def loss_estimates(form, rows, steps):
    """Loss estimate after every update: the module's, and for the EKF the two that the hypotheses need."""
    predicted, updated, s = (list(column) for column in zip(*rows))
    r = [step[3] for step in steps[:len(rows)]]
    if form == "sr_ukf":
        return {"module": kalman_conditioning(s, r).loss_estimate}
    return {"module": kalman_conditioning(s, r, predicted, updated).loss_estimate,
            "eu_m7": m7.ekf_estimate_m7(predicted, s, r),
            "rule_removed_only": np.maximum.accumulate(prediction_loss(predicted))}


def judge(error, estimate):
    """Misses and false alarms of one case; ``error`` is the running maximum of D over the updates."""
    flag = estimate > DEGRADED_TOLERANCE
    missed, false = (error > D_MATTERS) & ~flag, (error < D_HARMLESS) & flag
    first = lambda mask: int(np.argmax(mask)) if mask.any() else None  # noqa: E731
    return {"estimate": float(estimate[-1]), "flagged": bool(flag[-1]),
            "first_missed_update": first(missed), "first_false_update": first(false),
            "missed_at_end": bool(missed[-1]), "false_at_end": bool(false[-1]),
            "largest_error_not_flagged": float(np.max(error[~flag], initial=0.0)),
            "smallest_error_flagged": float(np.min(error[flag], initial=math.inf))}


def run_case(base_seed, stratum, index):
    getcontext().prec = m7.DIGITS
    logging.getLogger("lunar_od.filters").disabled = True  # re-factorisation warnings, expected at extreme priors
    clock = time.perf_counter()
    case, steps = case_inputs(base_seed, stratum, index)
    p0 = np.diag([case["sigma_r_m"] ** 2] * 3 + [case["sigma_v_mps"] ** 2] * 3)
    exact = m7.reference(steps, p0, case["q_m2_s3"])
    roots = [m7._decimal_cholesky(p) for p in exact]
    forms = {}
    with np.errstate(all="ignore"):
        for form in FILTERS:
            rows, complete = m7._history(form, steps, p0, case["q_m2_s3"])
            if not rows:
                raise RuntimeError(f"{form} failed at the first update of {stratum} case {index}; no estimate exists.")
            error = [m7.relative_variance_error(row[1], e, root) for row, e, root in zip(rows, exact, roots)]
            missing = len(steps) - len(rows)  # updates after a failure count as a total loss
            error = np.maximum.accumulate(error + [math.inf] * missing)
            forms[form] = {"complete": complete, "error": float(error[-1]), "estimates": {
                name: judge(error, np.pad(value, (0, missing), mode="edge"))
                for name, value in loss_estimates(form, rows, steps).items()}}
    return case | {"forms": forms, "wall_s": time.perf_counter() - clock}


def _record_case(path, stratum, index):
    partial = path.with_suffix(".partial")
    partial.write_text(json.dumps(run_case(BASE_SEED, stratum, index)), encoding="utf-8")
    partial.replace(path)  # atomic: an interrupted write never looks like a finished case


def run_all(workers, checkpoint_dir):
    checkpoint_dir.mkdir(parents=True, exist_ok=True)
    paths = {(s, i): checkpoint_dir / f"{s}_{i:03d}.json" for s, n in STRATA.items() for i in range(n)}
    pending = [key for key, path in paths.items() if not path.exists()]
    print(f"{len(paths) - len(pending)} of {len(paths)} cases already recorded", flush=True)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for job in [pool.submit(_record_case, paths[key], *key) for key in pending]:
            job.result()  # raises if the case failed
    return [json.loads(path.read_text(encoding="utf-8")) for path in paths.values()]


# --- scores -----------------------------------------------------------------------------------------------


def _count(records, form, estimate, key):
    """Case names for which ``key`` holds, for one estimate of one filter. Update index 0 is a hit, not a False."""
    values = [(r, r["forms"][form]["estimates"][estimate][key]) for r in records]
    return m7._ids([r for r, value in values if value is not None and value is not False])


def _ratio(records, form):
    pairs = [(r["forms"][form]["error"], r["forms"][form]["estimates"]["module"]["estimate"]) for r in records]
    values = [error / estimate for error, estimate in pairs if 1e-12 <= estimate <= 1e-2]
    return {"cases": len(values), "min_median_max": [min(values), float(np.median(values)), max(values)]}


def _margins(records, form):
    judged = [r["forms"][form]["estimates"]["module"] for r in records]
    return {"largest_error_not_flagged": max(j["largest_error_not_flagged"] for j in judged),
            "smallest_error_flagged": min(j["smallest_error_flagged"] for j in judged)}


def score(records):
    """Gates, validity condition and hypotheses exactly as predeclared."""
    by_stratum = {s: [r for r in records if r["stratum"] == s] for s in STRATA}
    g1 = {f: _count(records, f, "module", "first_missed_update") for f in FILTERS}
    g2 = {f: _count(records, f, "module", "first_false_update") for f in FILTERS}
    project = by_stratum["project"]
    g3 = {f: {"largest_error": max(r["forms"][f]["error"] for r in project),
              "flagged": _count(project, f, "module", "flagged")} for f in FILTERS}
    gates = {"G1": {"missed": g1, "pass": not any(g1.values())},
             "G2": {"false_alarms": g2, "pass": not any(g2.values())},
             "G3": {**g3, "pass": all(v["largest_error"] < D_MATTERS and not v["flagged"] for v in g3.values())}}
    validity = {s: {f: {"above_1e-3": sum(r["forms"][f]["error"] > D_MATTERS for r in by_stratum[s]),
                        "below_1e-6": sum(r["forms"][f]["error"] < D_HARMLESS for r in by_stratum[s])}
                    for f in FILTERS} for s in ("wide", "range_only")}
    valid = len(records) == sum(STRATA.values()) and all(
        n >= MIN_CASES for s in validity.values() for f in s.values() for n in f.values())
    h1 = _count(by_stratum["wide"], "ekf", "eu_m7", "first_false_update")
    h2 = _count(records, "ekf", "rule_removed_only", "first_missed_update")
    passed = valid and all(g["pass"] for g in gates.values())
    return {
        "gates": gates, "validity": {**validity, "holds": valid}, "verdict": "PASS" if passed else "FAIL",
        "reason": None if valid else "NOT_EVALUABLE",
        "hypotheses": {"H1": {"cases_with_false_alarm": h1, "supported": bool(h1)},
                       "H2": {"cases_with_miss": h2, "supported": bool(h2)}},
        "ekf_estimates_compared": {
            name: {"cases_missed": len(_count(records, "ekf", name, "first_missed_update")),
                   "cases_false": len(_count(records, "ekf", name, "first_false_update"))}
            for name in ("eu_m7", "rule_removed_only", "module")},
        "at_last_update_only": {f: {"missed": _count(records, f, "module", "missed_at_end"),
                                    "false_alarms": _count(records, f, "module", "false_at_end")} for f in FILTERS},
        "margins_over_all_updates": {f: _margins(records, f) for f in FILTERS},
        "error_over_estimate": {f: _ratio(records, f) for f in FILTERS},
        "failed_recursions": {f: sum(not r["forms"][f]["complete"] for r in records) for f in FILTERS}}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="8 cases per stratum of seed 7; no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    if args.smoke:
        for stratum in STRATA:
            for i in range(8):
                record = run_case(SMOKE_SEED, stratum, i)
                print(stratum, i, {f: (f"{v['error']:.1e}", f"{v['estimates']['module']['estimate']:.1e}")
                                   for f, v in record["forms"].items()}, flush=True)
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the case records are keyed by it")
    start = time.perf_counter()
    records = run_all(args.workers, CHECKPOINTS / source["git_commit"])
    scores = score(records)
    raw = {"base_seed": BASE_SEED, "tolerance": DEGRADED_TOLERANCE, "decimal_digits": m7.DIGITS,
           "workers": args.workers, "wall_s": time.perf_counter() - start, "cases": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
