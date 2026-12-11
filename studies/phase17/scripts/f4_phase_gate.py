"""F4 phase gate: G1 summary, G2 SR-UKF exception count and G3/G3b Monte Carlo consistency.

Predeclaration: ``studies/phase17/configs/f4_phase_gate_predeclaration.json``
(owner-approved 2026-12-06 before any computation).  Synthetic Level-0 data only;
no LRO tracking data is read.

Modes (run from the repository root with the package installed):

* ``--mc``: G3 (UKF alpha 0.35, the WP4.7b configuration) and G3b (UKF at the
  then library default alpha 1e-3) over 100 common-random-number trials,
  base seed 20261206.  The trial set replicates
  ``tests/test_mc_consistency_wp4_7b.py`` exactly except for the base seed.
* ``--score``: reads the G1 benchmark summary and the MC record, applies the
  predeclared thresholds and writes ``outputs/f4_gate/gate_values.json``.

Statistics: average NEES/NIS against ``chi_square_average_interval`` (WP4.6;
Bar-Shalom, Li & Kirubarajan 2001, s5.4).
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
import traceback
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from lunar_od.diagnostics import chi_square_average_interval  # noqa: E402
from lunar_od.estimators import estimate_position_bls_lm  # noqa: E402
from lunar_od.filters import UnscentedTransformConfig, run_lunar_ukf  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from tests.test_ekf_smoother import MU_MOON, _add_noise, _arc, _earth, _sun  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "f4_phase_gate_predeclaration.json"
OUT = ROOT / "outputs" / "f4_gate"
CURATED_BENCHMARK = ROOT / "docs" / "figures" / "benchmark" / "summary.json"

BASE_SEED = 20261206  # predeclared; the seen bases 20261102 and 7 are not reused
TRIALS = 100
TOL = dict(rtol=1e-12, atol=1e-13)  # same integration tolerances as the WP4.7b test
P0 = np.diag([200.0**2] * 3 + [0.2**2] * 3)  # 200 m / 0.2 m/s cold start (WP4.7b)
GOVERNING_CONFIDENCE = 0.99  # owner decision 2026-12-06 (option A)
REPORT_CONFIDENCE = 0.95
PLAN_TEXT_BAND = (5.37, 6.69)  # vv-program.md WP4.7 text, report-only
BENCHMARK_MEDIAN_REL_LIMIT = 0.01
SRIF_TERMINATION_MIN = 0.95


class _WarningCounter(logging.Handler):
    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.count = 0

    def emit(self, record: logging.LogRecord) -> None:
        self.count += 1


def _ukf_trial(t, obs, guess, geo, config):
    """Run one SR-UKF; return (record, final_state, final_covariance) without raising."""
    try:
        ukf = run_lunar_ukf(t, obs, guess, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun, config=config, **TOL)
    except Exception as exc:  # G2 counts uncaught exceptions; the gate must not stop on one
        return {"exception": f"{type(exc).__name__}: {exc}",
                "traceback_head": traceback.format_exc().splitlines()[-3:]}, None, None
    finite = bool(np.all(np.isfinite(ukf.final_state)) and np.all(np.isfinite(ukf.final_covariance)))
    return {"exception": None, "finite": finite,
            "all_updates_accepted": bool(np.all(ukf.accepted_updates))}, ukf, finite


def run_mc() -> dict:
    counter = _WarningCounter()
    logging.getLogger("lunar_od.filters").addHandler(counter)
    x0, t, truth, geo, clean = _arc("position", duration_s=3601.0)
    variants = {"G3_alpha_0.35": UnscentedTransformConfig(alpha=0.35),
                "G3b_default_alpha": UnscentedTransformConfig(alpha=1e-3)}  # the library default until 2026-12-10
    rec = {"base_seed": BASE_SEED, "trials": TRIALS, "bls": [],
           "ukf": {name: {"alpha": cfg.alpha, "trials": [], "nis_sum": 0.0, "nis_count": 0, "fallback_warnings": 0}
                   for name, cfg in variants.items()}}
    start = time.perf_counter()
    for trial in range(TRIALS):
        noise_rng, start_rng = (np.random.default_rng(s)
                                for s in np.random.SeedSequence([BASE_SEED, trial]).spawn(2))
        obs = _add_noise(clean, "position", noise_rng)
        guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)

        x, status, stats = estimate_position_bls_lm(t, obs, guess, geo, MU_MOON, 0.0, 0.0, _earth, _sun,
                                                    return_posterior=True, **TOL)
        err = x - x0
        rec["bls"].append({"trial": trial, "status": status,
                           "nees": float(err @ np.linalg.solve(stats.posterior_covariance, err))})
        for name, cfg in variants.items():
            before = counter.count
            r, ukf, finite = _ukf_trial(t, obs, guess, geo, cfg)
            r["trial"] = trial
            v = rec["ukf"][name]
            v["fallback_warnings"] += counter.count - before
            if ukf is not None and finite:
                e = ukf.final_state - truth[-1]
                r["nees"] = float(e @ np.linalg.solve(ukf.final_covariance, e))
                v["nis_sum"] += float(np.sum(ukf.normalized_innovation_squared))
                v["nis_count"] += 3 * ukf.normalized_innovation_squared.size
            v["trials"].append(r)
    rec["elapsed_s"] = time.perf_counter() - start
    rec["source"] = source_revision()
    rec["packages"] = package_versions()
    return rec


def _inside(value, interval):
    return bool(interval[0] < value < interval[1])


def _stat(value, dimension, count):
    gov = chi_square_average_interval(dimension, count, confidence=GOVERNING_CONFIDENCE)
    rep = chi_square_average_interval(dimension, count, confidence=REPORT_CONFIDENCE)
    out = {"value": value, "interval_99": gov, "inside_99": _inside(value, gov),
           "interval_95": rep, "inside_95": _inside(value, rep)}
    if dimension == 6:
        out["plan_text_band"] = PLAN_TEXT_BAND
        out["inside_plan_text_band"] = _inside(value, PLAN_TEXT_BAND)
    return out


def score_mc(mc: dict) -> dict:
    bls_ok = all(r["status"] in {"Converged", "J-Stab"} for r in mc["bls"])
    res = {"bls_status_all_converged": bls_ok,
           "bls_status_counts": {s: sum(r["status"] == s for r in mc["bls"]) for s in {r["status"] for r in mc["bls"]}},
           "bls_anees": _stat(float(np.mean([r["nees"] for r in mc["bls"]])), 6, mc["trials"])}
    for name, v in mc["ukf"].items():
        nees = [r["nees"] for r in v["trials"] if "nees" in r]
        res[name] = {
            "alpha": v["alpha"],
            "exceptions": sum(r["exception"] is not None for r in v["trials"]),
            "non_finite": sum(r["exception"] is None and not r["finite"] for r in v["trials"]),
            "all_updates_accepted": all(r.get("all_updates_accepted", False) for r in v["trials"]),
            "fallback_warnings": v["fallback_warnings"],
            "ukf_anees": _stat(float(np.mean(nees)), 6, len(nees)) if nees else None,
            "anis": _stat(v["nis_sum"] / v["nis_count"], 1, v["nis_count"]) if v["nis_count"] else None,
        }
    g3 = res["G3_alpha_0.35"]
    res["G3_pass"] = bool(bls_ok and g3["exceptions"] == 0 and g3["all_updates_accepted"]
                          and res["bls_anees"]["inside_99"] and g3["ukf_anees"]["inside_99"]
                          and g3["anis"]["inside_99"])
    return res


def score_benchmark(path: Path) -> dict:
    now = json.loads(path.read_text(encoding="utf-8"))["analysis"]["groups"]
    ref = json.loads(CURATED_BENCHMARK.read_text(encoding="utf-8"))["analysis"]["groups"]
    rows, ok = {}, True
    for key, g in now.items():
        r = ref[key]
        row = {"success_fraction": g["success_fraction"], "exceptions": g["exceptions"],
               "solver_termination_fraction": g["solver_termination_fraction"],
               "median_position_m": g["position_error_m"]["median"],
               "curated_median_position_m": r["position_error_m"]["median"],
               "median_rel_change": g["position_error_m"]["median"] / r["position_error_m"]["median"] - 1.0,
               "nees_mean": g["nees"]["mean"], "curated_nees_mean": r["nees"]["mean"],
               "mean_nees_95_interval": g.get("mean_nees_95_interval")}
        checks = [g["success_fraction"] == 1.0, g["exceptions"] == []]
        if key.endswith("/SRIF"):
            checks.append(g["solver_termination_fraction"] >= SRIF_TERMINATION_MIN)
        if key.endswith("/SRIF") or key.endswith("/BLS-LM"):
            checks.append(abs(row["median_rel_change"]) <= BENCHMARK_MEDIAN_REL_LIMIT)
        row["pass"] = all(checks)
        ok &= row["pass"]
        rows[key] = row
    ukf_runs = sum(now[k]["attempted"] for k in now if k.endswith("/SR-UKF"))
    ukf_exc = sum(len(now[k]["exceptions"]) for k in now if k.endswith("/SR-UKF"))
    return {"groups": rows, "G1_pass": ok, "ukf_runs": ukf_runs, "ukf_exceptions": ukf_exc}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mc", action="store_true")
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--benchmark", type=Path, default=OUT / "benchmark" / "summary.json")
    args = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    if args.mc:
        (OUT / "mc.json").write_text(json.dumps(run_mc(), indent=1), encoding="utf-8")
    if args.score:
        mc = json.loads((OUT / "mc.json").read_text(encoding="utf-8"))
        g1 = score_benchmark(args.benchmark)
        g3 = score_mc(mc)
        mc_ukf = [g3[n] for n in ("G3_alpha_0.35", "G3b_default_alpha")]
        g2 = {"runs": g1["ukf_runs"] + 2 * mc["trials"],
              "exceptions": g1["ukf_exceptions"] + sum(v["exceptions"] for v in mc_ukf),
              "non_finite": sum(v["non_finite"] for v in mc_ukf),
              "fallback_warnings_mc": sum(v["fallback_warnings"] for v in mc_ukf)}
        g2["G2_pass"] = g2["exceptions"] == 0 and g2["non_finite"] == 0
        values = {"predeclaration": str(PREDECLARATION.relative_to(ROOT)), "source": source_revision(),
                  "G1": g1, "G2": g2, "G3": g3}
        (OUT / "gate_values.json").write_text(json.dumps(values, indent=1), encoding="utf-8")
        print(json.dumps({"G1": g1["G1_pass"], "G2": g2["G2_pass"], "G3": g3["G3_pass"]}))


if __name__ == "__main__":
    main()
