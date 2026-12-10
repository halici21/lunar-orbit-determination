"""EU M5 cubature ladder: SR-UKF chi-square consistency of UT(alpha 1e-3), UT(0.35), CKF3 and CKF5.

Predeclaration: ``studies/phase17/configs/eu_m5_cubature_ladder_predeclaration.json``.  The script
refuses to run the gate seed unless that file says ``APPROVED_BY_OWNER``.  Synthetic Level-0 data
only; no LRO tracking data is read.  The trial set is the F4 G3 set
(``studies/phase17/scripts/f4_phase_gate.py``) with a new base seed.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m5_cubature_ladder.py            # gate run, 100 trials
    python studies/phase17/scripts/eu_m5_cubature_ladder.py --smoke    # 1 trial, seed 1, no statistics

Statistics: average NEES/NIS against ``chi_square_average_interval`` (WP4.6; Bar-Shalom, Li &
Kirubarajan 2001, s5.4).
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT))

from lunar_od.diagnostics import chi_square_average_interval  # noqa: E402
from lunar_od.filters import UnscentedTransformConfig, run_lunar_ukf  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402
from tests.test_ekf_smoother import MU_MOON, _add_noise, _arc, _earth, _sun  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m5_cubature_ladder_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m5_cubature_ladder.json"
BASE_SEED = 20261209  # predeclared; 20261206, 20261102 and 7 are not reused
TRIALS = 100
TOL = dict(rtol=1e-12, atol=1e-13)  # F4 G3 integration tolerances
P0 = np.diag([200.0**2] * 3 + [0.2**2] * 3)  # 200 m / 0.2 m/s cold start (F4 G3)
VARIANTS = {
    "UT_alpha_1e-3": UnscentedTransformConfig(alpha=1e-3),
    "UT_alpha_0.35": UnscentedTransformConfig(alpha=0.35),
    "CKF3": UnscentedTransformConfig(point_rule="cubature3"),
    "CKF5": UnscentedTransformConfig(point_rule="cubature5"),
}
GATED = ("CKF3", "CKF5")


class _WarningCounter(logging.Handler):
    def __init__(self) -> None:
        super().__init__(level=logging.WARNING)
        self.count = 0

    def emit(self, record: logging.LogRecord) -> None:
        self.count += 1


def _run_variant(t, obs, guess, geo, config, truth_final):
    try:
        ukf = run_lunar_ukf(t, obs, guess, P0, geo, MU_MOON, 0.0, 0.0, _earth, _sun, config=config, **TOL)
    except Exception as exc:  # G1 counts exceptions; the study must not stop on one
        return {"exception": f"{type(exc).__name__}: {exc}"}, None
    x, p = ukf.final_state, ukf.final_covariance
    finite = bool(np.all(np.isfinite(x)) and np.all(np.isfinite(p)))
    rec = {"exception": None, "finite": finite, "all_updates_accepted": bool(np.all(ukf.accepted_updates))}
    if finite:
        e = x - truth_final
        rec["nees"] = float(e @ np.linalg.solve(p, e))
        rec["position_error_m"] = float(np.linalg.norm(e[:3]))
        rec["nis_sum"] = float(np.sum(ukf.normalized_innovation_squared))
        rec["nis_count"] = int(3 * ukf.normalized_innovation_squared.size)
    return rec, (x, p) if finite else None


def run(base_seed: int, trials: int) -> dict:
    counter = _WarningCounter()
    logging.getLogger("lunar_od.filters").addHandler(counter)
    x0, t, truth, geo, clean = _arc("position", duration_s=3601.0)
    rec = {name: {"trials": [], "fallback_warnings": 0, "wall_s": 0.0} for name in VARIANTS}
    paired = {"CKF5_minus_CKF3": [], "CKF5_minus_UT_alpha_0.35": []}
    for trial in range(trials):
        noise_rng, start_rng = (np.random.default_rng(s) for s in np.random.SeedSequence([base_seed, trial]).spawn(2))
        obs = _add_noise(clean, "position", noise_rng)
        guess = x0 + start_rng.multivariate_normal(np.zeros(6), P0)
        finals = {}
        for name, cfg in VARIANTS.items():
            before, start = counter.count, time.perf_counter()
            r, final = _run_variant(t, obs, guess, geo, cfg, truth[-1])
            rec[name]["wall_s"] += time.perf_counter() - start
            rec[name]["fallback_warnings"] += counter.count - before
            r["trial"] = trial
            rec[name]["trials"].append(r)
            finals[name] = final
        if finals["CKF5"] is not None:
            x5, p5 = finals["CKF5"]
            for key, other in (("CKF5_minus_CKF3", "CKF3"), ("CKF5_minus_UT_alpha_0.35", "UT_alpha_0.35")):
                if finals[other] is not None:
                    d = x5 - finals[other][0]
                    paired[key].append(float(np.sqrt(d @ np.linalg.solve(p5, d))))
    return {"base_seed": base_seed, "trials": trials, "variants": rec, "paired_mahalanobis": paired,
            "source": source_revision(), "packages": package_versions()}


def _stat(value, dimension, count):
    out = {"value": value}
    for conf in (0.99, 0.95):
        lo, hi = chi_square_average_interval(dimension, count, confidence=conf)
        out[f"interval_{round(conf * 100)}"] = (lo, hi)
        out[f"inside_{round(conf * 100)}"] = bool(lo < value < hi)
    return out


def score(raw: dict) -> dict:
    res = {}
    for name, v in raw["variants"].items():
        tr = v["trials"]
        ok = [r for r in tr if r["exception"] is None and r["finite"]]
        nis_sum, nis_count = sum(r["nis_sum"] for r in ok), sum(r["nis_count"] for r in ok)
        res[name] = {
            "exceptions": sum(r["exception"] is not None for r in tr),
            "non_finite": sum(r["exception"] is None and not r["finite"] for r in tr),
            "all_updates_accepted": all(r.get("all_updates_accepted", False) for r in tr),
            "fallback_warnings": v["fallback_warnings"],
            "wall_s": v["wall_s"],
            "anees": _stat(float(np.mean([r["nees"] for r in ok])), 6, len(ok)) if ok else None,
            "anis": _stat(nis_sum / nis_count, 1, nis_count) if nis_count else None,
            "position_error_m_median_p95": (np.percentile([r["position_error_m"] for r in ok], [50, 95]).tolist()
                                            if ok else None),
        }
    res["paired_mahalanobis_median_p95_max"] = {
        k: (np.percentile(v, [50, 95]).tolist() + [max(v)]) if v else None for k, v in raw["paired_mahalanobis"].items()}
    g1 = {n: res[n]["exceptions"] == 0 and res[n]["non_finite"] == 0 and res[n]["all_updates_accepted"] for n in GATED}
    g2 = {n: bool(res[n]["anees"] and res[n]["anis"] and res[n]["anees"]["inside_99"] and res[n]["anis"]["inside_99"])
          for n in GATED}
    res["G1_pass"], res["G2_pass_per_variant"] = all(g1.values()), g2
    res["verdict"] = ("FAIL" if not res["G1_pass"] or not any(g2.values())
                      else "PASS" if all(g2.values()) else "PARTIAL")
    return res


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="1 trial on seed 1; checks only that it runs")
    args = parser.parse_args()
    if args.smoke:
        raw = run(1, 1)
        print(json.dumps({n: [r["exception"] for r in v["trials"]] for n, v in raw["variants"].items()}))
        return
    status = json.loads(PREDECLARATION.read_text(encoding="utf-8"))["status"]
    if status != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {status!r}; the gate seed runs only after owner approval")
    raw = run(BASE_SEED, TRIALS)
    out = {"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": score(raw), "raw": raw}
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(out["scores"], indent=1))


if __name__ == "__main__":
    main()
