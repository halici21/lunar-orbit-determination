"""EU M7 stage 2 (report-only): the production QR update of the SR-UKF on the 500 EU M7 gate cases.

No predeclaration: this replay judges no gate. It reruns the EU M7 covariance recursions (seed 20261215, same arc,
cases, 100-digit reference and error metric; ``eu_m7_kalman_conditioning.py``) for three square-root updates:

* ``downdate``: ``square_root_ukf_update`` with the default ``covariance_update="downdate"`` (the M7 ``sr_ukf`` form);
* ``qr``: the same function with ``covariance_update="qr"`` (``lunar_od.sqrt_update``);
* ``statistically_linearised``: the rejected design ``[[F, A^T], [0, L]]``, ``A = L^-1 Pxz``,
  ``F F^T = R + sum wc e e^T``, ``e_i = dz_i - A^T L^-1 dx_i`` (all weights of these cases are positive).

It also records the sigma-point moment round-off ``||W - I||_2`` behind ``SIGMA_POINT_MOMENT_TOLERANCE``. Results:
``studies/phase17/results/eu_m7_stage2_qr_replay.json``; report
``docs/validation/eu-m7-stage2-srukf-qr-2026-12-12.md``.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m7_stage2_qr_replay.py --workers 8
"""
from __future__ import annotations

import argparse
import json
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from decimal import getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eu_m7_kalman_conditioning as m7  # noqa: E402  (pins one BLAS thread through eu_m2_noise_mle)

import numpy as np  # noqa: E402
from scipy.linalg import solve_triangular  # noqa: E402

from lunar_od.filters import (  # noqa: E402
    SquareRootUKFState, UnscentedTransformConfig, _sigma_points_from_sqrt, square_root_ukf_update,
)
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

OUT = m7.ROOT / "studies" / "phase17" / "results" / "eu_m7_stage2_qr_replay.json"
QR = replace(m7.CKF3, covariance_update="qr")


def qr(steps, p, q):
    root = np.linalg.cholesky(p)
    for phi, dt, h, r in steps:
        predicted, points, wm, wc = m7._sr_prediction(root, phi, dt, q)
        state, _ = square_root_ukf_update(predicted, points, wm, wc, np.zeros(len(r)), lambda x: h @ x, r, config=QR)
        root = state.sqrt_p
        yield predicted.p, state.p, None


def statistically_linearised(steps, p, q):
    root = np.linalg.cholesky(p)
    for phi, dt, h, r in steps:
        predicted, points, _, wc = m7._sr_prediction(root, phi, dt, q)
        lower, m = predicted.sqrt_p, len(r)
        dx, dz = points - predicted.x, (points - predicted.x) @ h.T
        w = solve_triangular(lower, dx.T, lower=True)
        a = (w * wc) @ dz
        e = dz.T - a.T @ w
        f = np.linalg.qr(np.hstack([np.linalg.cholesky(r), e * np.sqrt(wc)]).T, mode="r").T
        pre = np.block([[f, a.T], [np.zeros((len(lower), m)), lower]])
        root = np.linalg.qr(pre.T, mode="r").T[m:, m:]
        root = root * np.where(np.diag(root) < 0.0, -1.0, 1.0)
        yield predicted.p, root @ root.T, None


FORMS = {"downdate": m7.downdate, "qr": qr, "statistically_linearised": statistically_linearised}


def run_case(key):
    getcontext().prec = m7.DIGITS
    stratum, index = key
    case = m7.draw_case(m7.BASE_SEED, stratum, index)
    steps = [(phi, dt, h, r * case["r_factor"]) for phi, dt, h, r in m7.arc_model(case["kind"])]
    p0 = np.diag([case["sigma_r_m"] ** 2] * 3 + [case["sigma_v_mps"] ** 2] * 3)
    exact = m7.reference(steps, p0, case["q_m2_s3"])
    roots = [m7._decimal_cholesky(p) for p in exact]
    m7.FORMS.update(FORMS)
    forms = {}
    with np.errstate(all="ignore"):
        for form in FORMS:
            rows, complete = m7._history(form, steps, p0, case["q_m2_s3"])
            errors = [m7.relative_variance_error(row[1], e, root) for row, e, root in zip(rows, exact, roots)]
            forms[form] = {"complete": complete, "error": max(errors, default=math.inf) if complete else math.inf}
    return case | {"forms": forms}


def moment_round_off():
    """``||W - I||_2`` of the sigma points of a 6-state lunar state (|r| = 1.9e6 m) for diagonal priors."""
    x = np.array([1.2e6, -1.1e6, 0.9e6, 900.0, 1000.0, -400.0])
    rules = {"unscented 0.35": UnscentedTransformConfig(), "unscented 1e-3": UnscentedTransformConfig(alpha=1e-3),
             "cubature3": m7.CKF3, "cubature5": UnscentedTransformConfig(point_rule="cubature5")}
    out = {}
    for name, cfg in rules.items():
        for sigma_r in (1.0, 10.0, 1e3, 1e5):
            lower = np.diag([sigma_r] * 3 + [1e-3 * sigma_r] * 3)
            points, _, wc = _sigma_points_from_sqrt(x, lower, cfg)
            w = solve_triangular(lower, (points - x).T, lower=True)
            out[f"{name}, sigma_r {sigma_r:g} m"] = float(np.linalg.norm((w * wc) @ w.T - np.eye(6), 2))
    return out


def score(records):
    h1 = [r for r in records if m7.D_HARMLESS < r["forms"]["downdate"]["error"] < 1.0]
    ratios = {f: [r["forms"][f]["error"] / r["forms"]["downdate"]["error"] for r in h1]
              for f in ("qr", "statistically_linearised")}
    worst = sorted(h1, key=lambda r: r["forms"]["qr"]["error"] / r["forms"]["downdate"]["error"])[-3:]
    project = [r for r in records if r["stratum"] == "project"]
    return {
        "h1_cases": len(h1),
        "ratio_to_downdate": {f: {"max": max(v), "median": float(np.median(v)), "above_0_01": sum(x > 0.01 for x in v)}
                              for f, v in ratios.items()},
        "largest_qr_ratio_cases": [f"{r['stratum']}_{r['case']:03d}" for r in worst],
        "project_largest_error": {f: max(r["forms"][f]["error"] for r in project) for f in FORMS},
        "qr_not_above_downdate": sum(r["forms"]["qr"]["error"] <= r["forms"]["downdate"]["error"] for r in records),
        "incomplete": {f: sum(not r["forms"][f]["complete"] for r in records) for f in FORMS},
        "moment_round_off": moment_round_off(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    source = source_revision()
    start = time.perf_counter()
    keys = [(s, i) for s, n in m7.STRATA.items() for i in range(n)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(run_case, keys, chunksize=4))
    scores = score(records)
    raw = {"base_seed": m7.BASE_SEED, "decimal_digits": m7.DIGITS, "workers": args.workers,
           "wall_s": time.perf_counter() - start, "cases": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"scores": scores, "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
