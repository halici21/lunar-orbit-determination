"""EU M7 follow-up (report-only): the ``"qr"`` loss estimate of ``lunar_od.kalman_conditioning`` on the EU M7b cases.

No predeclaration: this replay judges no gate. The estimate was chosen on these cases, so they are seen material.
It reruns the 700 EU M7b covariance recursions (seed 20261216, same arc, strata, 100-digit reference and error
measure D_k; ``eu_m7b_kalman_conditioning.py``) with the production QR update of the SR-UKF
(``square_root_ukf_update`` with ``covariance_update="qr"``) and judges, after every update as M7b does:

* ``module``: ``kalman_conditioning(..., covariance_update="qr")``, the running maximum of
  ``max(prediction_loss(P+), eps sqrt(rho))``;
* ``updated_only``: the running maximum of ``prediction_loss(P+)``;
* ``predicted_and_updated``: the Joseph rule, ``max(prediction_loss(P-), prediction_loss(P+))``;
* ``downdate``: the downdate rule ``eps rho`` that ``ukf_conditioning`` applied to every run before.

Results: ``studies/phase17/results/eu_m7_qr_conditioning_replay.json``; report
``docs/validation/eu-m7-qr-conditioning-2026-12-13.md``.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m7_qr_conditioning_replay.py --workers 8
"""
from __future__ import annotations

import argparse
import json
import logging
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from decimal import getcontext
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import eu_m7_kalman_conditioning as m7  # noqa: E402  (pins one BLAS thread; import before numpy)
import eu_m7b_kalman_conditioning as m7b  # noqa: E402

import numpy as np  # noqa: E402

from lunar_od.filters import square_root_ukf_update  # noqa: E402
from lunar_od.kalman_conditioning import kalman_conditioning, prediction_loss  # noqa: E402
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

OUT = m7.ROOT / "studies" / "phase17" / "results" / "eu_m7_qr_conditioning_replay.json"
BASE_SEED = m7b.BASE_SEED
QR = replace(m7.CKF3, covariance_update="qr")
ESTIMATES = ("module", "updated_only", "predicted_and_updated", "downdate")


def qr_rows(steps, p, q):
    """``(P-, P+, S)`` of every update of the production QR recursion."""
    root = np.linalg.cholesky(p)
    for phi, dt, h, r in steps:
        predicted, points, wm, wc = m7._sr_prediction(root, phi, dt, q)
        state, diag = square_root_ukf_update(predicted, points, wm, wc, np.zeros(len(r)), lambda x: h @ x, r,
                                             config=QR)
        root = state.sqrt_p
        yield predicted.p, state.p, diag.innovation_covariance


def history(steps, p0, q):
    """The rows up to the first failure or non-finite matrix, and whether the recursion reached the end."""
    rows = []
    try:
        for row in qr_rows(steps, p0, q):
            if not all(np.all(np.isfinite(m)) for m in row):
                return rows, False
            rows.append(row)
    except np.linalg.LinAlgError:
        return rows, False
    return rows, True


def estimates(rows, steps):
    predicted, updated, s = (list(column) for column in zip(*rows))
    r = [step[3] for step in steps[:len(rows)]]
    module = kalman_conditioning(s, r, None, updated, covariance_update="qr")
    loss_p, loss_u = prediction_loss(predicted), module.updated_loss
    return {"module": module.loss_estimate, "updated_only": np.maximum.accumulate(loss_u),
            "predicted_and_updated": np.maximum.accumulate(np.maximum(loss_p, loss_u)),
            "downdate": kalman_conditioning(s, r).loss_estimate}


def run_case(base_seed, stratum, index):
    getcontext().prec = m7.DIGITS
    logging.getLogger("lunar_od.filters").disabled = True
    clock = time.perf_counter()
    case, steps = m7b.case_inputs(base_seed, stratum, index)
    p0 = np.diag([case["sigma_r_m"] ** 2] * 3 + [case["sigma_v_mps"] ** 2] * 3)
    exact = m7.reference(steps, p0, case["q_m2_s3"])
    roots = [m7._decimal_cholesky(p) for p in exact]
    with np.errstate(all="ignore"):
        rows, complete = history(steps, p0, case["q_m2_s3"])
        if not rows:
            raise RuntimeError(f"the QR update failed at the first update of {stratum} case {index}.")
        error = [m7.relative_variance_error(row[1], e, root) for row, e, root in zip(rows, exact, roots)]
        missing = len(steps) - len(rows)  # updates after a failure count as a total loss
        error = np.maximum.accumulate(error + [math.inf] * missing)
        judged = {name: m7b.judge(error, np.pad(value, (0, missing), mode="edge"))
                  for name, value in estimates(rows, steps).items()}
    return case | {"complete": complete, "error": float(error[-1]), "estimates": judged,
                   "wall_s": time.perf_counter() - clock}


def _ids(records, name, key):
    return m7._ids([r for r in records if r["estimates"][name][key] is not None])


def score(records):
    out = {}
    for name in ESTIMATES:
        judged = [r["estimates"][name] for r in records]
        ratios = [r["error"] / r["estimates"][name]["estimate"] for r in records
                  if 1e-12 <= r["estimates"][name]["estimate"] <= 1e-2]
        out[name] = {"cases_missed": _ids(records, name, "first_missed_update"),
                     "cases_false": _ids(records, name, "first_false_update"),
                     "largest_error_not_flagged": max(j["largest_error_not_flagged"] for j in judged),
                     "smallest_error_flagged": min(j["smallest_error_flagged"] for j in judged),
                     "error_over_estimate_at_last_update": {
                         "cases": len(ratios), "min_median_max": [min(ratios), float(np.median(ratios)), max(ratios)],
                         "above_10": sum(v > 10.0 for v in ratios)}}
    strata = {s: [r for r in records if r["stratum"] == s] for s in m7b.STRATA}
    return {"cases": len(records), "estimates": out,
            "errors_at_last_update": {s: {"above_1e-3": sum(r["error"] > m7.D_MATTERS for r in rs),
                                          "below_1e-6": sum(r["error"] < m7.D_HARMLESS for r in rs)}
                                      for s, rs in strata.items()},
            "project_largest_error": max(r["error"] for r in strata["project"]),
            "failed_recursions": sum(not r["complete"] for r in records)}


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    source, start = source_revision(), time.perf_counter()
    keys = [(s, i) for s, n in m7b.STRATA.items() for i in range(n)]
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        records = list(pool.map(run_case, [BASE_SEED] * len(keys), *zip(*keys), chunksize=4))
    scores = score(records)
    raw = {"base_seed": BASE_SEED, "decimal_digits": m7.DIGITS, "workers": args.workers,
           "wall_s": time.perf_counter() - start, "cases": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"scores": scores, "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
