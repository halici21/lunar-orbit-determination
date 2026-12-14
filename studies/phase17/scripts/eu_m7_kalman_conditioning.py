"""EU M7 study: does the conditioning monitor flag every Kalman run whose covariance lost digits that matter?

Predeclaration: ``studies/phase17/configs/eu_m7_kalman_conditioning_predeclaration.json``. The gate seed runs only
when that file says ``APPROVED_BY_OWNER``. No measurement value and no LRO data is read: each case is a covariance
recursion with the transition matrices, partials and R of the EU M2 arc along its nominal trajectory.

Per case, against the same recursion in 100-digit decimal arithmetic: the Joseph EKF and the SR-UKF (production
update functions), and, for the hypotheses only, a square-root update by one QR factorisation (Arasaratnam & Haykin
2009, key ``arasaratnam2009``) and an information-form update. The error of a case is the largest relative variance
error over all directions and all updates. The verdict is a FAIL; the module now uses the corrected EKF estimate of
EU M7b, so ``ekf_estimate_m7`` keeps the one of this study.

Every finished case is written to ``studies/phase17/generated/eu_m7_kalman_conditioning/<commit>/`` (gitignored); a
restarted run at the same clean commit reuses those records.

Usage (repository root, package installed)::

    python studies/phase17/scripts/eu_m7_kalman_conditioning.py --smoke        # 16 cases of seed 7, no gate statistics
    python studies/phase17/scripts/eu_m7_kalman_conditioning.py --workers 8    # gate run
"""
from __future__ import annotations

import argparse
import json
import logging
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, getcontext
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from eu_m2_noise_mle import CKF3, MU_MOON, ROOT, TOL, _arc, _earth, _sun  # noqa: E402  (pins one BLAS thread)

import numpy as np  # noqa: E402

import lunar_od.ekf as ekf  # noqa: E402
from lunar_od.filters import (  # noqa: E402
    SquareRootUKFState, discretize_white_acceleration_process_noise, run_lunar_ukf, square_root_ukf_predict,
    square_root_ukf_update,
)
from lunar_od.kalman_conditioning import (  # noqa: E402
    DEGRADED_TOLERANCE, ekf_conditioning, kalman_conditioning, prediction_loss, ukf_conditioning, update_loss,
)
from lunar_od.run_provenance import package_versions, source_revision  # noqa: E402

PREDECLARATION = ROOT / "studies" / "phase17" / "configs" / "eu_m7_kalman_conditioning_predeclaration.json"
OUT = ROOT / "studies" / "phase17" / "results" / "eu_m7_kalman_conditioning.json"
CHECKPOINTS = ROOT / "studies" / "phase17" / "generated" / "eu_m7_kalman_conditioning"
BASE_SEED, SMOKE_SEED = 20261215, 7
STRATA = {"wide": 400, "project": 100}
DIGITS = 100
D_MATTERS, D_HARMLESS, MIN_CASES = 1e-3, 1e-6, 20
KINDS = ("position", "range_rate")


@lru_cache(maxsize=None)
def arc_model(kind):
    """``(Phi or None at an unchanged epoch, dt, H, R)`` of every update of the arc along the nominal trajectory."""
    x0, t, _, geo, obs = _arc(kind, duration_s=3601.0)
    captured, original = [], ekf.ekf_update

    def capture(x, p, z, z_pred, h, r, **kwargs):
        captured.append((np.array(h), np.array(r)))
        return original(x, p, z, z_pred, h, r, **kwargs)

    ekf.ekf_update = capture
    try:  # noise-free observations and a 10 m prior keep the linearisation on the nominal trajectory
        prior = np.diag([1e2] * 3 + [1e-4] * 3)
        run = ekf.run_lunar_ekf(t, obs, x0, prior, geo, MU_MOON, 0.0, 0.0, _earth, _sun, **TOL)
    finally:
        ekf.ekf_update = original
    dt = np.diff(run.t_update_s, prepend=run.t_update_s[0])
    return [(None if d == 0.0 else phi, d, h, r) for d, phi, (h, r) in zip(dt, run.transition_matrices, captured)]


def draw_parameters(rng, index, wide):
    top = 7.0 if wide else 4.30
    sigma_r = 10.0 ** rng.uniform(1.0, top)
    sigma_v = sigma_r * 10.0 ** rng.uniform(-3.5, -2.5)
    r_factor = 10.0 ** rng.uniform(-8.0, 2.0) if wide and index % 3 else 1.0
    q = 0.0 if index % 4 < 2 else 10.0 ** rng.uniform(-12.0, -6.0)
    return {"kind": KINDS[index % 2], "sigma_r_m": sigma_r, "sigma_v_mps": sigma_v, "r_factor": r_factor, "q_m2_s3": q}


def draw_case(base_seed, stratum, index):
    rng = np.random.default_rng([base_seed, list(STRATA).index(stratum), index])
    return {"stratum": stratum, "case": index} | draw_parameters(rng, index, stratum == "wide")


def _q(q, dt):
    return None if q == 0.0 or dt == 0.0 else discretize_white_acceleration_process_noise(q, dt)


# --- double recursions: each yields (P-, P+, S) per update ------------------------------------------------


def _ekf_prediction(p, phi, dt, q):
    return p if phi is None else ekf.ekf_predict(p, np.zeros(6), phi, _q(q, dt))[1]


def joseph(steps, p, q):
    for phi, dt, h, r in steps:
        predicted = _ekf_prediction(p, phi, dt, q)
        zero = np.zeros(len(r))
        _, p, diag = ekf.ekf_update(np.zeros(6), predicted, zero, zero, h, r)
        yield predicted, p, diag.innovation_covariance


def information(steps, p, q):
    for phi, dt, h, r in steps:
        predicted = _ekf_prediction(p, phi, dt, q)
        sigma = np.sqrt(np.diag(predicted))
        prior_root = np.linalg.inv(np.linalg.cholesky(predicted / np.outer(sigma, sigma)))
        rows = (h * sigma) / np.sqrt(np.diag(r))[:, None]
        root = np.linalg.inv(np.linalg.cholesky(prior_root.T @ prior_root + rows.T @ rows))
        p = (root.T @ root) * np.outer(sigma, sigma)
        yield predicted, p, None


def _sr_prediction(root, phi, dt, q):
    transition = (lambda x: x.copy()) if phi is None else (lambda x: phi @ x)
    return square_root_ukf_predict(SquareRootUKFState(np.zeros(6), root), transition, process_noise=_q(q, dt),
                                   config=CKF3)


def downdate(steps, p, q):
    root = np.linalg.cholesky(p)
    for phi, dt, h, r in steps:
        predicted, points, wm, wc = _sr_prediction(root, phi, dt, q)
        state, diag = square_root_ukf_update(predicted, points, wm, wc, np.zeros(len(r)), lambda x: h @ x, r,
                                             config=CKF3)
        root = state.sqrt_p
        yield predicted.p, state.p, diag.innovation_covariance


def qr_update(steps, p, q):
    """``[[R^1/2, Z], [0, X]] = L Q``: the lower right block of ``L`` is the updated square root."""
    root = np.linalg.cholesky(p)
    for phi, dt, h, r in steps:
        predicted, points, _, wc = _sr_prediction(root, phi, dt, q)
        m, x = len(r), (points - predicted.x).T * np.sqrt(wc)
        block = np.block([[np.linalg.cholesky(r), h @ x], [np.zeros((6, m)), x]])
        root = np.linalg.qr(block.T, mode="r").T[m:, m:m + 6]
        root = root * np.where(np.diag(root) < 0.0, -1.0, 1.0)
        yield predicted.p, root @ root.T, None


FORMS = {"ekf": joseph, "sr_ukf": downdate, "qr": qr_update, "information": information}


# --- reference recursion in decimal arithmetic ------------------------------------------------------------


def _dec(matrix):
    return [[Decimal(float(v)) for v in row] for row in np.asarray(matrix)]


def _mul(a, b):
    columns = list(zip(*b))
    return [[sum(x * y for x, y in zip(row, col)) for col in columns] for row in a]


def reference(steps, p, q):
    """Exact-input covariance after every update; R is diagonal, so its components are applied one by one."""
    p, out, n = _dec(p), [], range(6)
    for phi, dt, h, r in steps:
        if np.count_nonzero(r - np.diag(np.diag(r))):
            raise ValueError("the reference recursion needs a diagonal R.")
        if phi is not None:
            f, noise = _dec(phi), _q(q, dt)
            p = _mul(_mul(f, p), list(zip(*f)))
            if noise is not None:
                p = [[a + b for a, b in zip(x, y)] for x, y in zip(p, _dec(noise))]
        for row, variance in zip(_dec(h), np.diag(r)):
            ph = [sum(a * b for a, b in zip(line, row)) for line in p]
            s = sum(a * b for a, b in zip(row, ph)) + Decimal(float(variance))
            p = [[p[i][j] - ph[i] * ph[j] / s for j in n] for i in n]
        out.append(p)
    return out


def _decimal_cholesky(a):
    root = [[Decimal(0)] * 6 for _ in range(6)]
    for i in range(6):
        for j in range(i + 1):
            v = a[i][j] - sum(root[i][k] * root[j][k] for k in range(j))
            root[i][j] = v.sqrt() if i == j else v / root[j][j]
    return root


def _forward_solve(root, b):
    """``root^-1 b``; returned transposed, so that two calls give ``root^-1 B root^-T`` of a symmetric B."""
    out = []
    for column in zip(*b):
        x = []
        for i in range(6):
            x.append((column[i] - sum(root[i][k] * x[k] for k in range(i))) / root[i][i])
        out.append(x)
    return out


def relative_variance_error(p, exact, root):
    """Largest |relative variance error| of the double matrix ``p`` over all directions."""
    if not np.all(np.isfinite(p)):
        return math.inf
    difference = [[Decimal(float(p[i, j])) - exact[i][j] for j in range(6)] for i in range(6)]
    whitened = np.array([[float(v) for v in row] for row in _forward_solve(root, _forward_solve(root, difference))])
    return float(np.max(np.abs(np.linalg.eigvalsh(0.5 * (whitened + whitened.T)))))


# --- one case ---------------------------------------------------------------------------------------------


def _history(form, steps, p0, q):
    """The history up to the first failure or non-finite matrix, and whether the recursion reached the end."""
    rows = []
    try:
        for row in FORMS[form](steps, p0, q):
            if not all(np.all(np.isfinite(m)) for m in row if m is not None):
                return rows, False
            rows.append(row)
    except np.linalg.LinAlgError:
        return rows, False
    return rows, True


def ekf_estimate_m7(predicted, s, r):
    """The EKF loss estimate of EU M7: ``P-`` only, infinite from the first update with ``eps rho >= 1``."""
    return np.maximum.accumulate(np.where(update_loss(s, r) >= 1.0, np.inf, prediction_loss(predicted)))


def run_case(base_seed, stratum, index):
    getcontext().prec = DIGITS
    clock = time.perf_counter()
    case = draw_case(base_seed, stratum, index)
    steps = [(phi, dt, h, r * case["r_factor"]) for phi, dt, h, r in arc_model(case["kind"])]
    p0 = np.diag([case["sigma_r_m"] ** 2] * 3 + [case["sigma_v_mps"] ** 2] * 3)
    exact = reference(steps, p0, case["q_m2_s3"])
    roots = [_decimal_cholesky(p) for p in exact]
    refactored = []
    handler = logging.Handler()
    handler.emit = lambda record: refactored.append(record.levelno)
    logger = logging.getLogger("lunar_od.filters")
    logger.addHandler(handler)
    logger.propagate = False
    forms = {}
    with np.errstate(all="ignore"):
        for form in FORMS:
            refactored.clear()
            rows, complete = _history(form, steps, p0, case["q_m2_s3"])
            errors = [relative_variance_error(row[1], e, root) for row, e, root in zip(rows, exact, roots)]
            out = {"complete": complete, "error": max(errors, default=math.inf) if complete else math.inf,
                   "error_last": errors[-1] if complete else math.inf, "refactored_updates": len(refactored)}
            if form in ("ekf", "sr_ukf") and rows:
                s, r = [row[2] for row in rows], [step[3] for step in steps[:len(rows)]]
                estimate = (ekf_estimate_m7([row[0] for row in rows], s, r) if form == "ekf"
                            else kalman_conditioning(s, r).loss_estimate)
                out |= {"estimate": float(estimate[-1]), "flagged": bool(estimate[-1] > DEGRADED_TOLERANCE)}
            forms[form] = out
    logger.removeHandler(handler)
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


def _ids(records):
    return [f"{r['stratum']}_{r['case']:03d}" for r in records]


def _ratio(records, form):
    values = [r["forms"][form]["error"] / r["forms"][form]["estimate"] for r in records
              if 1e-12 <= r["forms"][form]["estimate"] <= 1e-2]
    return {"cases": len(values), "min_median_max": [min(values), float(np.median(values)), max(values)]}


def _by_prior(records):
    """Largest error of each form with R factor 1, by decade of the prior position sigma (report-only)."""
    table = {}
    for r in records:
        if r["r_factor"] == 1.0:
            row = table.setdefault(f"{r['kind']} 1e{math.floor(math.log10(r['sigma_r_m']))} m", {"cases": 0})
            row["cases"] += 1
            for form, value in r["forms"].items():
                row[form] = max(row.get(form, 0.0), value["error"])
    return dict(sorted(table.items()))


def score(records):
    """Gates, validity condition and hypotheses exactly as predeclared."""
    wide, project = ([r for r in records if r["stratum"] == s] for s in STRATA)
    g1, g2, g3, validity, unflagged = {}, {}, {}, {}, {}
    for form in ("ekf", "sr_ukf"):
        of = lambda r, f=form: r["forms"][f]  # noqa: E731
        g1[form] = {"cases": sum(of(r)["error"] > D_MATTERS for r in records),
                    "missed": _ids([r for r in records if of(r)["error"] > D_MATTERS and not of(r)["flagged"]])}
        g2[form] = {"cases": sum(of(r)["error"] < D_HARMLESS for r in records),
                    "flagged": _ids([r for r in records if of(r)["error"] < D_HARMLESS and of(r)["flagged"]])}
        g3[form] = {"cases": len(project), "largest_error": max(of(r)["error"] for r in project),
                    "flagged": _ids([r for r in project if of(r)["flagged"]])}
        validity[form] = {"wide_above_1e-3": sum(of(r)["error"] > D_MATTERS for r in wide),
                          "wide_below_1e-6": sum(of(r)["error"] < D_HARMLESS for r in wide)}
        unflagged[form] = max(of(r)["error"] for r in records if not of(r)["flagged"])
    gates = {"G1": {**g1, "pass": all(not v["missed"] for v in g1.values())},
             "G2": {**g2, "pass": all(not v["flagged"] for v in g2.values())},
             "G3": {**g3, "pass": all(v["largest_error"] < D_MATTERS and not v["flagged"] for v in g3.values())}}
    valid = len(records) == sum(STRATA.values()) and all(n >= MIN_CASES for v in validity.values() for n in v.values())
    qr = [r["forms"]["qr"]["error"] / r["forms"]["sr_ukf"]["error"] for r in records
          if D_HARMLESS < r["forms"]["sr_ukf"]["error"] < 1.0]
    both = [r["forms"] for r in records if all(math.isfinite(r["forms"][f]["error"]) for f in ("ekf", "information"))]
    medians = {f: float(np.median([b[f]["error"] for b in both])) for f in ("ekf", "information")}
    return {
        "gates": gates, "validity": {**validity, "holds": valid},
        "verdict": "PASS" if valid and all(g["pass"] for g in gates.values()) else "FAIL",
        "hypotheses": {
            "H1": {"cases": len(qr), "largest_ratio": max(qr), "median_ratio": float(np.median(qr)),
                   "supported": max(qr) <= 0.01},
            "H2": {"cases": len(both), "median_error": medians, "supported": medians["information"] >= medians["ekf"]}},
        "largest_error_not_flagged": unflagged,
        "error_over_estimate": {f: _ratio(records, f) for f in ("ekf", "sr_ukf")},
        "failed_recursions": {f: sum(not r["forms"][f]["complete"] for r in records) for f in FORMS},
        "cases_with_refactored_sr_ukf_updates": sum(r["forms"]["sr_ukf"]["refactored_updates"] > 0 for r in records),
        "largest_error_by_prior_r_factor_1": _by_prior(records)}


def nonlinear_example():
    """Report-only: the monitor on real filter runs (EU M2 arc, trial 0 of the seen EU M2 seed, as EU M6 --smoke)."""
    from eu_m6_sigma_point_smoother import CELLS, Q_TRUE, SEEN_SEED, _setup
    out = {}
    for cell in CELLS:
        _, args = _setup(SEEN_SEED, cell, 0)
        options = {"process_noise": Q_TRUE, "process_noise_model": "continuous_white_acceleration", **TOL}
        reports = {"ekf": ekf_conditioning(ekf.run_lunar_ekf(*args, **options), args[1], args[4]),
                   "sr_ukf": ukf_conditioning(run_lunar_ukf(*args, config=CKF3, **options), args[1], args[4])}
        out[cell] = {name: {"estimate": float(r.loss_estimate[-1]), "degraded_steps": len(r.degraded_steps)}
                     for name, r in reports.items()}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--smoke", action="store_true", help="16 wide cases of seed 7; no gate statistics")
    parser.add_argument("--workers", type=int, default=1, help="worker processes of the gate run")
    args = parser.parse_args()
    if args.smoke:
        for i in range(16):
            r = run_case(SMOKE_SEED, "wide", i)
            print(r["kind"], f"{r['sigma_r_m']:.1e} {r['r_factor']:.1e} {r['q_m2_s3']:.1e}",
                  {k: f"{v['error']:.1e}" + (f" est {v['estimate']:.1e}" if "estimate" in v else "")
                   for k, v in r["forms"].items()}, flush=True)
        print(json.dumps(nonlinear_example()))
        return
    decl = json.loads(PREDECLARATION.read_text(encoding="utf-8"))
    if decl["status"] != "APPROVED_BY_OWNER":
        raise SystemExit(f"predeclaration status is {decl['status']!r}; the gate seed runs only after owner approval")
    source = source_revision()
    if source["git_commit"] is None or source["git_dirty"]:
        raise SystemExit("the gate run needs a clean commit: the case records are keyed by it")
    start = time.perf_counter()
    records = run_all(args.workers, CHECKPOINTS / source["git_commit"])
    scores = score(records) | {"nonlinear_example": nonlinear_example()}
    raw = {"base_seed": BASE_SEED, "tolerance": DEGRADED_TOLERANCE, "decimal_digits": DIGITS, "workers": args.workers,
           "wall_s": time.perf_counter() - start, "cases": records, "source": source,
           "source_at_end": source_revision(), "packages": package_versions()}
    OUT.write_text(json.dumps({"predeclaration": PREDECLARATION.relative_to(ROOT).as_posix(), "scores": scores,
                               "raw": raw}, indent=1), encoding="utf-8")
    print(json.dumps(scores, indent=1))


if __name__ == "__main__":
    main()
