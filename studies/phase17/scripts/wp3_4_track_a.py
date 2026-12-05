"""F3 WP3.4 track A: our dynamics fitted to LOLA positions over F2r's span F (the E2 frame), scored over P.

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json.

  --repro                    G_REPRO_A (F2p vector -> G_T(E0), E2 solution -> G_T(E2)) with WP34_VARIANT=base;
                             with WP34_VARIANT=tide: G_TIDE_SIZE (tide-on minus tide-off from F2p's vector)
  --fit H [--workers N]      H = tide (run with WP34_VARIANT=tide), cnsn (free C_N/S_N) or n600 (GL1800F N=600)

The fit is F2r's ``main_e2`` recipe (studies/phase17/scripts/phase_f2r_postfit_growth.py) with three predeclared
changes: start at E2's solution, the hypothesis' dynamics or priors, and a 24 h wall budget for n600. Units SI.
"""
from __future__ import annotations

import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

import wp3_4_common as W
from wp3_4_common import M, R

MAX_FIT_ITER = 10
WALL_BUDGET_S = {"n600": 24 * 3600.0}
CN_SN_FREE_SIGMA = 1e-6          # m/s^2 (predeclared H5)
REPRO_TOL_M = 0.01               # G_REPRO_A
C7_GLIN_NONLINEAR_MAX_M = 47.58604381024342   # phase_c7i_tide_refit_gates.json G_LIN nonlinear_max_m
DAY262_UTC = ("2009-09-19T00:00:00", "2009-09-20T00:00:00")


def _worker_init(nmax, t_end, tol, numerics, edits):
    import warnings
    warnings.simplefilter("ignore")
    M.set_tolerance(*tol)
    M._worker_init(nmax, True, M.F2J_FIT_DAYS, len(M.EMP_NAMES), M.GRID_S, numerics, edits)
    R.apply_variant(M._WORKER["pb"], "base", t_end)


def problem(nmax=300, workers=0):
    """F2r's E2 problem (F2p's fit days, F2o edits, rtol/atol 1e-12/1e-13) with the field truncated at nmax."""
    import warnings
    warnings.simplefilter("ignore")
    M.set_tolerance(*M.F2K_TOL)
    M.set_doppler_edits(M.f2o_edits())
    pb = M.Problem(nmax, doppler=True, days=M.F2J_FIT_DAYS, n_emp=len(M.EMP_NAMES))
    spans = R.intervals(pb)
    R.apply_variant(pb, "base", spans["P"][1])
    if workers > 1:
        pb.pool = ProcessPoolExecutor(workers, initializer=_worker_init,
                                      initargs=(nmax, spans["P"][1], M.F2K_TOL, pb.numerics,
                                                sorted(M.DOPPLER_EDITS)))
    return pb, spans


def day262_span(et0: float) -> tuple[float, float]:
    import spiceypy as spice
    return tuple(float(spice.str2et(u)) - et0 for u in DAY262_UTC)


def score(pb, spans, pv, extra=()) -> dict:
    """F2r metrics plus fit-arc R/T/N RMS over F and over day 262 inside F."""
    t, est = R.propagate_and_score(pb, spans, pv, extra=extra)
    ref = R.lola(pb.setup.et0, t)
    out = R.metrics(t, est, ref, spans, pb.setup.et0)
    a, b = day262_span(pb.setup.et0)
    out["fit_rms_rtn_F_m"] = W.rtn_rms(t, est, ref, *spans["F"])
    out["fit_rms_rtn_day262_m"] = W.rtn_rms(t, est, ref, max(a, spans["F"][0]), min(b, spans["F"][1]))
    return out


def pvec(x0, k, emp) -> np.ndarray:
    p = R.f2p_vector()
    return np.concatenate([x0, [k], p[7:11], emp])


def main_repro() -> None:
    t0 = time.time()
    pb, spans = problem()
    parts = W.f2r_parts()
    if W.VARIANT == "base":
        mids = [m for d in spans["mids"].values() for _, m in d]
        e0 = score(pb, spans, R.f2p_vector(), extra=mids)
        e2 = score(pb, spans, pvec(*W.e2_solution()))
        want0, want2 = parts["E0"]["metrics"]["G"]["T"], parts["E2"]["metrics"]["G"]["T"]
        out = dict(G_REPRO_A=dict(G_T_E0=e0["G"]["T"], G_T_E0_f2r=want0, G_T_E2=e2["G"]["T"], G_T_E2_f2r=want2,
                                  PASS=bool(abs(e0["G"]["T"] - want0) <= REPRO_TOL_M
                                            and abs(e2["G"]["T"] - want2) <= REPRO_TOL_M)),
                   E0=e0, E2=e2, elapsed_s=time.time() - t0)
        W.write_part("A_repro", out)
        print(json.dumps(out["G_REPRO_A"], indent=1))
        return
    grid = np.arange(pb.t_epoch, spans["P"][1], R.DT_S)
    p = R.f2p_vector()
    on = pb.propagate_p(p, t_eval=grid)
    off = W._ORIGINAL_PROPAGATE(pb, grid, p[:6], p[6], p[11:15])
    dmax = float(np.max(np.linalg.norm(on[:, :3] - off[:, :3], axis=1)))
    out = dict(G_TIDE_SIZE=dict(max_m=dmax, c7_nonlinear_max_m=C7_GLIN_NONLINEAR_MAX_M,
                                relative=dmax / C7_GLIN_NONLINEAR_MAX_M - 1.0,
                                PASS=bool(abs(dmax / C7_GLIN_NONLINEAR_MAX_M - 1.0) <= 0.05)),
               span_s=[float(grid[0]), float(grid[-1])], elapsed_s=time.time() - t0)
    W.write_part("A_tide_size", out)
    print(json.dumps(out, indent=1))


def _priors(hyp: str) -> list:
    """(q index, mean, sigma) on K (q 6) and the empirical terms (q 7..10): F2H's, H5 frees C_N / S_N."""
    pri = []
    for j, (m, s) in sorted(M.F2H_PRIORS.items()):
        if j == 6 or j >= 11:
            q = 6 if j == 6 else j - 4
            if hyp == "cnsn" and q in (9, 10):
                s = CN_SN_FREE_SIGMA
            pri.append((q, m, s))
    return pri


def _res_jac(pb, sel, ref, pri, qq, partials=True):
    if partials:
        h = pb.fd_history(qq[:6], qq[6], qq[7:])
    else:
        h = pb.propagate(qq[:6], qq[6], sensitivity=False, emp=qq[7:])
    r = (h[sel, :3] - ref).ravel() / R.SIGMA_POS_M
    rp = np.array([(qq[j] - m) / s for j, m, s in pri]) * R.SIGMA_POS_M
    if not partials:
        return np.concatenate([r, rp]), None
    n = sel.size
    J = np.zeros((n, 3, 11))
    for j in range(6):
        J[:, :, j] = h[sel, 6 + 6 * j:6 + 6 * j + 3]
    J[:, :, 6] = h[sel, 42:45]
    for k in range(4):
        J[:, :, 7 + k] = h[sel, 48 + 6 * k:48 + 6 * k + 3]
    Jp = np.zeros((len(pri), 11))
    for row, (j, _, s) in enumerate(pri):
        Jp[row, j] = R.SIGMA_POS_M / s
    return np.concatenate([r, rp]), np.vstack([J.reshape(-1, 11) / R.SIGMA_POS_M, Jp])


def _checkpoint_path(hyp: str):
    from lunar_od.project_paths import project_root
    path = project_root() / "lro_data" / "wp3_4_cache"
    path.mkdir(parents=True, exist_ok=True)
    return path / f"A_{hyp}_checkpoint.json"


def _lm(pb, sel, ref, pri, q, budget_s, t0, hyp):
    """F2r main_e2's Levenberg-Marquardt loop, unchanged apart from the wall budget and a resumable checkpoint.

    After each accepted step the iterate, the damping and the log are written (outside git); a restarted run
    continues from there, so a lost process repeats at most one iteration. The arithmetic is unchanged."""
    scale = np.array([1e3] * 3 + [1.0] * 3 + [1e-3] + [M.EMP_SCALE] * 4)
    lam, log, status, it0, wall0 = 1e-3, [], "MaxIter", 1, 0.0
    ck = _checkpoint_path(hyp)
    if ck.exists():
        c = json.loads(ck.read_text(encoding="utf-8"))
        q, lam, log, it0, wall0 = np.array(c["q"]), c["lam"], c["log"], c["next_iteration"], c["wall_s"]
        print("resumed", ck, "at iteration", it0, flush=True)
    t0 -= wall0                      # the wall budget counts the earlier runs' time too
    r, J = _res_jac(pb, sel, ref, pri, q)
    cost = float(r @ r)
    for it in range(it0, MAX_FIT_ITER + 1):
        Js = J * scale
        A, g = Js.T @ Js, Js.T @ r
        dec = float(g @ np.linalg.solve(A, g))
        log.append(dict(iteration=it, cost=cost, rms_pos_m=float(np.sqrt(np.mean(r[:sel.size * 3] ** 2))),
                        gn_decrement=dec, K=float(q[6]), C_N=float(q[9]), S_N=float(q[10]),
                        elapsed_s=time.time() - t0))
        print(json.dumps(log[-1]), flush=True)
        if dec < R.GN_REL * cost:
            return q, "STATIONARY", log
        if time.time() - t0 > budget_s:
            return q, "WallBudget", log
        while True:
            qt = q - np.linalg.solve(A + lam * np.diag(np.diag(A)), g) * scale
            qt[6] = max(qt[6], 0.0)
            rt, _ = _res_jac(pb, sel, ref, pri, qt, partials=False)
            ct = float(rt @ rt)
            if ct < cost:
                q, lam = qt, max(lam / 10.0, 1e-9)
                break
            lam *= 10.0
            if lam > 1e10:
                return q, "DampingLimit", log
        ck.write_text(json.dumps(dict(q=q.tolist(), lam=lam, log=log, next_iteration=it + 1,
                                      wall_s=time.time() - t0)), encoding="utf-8")
        r, J = _res_jac(pb, sel, ref, pri, q)
        cost = float(r @ r)
    return q, status, log


def main_fit(hyp: str, workers: int) -> None:
    if (hyp == "tide") != (W.VARIANT == "tide"):
        raise ValueError("run --fit tide with WP34_VARIANT=tide, and the others with WP34_VARIANT=base")
    t0 = time.time()
    nmax = 600 if hyp == "n600" else 300
    pb, spans = problem(nmax, workers)
    sel = np.flatnonzero((pb.grid >= spans["F"][0]) & (pb.grid <= spans["F"][1]))[::int(R.DT_S / M.GRID_S)]
    ref = R.lola(pb.setup.et0, pb.grid[sel])[:, :3]
    x0, k, emp = W.e2_solution()
    q0 = np.concatenate([x0, [k], emp])
    q, status, log = _lm(pb, sel, ref, _priors(hyp), q0, WALL_BUDGET_S.get(hyp, np.inf), t0, hyp)
    pb.close_pool()
    out = dict(hypothesis=hyp, variant=W.VARIANT, nmax=nmax, status=status, iterations=log, x0=q[:6].tolist(),
               k_srp=float(q[6]), empirical_mps2=dict(zip(M.EMP_NAMES, q[7:].tolist())), n_samples=int(sel.size),
               priors=[list(x) for x in _priors(hyp)], metrics=score(pb, spans, pvec(q[:6], q[6], q[7:])),
               elapsed_s=time.time() - t0)
    W.write_part(f"A_{hyp}", out)
    print(json.dumps({x: out["metrics"][x] for x in ("G", "fit_rms_rtn_F_m", "fit_rms_rtn_day262_m")}))


if __name__ == "__main__":
    if "--repro" in sys.argv:
        main_repro()
    elif "--fit" in sys.argv:
        main_fit(sys.argv[sys.argv.index("--fit") + 1],
                 int(sys.argv[sys.argv.index("--workers") + 1]) if "--workers" in sys.argv else 6)
