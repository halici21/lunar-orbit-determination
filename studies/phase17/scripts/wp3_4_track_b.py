"""F3 WP3.4 track B: F2p's tracking problem linearised about F2p (F3's cache), one change per hypothesis.

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json.

  --g0                       G_REF_B: F3's own g0 check on its existing reference cache (amendment log 2026-12-04)
  --columns                  forced columns (tide, N=600 minus N=300) and the time-tag column (G_TT_COL)
  --solve                    linear solves of B-E0, H2, H3, H5, H6, H7, H67 and their linear G_T
  --score H                  nonlinear propagation of F2p + dp for one hypothesis (H3 with WP34_VARIANT=tide)

Linear algebra: C6/C7's prior-weighted, column-scaled least squares (phase_c6_lunar_radiation_survey.solve).
Forced columns: C6's direct variational integration (phase_c6_forced_columns.py). Units SI.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np

import wp3_4_common as W
from wp3_4_common import M, R
import phase_f3_lro_dmc_smoother as D  # noqa: E402
import phase_c6_forced_columns as FC  # noqa: E402
import phase_c6_lunar_radiation_survey as S6  # noqa: E402
import phase_c7_dynamics_candidates as T  # noqa: E402

TT_STEP_S = 1e-3                 # time-tag central-difference step (predeclared)
TT_PRIOR_S = 1.0                 # H6 prior sigma
TT_SCALE_S = 1e-3                # column scale for the solve
BIAS_FREE = (0.0, 1000.0)        # H7 range-bias prior (m)
CN_SN_FREE_SIGMA = 1e-6          # H5 (m/s^2)
HYPS = ("E0", "H2", "H3", "H5", "H6", "H7", "H67")


def _cols_path():
    """Column cache outside git (<workspace>/lro_data/wp3_4_cache/B_columns.npz, 1.8 MB)."""
    from lunar_od.project_paths import project_root
    path = project_root() / "lro_data" / "wp3_4_cache"
    path.mkdir(parents=True, exist_ok=True)
    return path / "B_columns.npz"


def main_g0() -> None:
    import hashlib
    path = D.cache_path()
    out = dict(D.g0(_cache()), cache=str(path), sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    W.write_part("B_reference_g0", out)
    print(json.dumps({k: out[k] for k in ("PASS", "checks", "sha256")}, indent=1))


def _cache():
    from lunar_od.project_paths import project_root
    M.F.load_kernels(project_root() / "lro_data", "DE440")
    return D.load()


def _sub_states(z):
    from scipy.interpolate import CubicHermiteSpline
    grid, states = z["grid"], z["hist"][:, :6]
    sub, r_sub = FC.sub_nodes(grid, states)
    v_sub = CubicHermiteSpline(grid, states[:, :3], states[:, 3:6], axis=0).derivative()(sub)
    return sub, r_sub, v_sub


def tide_forcing(z, sub, r_sub) -> np.ndarray:
    """C7's tide forcing at the sub-step nodes (k2, k3; Earth and Sun; GL1800F label Love numbers)."""
    import spiceypy as spice
    import phase_c7_dynamics_candidates_survey as S7
    et0 = float(spice.str2et(S6.F3_ET0_UTC))
    grid = z["grid"]
    out = np.zeros_like(r_sub)
    for b, c in (("EARTH", "399"), ("SUN", "10")):
        gm = float(spice.bodvrd(c, "GM", 1)[1][0]) * 1e9
        tab = S7.body_positions(b, et0 + grid)
        pos = np.array([np.interp(sub, grid, tab[:, i]) for i in range(3)]).T
        for n, k in ((2, T.K2_GL1800F), (3, T.K3_GL1800F)):
            out += T.tide_acceleration(r_sub, pos, gm, n, k)
    return out


def field_difference_forcing(sub, r_sub, v_sub) -> np.ndarray:
    """a(GL1800F N=600) - a(GL1800F N=300) at the sub-step nodes, both from production's RHS builder."""
    from lunar_od import dynamics as dyn
    pb = M.Problem(300, doppler=True, days=D.DAYS, n_emp=0)       # Doppler span: the cache's ephemeris span
    pb600 = M.Problem(600, doppler=True, days=D.DAYS, n_emp=0)
    rhs = []
    for q in (pb, pb600):
        f, _ = dyn._build_state_rhs(sub, q.mu_m, q.mu_e, q.mu_s, q.eph.earth_position, q.eph.sun_position, 0.0,
                                    0.0, "indirect", q.model, None, q.setup.et0, None,
                                    *dyn.lunar_j2_orientation(0.0))
        rhs.append(f)
    y = np.hstack([r_sub, v_sub])
    return np.array([np.asarray(rhs[1](t, s), float)[3:6] - np.asarray(rhs[0](t, s), float)[3:6]
                     for t, s in zip(sub, y)])


def time_tag_column(z) -> tuple[np.ndarray, dict]:
    """d(residual)/d(delta) for a common time-tag bias on every range and Doppler row, central difference."""
    import warnings
    warnings.simplefilter("ignore")
    M.set_tolerance(*M.F2K_TOL)
    d, _ = D.f2p()
    M.set_doppler_edits(d["doppler_edits"])
    pb = M.Problem(300, doppler=True, days=D.DAYS, n_emp=len(M.EMP_NAMES))
    assert np.array_equal(pb.grid, z["grid"]), "Problem grid differs from F3's cache"
    t3, tm = pb.setup.t3.copy(), np.array([x["tm"] for x in pb.dop])
    comp = {}
    for k, dt in (("m", -TT_STEP_S), ("0", 0.0), ("p", TT_STEP_S)):
        pb.setup.t3 = t3 + dt
        for x, t in zip(pb.dop, tm):
            x["tm"] = t + dt
        cr, _ = pb.computed(z["hist"], partials=False)
        cd, _ = pb.computed_doppler(z["hist"], partials=False)
        comp[k] = np.concatenate([cr, cd * (M.SIGMA_M / M.SIGMA_DOP)])
    central = -(comp["p"] - comp["m"]) / (2 * TT_STEP_S)
    fwd, bwd = -(comp["p"] - comp["0"]) / TT_STEP_S, -(comp["0"] - comp["m"]) / TT_STEP_S
    rel = float(np.sqrt(np.mean((fwd - bwd) ** 2)) / np.sqrt(np.mean(central ** 2)))
    return central, dict(rms_fwd_minus_bwd_over_rms_central=rel, PASS=bool(rel <= 0.01), n_rows=int(central.size))


def main_columns() -> None:
    from lunar_od.project_paths import project_root
    t0 = time.time()
    z = _cache()
    f = D.prepare(z)
    sub, r_sub, v_sub = _sub_states(z)
    forcing = np.stack([tide_forcing(z, sub, r_sub), field_difference_forcing(sub, r_sub, v_sub)], axis=2)
    g_nodes = np.load(project_root() / "lro_data" / "f3_cache" / "c6_gradients.npy")
    xcols = FC.forced_columns(z["grid"], z["hist"][:, :6], forcing, None, g_nodes=g_nodes)
    hcols = {}
    for j, name in enumerate(("H3", "H2")):
        _, s_r = D.C.Reference(z["grid"], f["ref"].phi, xcols[:, :, j:j + 1]).at(z["t_row"])
        hcols[name] = np.einsum("ni,ni->n", f["hx"], s_r[:, :, 0])
    tt, g_tt = time_tag_column(z)
    np.savez_compressed(_cols_path(), x_tide=xcols[:, :, 0], x_n600=xcols[:, :, 1], h_tide=hcols["H3"],
                        h_n600=hcols["H2"], h_tt=tt)
    info = dict(G_TT_COL=g_tt, tide_column_max_position_m=float(np.max(np.linalg.norm(xcols[:, :3, 0], axis=1))),
                n600_column_max_position_m=float(np.max(np.linalg.norm(xcols[:, :3, 1], axis=1))),
                forcing_rms_mps2=dict(tide=float(np.sqrt(np.mean(np.sum(forcing[:, :, 0] ** 2, axis=1)))),
                                      n600=float(np.sqrt(np.mean(np.sum(forcing[:, :, 1] ** 2, axis=1))))),
                elapsed_s=time.time() - t0)
    W.write_part("B_columns", info)
    print(json.dumps(info, indent=1))


def solve(h, r, pm, pc, scales):
    """C6/C7's prior-weighted, column-scaled linear least squares with explicit column scales."""
    hs = h * scales
    info = np.linalg.inv(pc) * np.outer(scales, scales)
    a = hs.T @ hs + info
    cov = np.linalg.inv(a)
    return scales * (cov @ (hs.T @ r + info @ (pm / scales))), cov * np.outer(scales, scales)


def setup(hyp, f, z, cols):
    """(h, r, pm, pc, scales, forced position column on the grid or None) for one hypothesis."""
    h, r, pm, pc = f["h"].copy(), f["r"].copy(), f["pm"].copy(), f["pc"].copy()
    scales = S6.SCALES.copy()
    p = z["p"]
    x_col = None
    if hyp == "H3":
        r, x_col = r - cols["h_tide"], cols["x_tide"]
    if hyp == "H2":
        r, x_col = r - cols["h_n600"], cols["x_n600"]
    if hyp == "H5":
        pc[13, 13] = pc[14, 14] = CN_SN_FREE_SIGMA ** 2
    if hyp in ("H7", "H67"):
        for j in (7, 8, 9):
            pm[j], pc[j, j] = BIAS_FREE[0] - p[j], BIAS_FREE[1] ** 2
    if hyp in ("H6", "H67"):
        h = np.hstack([h, cols["h_tt"][:, None]])
        pm = np.append(pm, 0.0)
        pc = np.pad(pc, ((0, 1), (0, 1)))
        pc[-1, -1] = TT_PRIOR_S ** 2
        scales = np.append(scales, TT_SCALE_S)
    return h, r, pm, pc, scales, x_col


def _stats(post, f):
    st = D._resid_stats(post, f["kind"], f["is263"])
    return dict(chi2_263=float(np.sum(post[f["is263"]] ** 2)), chi2_fit=float(np.sum(post[~f["is263"]] ** 2)),
                residuals=st)


def linear_score(z, f, x, x_col, pb, spans, t, x_f2p):
    """F2r metrics of x_ref + Phi dx0 + S dpar (+ forced column) on the scoring grid t."""
    phi, s = f["ref"].at(t)
    est = x_f2p + np.einsum("nij,j->ni", phi, x[:6]) + np.einsum("nij,j->ni", s, x[6:15])
    if x_col is not None:
        est = est + np.array([np.interp(t, z["grid"], x_col[:, i]) for i in range(6)]).T
    return R.metrics(t, est, R.lola(pb.setup.et0, t), spans, pb.setup.et0)


def scoring_problem():
    import warnings
    warnings.simplefilter("ignore")
    M.set_tolerance(*M.F2K_TOL)
    M.set_doppler_edits(M.f2o_edits())
    pb = M.Problem(300, doppler=True, days=M.F2J_FIT_DAYS, n_emp=len(M.EMP_NAMES))
    spans = R.intervals(pb)
    R.apply_variant(pb, "base", spans["P"][1])
    return pb, spans


def main_solve() -> None:
    t0 = time.time()
    z = _cache()
    f = D.prepare(z)
    cols = dict(np.load(_cols_path()))
    pb, spans = scoring_problem()
    assert abs(pb.t_epoch - float(z["t_epoch"])) < 1e-6, "scoring epoch differs from F3's cache"
    t = np.arange(spans["F"][0], spans["P"][1], R.DT_S)
    x_f2p = pb.propagate_p(z["p"], t_eval=np.concatenate([[pb.t_epoch], t]))[1:]
    sel = ~f["is263"]
    out = dict(f2p_linear=R.metrics(t, x_f2p, R.lola(pb.setup.et0, t), spans, pb.setup.et0)["G"])
    for hyp in HYPS:
        h, r, pm, pc, sc, x_col = setup(hyp, f, z, cols)
        x, cov = solve(h[sel], r[sel], pm, pc, sc)
        m = linear_score(z, f, x, x_col, pb, spans, t, x_f2p)
        sig = np.sqrt(np.diag(cov))
        p = z["p"]
        out[hyp] = dict(dp=x.tolist(), sigma=sig.tolist(), k_srp=float(p[6] + x[6]),
                        biases_m=(p[7:10] + x[7:10]).tolist(), doppler_bias_mps=float(p[10] + x[10]),
                        empirical_mps2=(p[11:15] + x[11:15]).tolist(),
                        time_tag_s=float(x[15]) if x.size == 16 else None,
                        time_tag_sigma_s=float(sig[15]) if x.size == 16 else None,
                        linear_metrics={k: v for k, v in m.items() if k != "series_T_P"},
                        **_stats(r - h @ x, f))
        print(hyp, json.dumps(dict(G_T_lin=m["G"]["T"], K=out[hyp]["k_srp"], tt=out[hyp]["time_tag_s"],
                                   biases=out[hyp]["biases_m"], chi2_263=out[hyp]["chi2_263"])), flush=True)
    out["elapsed_s"] = time.time() - t0
    W.write_part("B_solve", out)


def main_score(hyp: str) -> None:
    """One nonlinear propagation of p + dp with the hypothesis' dynamics (tide: WP34_VARIANT=tide; H2: N=600)."""
    if (hyp == "H3") != (W.VARIANT == "tide"):
        raise ValueError("score H3 with WP34_VARIANT=tide and the others with WP34_VARIANT=base")
    t0 = time.time()
    sol = W.read_part("B_solve")[hyp]
    p = R.f2p_vector() + np.asarray(sol["dp"][:15])
    if hyp == "H2":
        import warnings
        warnings.simplefilter("ignore")
        M.set_tolerance(*M.F2K_TOL)
        M.set_doppler_edits(M.f2o_edits())
        pb = M.Problem(600, doppler=True, days=M.F2J_FIT_DAYS, n_emp=len(M.EMP_NAMES))
        spans = R.intervals(pb)
        R.apply_variant(pb, "base", spans["P"][1])
    else:
        pb, spans = scoring_problem()
    mids = [m for d in spans["mids"].values() for _, m in d]
    t, est = R.propagate_and_score(pb, spans, p, extra=mids)
    ref = R.lola(pb.setup.et0, t)
    grid_only = np.isin(t, np.arange(spans["F"][0], spans["P"][1], R.DT_S))
    out = dict(hypothesis=hyp, variant=W.VARIANT, metrics=R.metrics(t, est, ref, spans, pb.setup.et0),
               metrics_grid_only=R.metrics(t[grid_only], est[grid_only], ref[grid_only], spans, pb.setup.et0),
               fit_rms_rtn_F_m=W.rtn_rms(t, est, ref, *spans["F"]), elapsed_s=time.time() - t0)
    W.write_part(f"B_score_{hyp}", out)
    print(hyp, out["metrics"]["G"]["T"], out["metrics_grid_only"]["G"]["T"])


if __name__ == "__main__":
    a = sys.argv
    if "--g0" in a:
        main_g0()
    elif "--columns" in a:
        main_columns()
    elif "--solve" in a:
        main_solve()
    elif "--score" in a:
        main_score(a[a.index("--score") + 1])
