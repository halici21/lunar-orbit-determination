"""F5 WP5.5: GRAIL two-way Doppler orbit determination on predeclared arcs (study driver).

Predeclaration: studies/phase17/configs/wp5_5_second_dataset_predeclaration.json (gates G0-G3, metrics D1/C1).
Run each arc in its own process with an isolated interpreter (the data files are untrusted input):

    python -I studies/phase17/scripts/wp5_5_grail_od.py --arc A1 --root <workspace>/grail_data/wp5_5 --workers 4
    python -I studies/phase17/scripts/wp5_5_grail_od.py --merge

Order inside an arc: reader-level codes (wp5_5_grail_arc.prepare) -> reference-orbit screening (elevation,
rate, thrusters, A1 detector; the sci_v02 SPK gives only geometry and transmit epochs, no residual is used)
-> G0 from the counts -> D1 statistics along the SPK -> the fit -> G1-G3, C1.
"""
from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

from lunar_od.constants import SPEED_OF_LIGHT_M_S

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import phase_f2_lro_od as F2  # noqa: E402
import wp5_5_grail_arc as G  # noqa: E402

PARTS = HERE.parent / "results" / "wp5_5_parts"
OUT = HERE.parent / "results" / "wp5_5_second_dataset.json"
PASS_GAP_S = 300.0
LB_MIN_INTERVALS, LB_MAX_LAG = 60, 10
G0_MIN_PASSES, G0_MIN_COMPLEXES, G0_MIN_HOURS = 2, 2, 3.0
G1_RMS_MPS, G2_P = 1.0e-4, 0.01
GATED_ARCS = ("A1", "A2")


def _spk_states(naif: str, et0: float, t) -> np.ndarray:
    import spiceypy as spice
    return np.array([spice.spkezr(naif, et0 + float(s), "J2000", "NONE", "MOON")[0] for s in t]) * 1e3


def _elevation_deg(pb, iv, sc) -> float:
    """Elevation of the SPK spacecraft (one light-time iteration) at the interval's mid receive time."""
    import spiceypy as spice
    tm = 0.5 * (iv["t_a"] + iv["t_b"])
    st = pb.link(iv["station"])[0](tm)
    rho = sc.state(tm - np.linalg.norm(sc.state(tm)[:3] - st[:3]) / SPEED_OF_LIGHT_M_S)[:3] - st[:3]
    from lunar_od.dsn_stations import dsn_station
    site = dsn_station(iv["station"], pb.payload["et0"], sigma_range_m=1.0, sigma_angle_rad=1e-3)
    lat, lon = site.lat_rad, site.lon_rad          # WGS84 geodetic
    up_ecef = np.array([math.cos(lat) * math.cos(lon), math.cos(lat) * math.sin(lon), math.sin(lat)])
    up = np.asarray(spice.pxform("ITRF93", "J2000", pb.payload["et0"] + tm), float) @ up_ecef
    return math.degrees(math.asin(float(up @ rho) / float(np.linalg.norm(rho))))


def _runs(payload, idx) -> list[list[int]]:
    """Per station, intervals in time order; a gap > RUN_GAP_S starts a new run."""
    ivs = payload["intervals"]
    runs = []
    for name in sorted({ivs[i]["station"] for i in idx}):
        cur = []
        for i in sorted((i for i in idx if ivs[i]["station"] == name), key=lambda i: ivs[i]["t_a"]):
            if cur and ivs[i]["t_a"] - ivs[cur[-1]]["t_b"] > G.RUN_GAP_S:
                runs.append(cur)
                cur = []
            cur.append(i)
        runs += [cur] if cur else []
    return runs


def _a1(payload, idx, v) -> dict:
    """Detector A1 per station on the ramp-restored range rate, runs split at gaps > RUN_GAP_S."""
    from lunar_od.doppler_screening import flag_rate_discontinuities
    ivs = payload["intervals"]
    flagged = {}
    for run in _runs(payload, idx):
        f, _ = flag_rate_discontinuities([ivs[i]["t_a"] for i in run], [ivs[i]["t_b"] for i in run],
                                         [v[i] for i in run], [True] * len(run), threshold=G.A1_THRESHOLD_MPS,
                                         window=G.A1_WINDOW, min_neighbours=G.A1_MIN_NEIGHBOURS)
        flagged.update({run[k]: d for k, d in f.items()})
    return flagged


def screen(payload: dict, workers: int, run_start_s: float = 0.0) -> dict:
    """Reference-orbit screening; returns codes per interval, the SPK model values (for D1) and elevations.

    ``run_start_s`` > 0 is the exploratory edit X1 (amendment-log 2026-12-10, not predeclared): after A1, the
    intervals that start within ``run_start_s`` of their run's first interval get the code RUN_START."""
    ivs = payload["intervals"]
    cand = [i for i, iv in enumerate(ivs) if not iv["codes"]]
    t_lo = min(ivs[i]["t_a"] for i in cand) - 900.0
    t_hi = max(ivs[i]["t_b"] for i in cand) + 300.0
    pb = G.GrailProblem(payload, cand, t_lo, t_hi)
    hist = _spk_states(payload["naif"], payload["et0"], pb.grid)
    sc = pb.R.SpacecraftHistory(pb.grid, hist)
    try:
        if workers > 1:
            pb.attach_pool(workers)
        comp, _, t1 = pb.computed_doppler(hist, partials=False)
    finally:
        pb.close_pool()
    codes = {i: list(ivs[i]["codes"]) for i in range(len(ivs))}
    v_restored, elev, spk_comp = {}, {}, {}
    for k, i in enumerate(cand):
        iv = ivs[i]
        ramp = pb.link(iv["station"])[4]
        v_restored[i] = iv["obs"] + SPEED_OF_LIGHT_M_S / (2.0 * ramp.reference_hz * G.COUNT_TIME_S) \
            * ramp.offset_integral(*t1[k])
        spk_comp[i] = float(comp[k])
        elev[i] = _elevation_deg(pb, iv, sc)
        if abs(v_restored[i]) > G.MAX_RATE_MPS:
            codes[i].append("RATE_OUT_OF_RANGE")
        if elev[i] < G.ELEVATION_MASK_DEG:
            codes[i].append("ELEVATION_BELOW_MASK")
        if any(iv["t_a"] - G.THRUSTER_MARGIN_S <= e <= iv["t_b"] + G.THRUSTER_MARGIN_S
               for e in payload["thruster_events"]):
            codes[i].append("THRUSTER")
    clean = [i for i in cand if not codes[i]]
    a1 = _a1(payload, clean, v_restored)
    for i in a1:
        codes[i].append("RATE_DISCONTINUITY")
    if run_start_s > 0.0:
        ivs = payload["intervals"]
        for run in _runs(payload, [i for i in clean if i not in a1]):
            for i in run:
                if ivs[i]["t_a"] - ivs[run[0]]["t_a"] < run_start_s:
                    codes[i].append("RUN_START")
    return dict(codes=codes, spk_comp=spk_comp, elevation_deg=elev, a1_deviation_mps=a1,
                v_restored=v_restored)


def passes(payload, idx) -> list[list[int]]:
    """One station, consecutive intervals in time; a gap > PASS_GAP_S starts a new pass."""
    ivs = payload["intervals"]
    out = []
    for name in sorted({ivs[i]["station"] for i in idx}):
        cur = []
        for i in sorted((i for i in idx if ivs[i]["station"] == name), key=lambda i: ivs[i]["t_a"]):
            if cur and ivs[i]["t_a"] - ivs[cur[-1]]["t_b"] > PASS_GAP_S:
                out.append(cur)
                cur = []
            cur.append(i)
        out += [cur] if cur else []
    return out


def g0(payload, usable) -> dict:
    ps = passes(payload, usable)
    complexes = sorted({payload["intervals"][p[0]]["station"][4] for p in ps})
    hours = len(usable) * G.COUNT_TIME_S / 3600.0
    return dict(passes=len(ps), complexes=complexes, usable_intervals=len(usable), usable_hours=hours,
                passed=len(ps) >= G0_MIN_PASSES and len(complexes) >= G0_MIN_COMPLEXES and hours >= G0_MIN_HOURS)


def ljung_box_pooled(res: dict, ps: list[list[int]]) -> dict:
    """Pooled per-pass Ljung-Box (predeclared metric): Q and dof summed over passes with >= 60 intervals."""
    from scipy.stats import chi2
    from lunar_od.diagnostics import ljung_box_test
    q, dof, used, skipped = 0.0, 0, 0, 0
    for p in ps:
        if len(p) < LB_MIN_INTERVALS:
            skipped += 1
            continue
        lb = ljung_box_test([res[i] for i in p], max_lag=LB_MAX_LAG, fitted_parameters=0)
        q, dof, used = q + lb.statistic, dof + lb.dof, used + 1
    return dict(statistic=q, dof=dof, p_value=float(chi2.sf(q, dof)) if dof else None, passes_tested=used,
                passes_skipped=skipped)


def series_stats(payload, res: dict, idx) -> dict:
    ps = passes(payload, idx)
    values = np.array([res[i] for i in idx])
    per_pass = [dict(station=payload["intervals"][p[0]]["station"], start=payload["intervals"][p[0]]["utc_start"],
                     n=len(p), mean=float(np.mean([res[i] for i in p])), std=float(np.std([res[i] for i in p])),
                     rms=float(np.sqrt(np.mean([res[i] ** 2 for i in p])))) for p in ps]
    return dict(n=len(idx), rms=float(np.sqrt(np.mean(values ** 2))), mean=float(np.mean(values)),
                ljung_box=ljung_box_pooled(res, ps), per_pass=per_pass)


def _prior_augment(r, h, p):
    """C_T, S_T priors N(0, EMP_PRIOR_SIGMA) as pseudo-observations, as phase_f2_lro_od._solve_problem does."""
    items = sorted(G.EMP_PRIOR.items())
    w = np.array([F2.SIGMA_M / s for _, (_, s) in items])
    r_out = np.concatenate([r, np.array([m - p[j] for j, (m, _) in items]) * w])
    if h is None:
        return r_out, None
    h_p = np.zeros((len(items), h.shape[1]))
    for row, (j, _) in enumerate(items):
        h_p[row, j] = w[row]
    return r_out, np.vstack([h, h_p])


def _recording_augment(folder: Path):
    """``_prior_augment`` that also writes a copy of each evaluation (p, r, h) to ``folder/eval_NNN.npz``.

    Logging only: the returned arrays are those of ``_prior_augment`` and nothing is read back. The evaluations
    are deterministic, so after an interruption the files are enough to repeat the solver path exactly."""
    folder.mkdir(parents=True, exist_ok=False)      # a new run never overwrites the record of an older one
    count = 0

    def augment(r, h, p):
        nonlocal count
        out = _prior_augment(r, h, p)
        count += 1
        np.savez(folder / f"eval_{count:03d}.npz", p=p, r=r, h=np.empty((0, 0)) if h is None else h)
        return out
    return augment


def _ric(est: np.ndarray, ref: np.ndarray) -> dict:
    rows = []
    for e, r in zip(est, ref):
        rh = r[:3] / np.linalg.norm(r[:3])
        ch = np.cross(r[:3], r[3:6])
        ch /= np.linalg.norm(ch)
        rows.append([float((e[:3] - r[:3]) @ v) for v in (rh, np.cross(ch, rh), ch)])
    ric = np.array(rows)
    tot = np.linalg.norm(ric, axis=1)
    return dict(rms_m=np.sqrt(np.mean(ric ** 2, axis=0)).tolist(), max_abs_m=np.max(np.abs(ric), axis=0).tolist(),
                total_rms_m=float(np.sqrt(np.mean(tot ** 2))), total_max_m=float(tot.max()), samples=len(tot))


def fit(payload: dict, usable: list[int], workers: int, progress: Path) -> dict:
    ivs = payload["intervals"]
    t_first = min(ivs[i]["t_a"] for i in usable)
    t_last = max(ivs[i]["t_b"] for i in usable)
    pb = G.GrailProblem(payload, usable, t_first - F2.EPOCH_LEAD_S, t_last + 10.0)
    x_ref = _spk_states(payload["naif"], payload["et0"], [pb.t_epoch])[0]
    p0 = np.concatenate([x_ref + F2.OFFSET, [F2.K0, 0.0, 0.0]])
    scale = np.array([1e3, 1e3, 1e3, 1.0, 1.0, 1.0, 1e-3, F2.EMP_SCALE, F2.EMP_SCALE])
    t0 = time.time()

    def log(record):
        with progress.open("a", encoding="utf-8") as fh:
            fh.write(json.dumps(record | {"elapsed_s": time.time() - t0}) + "\n")
    try:
        if workers > 1:
            pb.attach_pool(workers)
        r0, _, _ = pb.residual(p0, partials=False)
        p, res, _, _, _, _, status, history, cov, diag, _ = F2._fit_trf(
            pb, p0, _recording_augment(progress.with_suffix(".evals")), scale, len(usable), on_linearization=log)
    finally:
        pb.close_pool()
    t_cmp = np.arange(t_first, t_last, G.COUNT_TIME_S)
    est = pb.propagate_p(p, t_eval=np.concatenate([[pb.t_epoch], t_cmp]))[1:]
    sigma = [None if cov is None else float(np.sqrt(max(0.0, cov[j, j]))) for j in range(G.N_PAR)]
    return dict(status=status, g3_stationary=bool(status == "STATIONARY" and diag.get("stationary")),
                iterations=len(history), history=history, elapsed_s=time.time() - t0,
                residual_mps=(res * G.SIGMA_DOP_MPS / F2.SIGMA_M).tolist(),
                prefit_rms_mps=float(np.sqrt(np.mean((r0 * G.SIGMA_DOP_MPS / F2.SIGMA_M) ** 2))),
                epoch_pass_s=pb.t_epoch, x0=p[:6].tolist(), x0_minus_spk=(p[:6] - x_ref).tolist(),
                k_srp=float(p[6]), c_t=float(p[7]), s_t=float(p[8]), sigma=sigma,
                c1=_ric(est, _spk_states(payload["naif"], payload["et0"], t_cmp)),
                numerical_identity=F2.numerical_identity(),
                numerical_profile=dict(grid_s=pb.grid_s, rtol=pb.rtol, atol=pb.atol, emp_fd_step=pb.emp_fd_step,
                                       fd_steps=F2.FD_STEPS.tolist(), solver="trf", max_nfev=F2.MAX_ITER),
                stationarity=dict((k, v) for k, v in diag.items()
                                  if k in ("stationary", "scaled_gradient_inf", "gn_step_scaled_inf",
                                           "condition_number")))


def _code_counts(codes: dict) -> dict:
    from collections import Counter
    c = Counter(code for cs in codes.values() for code in cs)
    c["USABLE"] = sum(not cs for cs in codes.values())
    return dict(sorted(c.items()))


def run_arc(arc: str, root: Path, workers: int, fit_enabled: bool = True, run_start_s: float = 0.0,
            tag: str = "") -> dict:
    G.load_kernels(root)
    payload = G.prepare(arc, root)
    scr = screen(payload, workers, run_start_s)
    usable = sorted(i for i, cs in scr["codes"].items() if not cs)
    out = dict(arc=arc, variant=tag or "predeclared", run_start_edit_s=run_start_s, day=payload["day"], spacecraft_id=payload["scid"], naif=payload["naif"],
               counts_by_type=payload["counts_by_type"], sample_tally=payload["sample_tally"],
               screening_counts=_code_counts(scr["codes"]), thruster_events_pass_s=payload["thruster_events"],
               ramp_reference_hz={k: v["reference_hz"] for k, v in payload["ramps"].items()},
               G0=g0(payload, usable))
    d1 = {i: payload["intervals"][i]["obs"] - scr["spk_comp"][i] for i in usable}
    out["D1"] = series_stats(payload, d1, usable)
    out["series"] = [[payload["intervals"][i]["utc_start"], payload["intervals"][i]["station"], d1[i]]
                     for i in usable]
    if not (fit_enabled and out["G0"]["passed"]):
        return out
    PARTS.mkdir(parents=True, exist_ok=True)
    f = fit(payload, usable, workers, PARTS / f"{arc}{tag}_progress.log")
    post = dict(zip(usable, f.pop("residual_mps")))
    out["fit"] = f
    out["postfit"] = series_stats(payload, post, usable)
    for row, i in zip(out["series"], usable):
        row.append(post[i])
    out["gates"] = dict(G1=out["postfit"]["rms"] < G1_RMS_MPS,
                        G2=(out["postfit"]["ljung_box"]["p_value"] or 0.0) > G2_P, G3=f["g3_stationary"])
    return out


def merge() -> dict:
    reader = json.loads((HERE.parent / "results" / "wp5_5_reader_gates.json").read_text(encoding="utf-8"))
    def load(names):
        return {n: json.loads((PARTS / f"{n}.json").read_text(encoding="utf-8")) for n in names
                if (PARTS / f"{n}.json").exists()}

    def passing_of(arcs):
        return [a for a, r in arcs.items() if r.get("gates") and all(r["gates"].values())]
    arcs, x1 = load(GATED_ARCS), load([f"{a}_x1" for a in GATED_ARCS])
    passing = passing_of(arcs)
    reader_ok = reader["R1_passed"] and reader["R2_passed"] and reader["R3_passed"]
    return dict(predeclaration="studies/phase17/configs/wp5_5_second_dataset_predeclaration.json",
                reader_gates={k: reader[k] for k in ("R1_passed", "R2_passed", "R3_passed")},
                arcs_passing_G1_G2_G3=passing, wp5_5_passed=bool(reader_ok and len(passing) >= 2),
                series_columns=["utc_start", "station", "d1_residual_mps", "postfit_residual_mps"], arcs=arcs,
                exploratory_x1=dict(note="not predeclared: X1 run-start edit, amendment-log 2026-12-10",
                                    arcs_passing_G1_G2_G3=passing_of(x1), arcs=x1))


def main(argv: list[str]) -> None:
    if "--merge" in argv:
        res = merge()
        OUT.write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
        print(json.dumps(dict(wp5_5_passed=res["wp5_5_passed"], passing=res["arcs_passing_G1_G2_G3"])), OUT)
        return
    arc = argv[argv.index("--arc") + 1]
    root = Path(argv[argv.index("--root") + 1])
    workers = int(argv[argv.index("--workers") + 1]) if "--workers" in argv else 1
    run_start_s = float(argv[argv.index("--x1-run-start") + 1]) if "--x1-run-start" in argv else 0.0
    tag = "_x1" if run_start_s > 0.0 else ""
    res = run_arc(arc, root, workers, fit_enabled="--screen-only" not in argv, run_start_s=run_start_s, tag=tag)
    PARTS.mkdir(parents=True, exist_ok=True)
    name = f"{arc}{tag}_screen" if "--screen-only" in argv else f"{arc}{tag}"
    (PARTS / f"{name}.json").write_text(json.dumps(res, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(dict(arc=arc, G0=res["G0"], gates=res.get("gates"))))


if __name__ == "__main__":
    main(sys.argv[1:])
