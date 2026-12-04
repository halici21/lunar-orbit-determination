"""F3 WP3.4 track C (H8): the power of F2s-1's taper detector against synthetic LOLA arc switches.

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json, ``detection_power``.

LOLA's acceleration residual against our model (F2s-1 step A, h = 1 s, E2's solution) is recomputed (gate G_DET),
then every predeclared switch (amplitude, taper length, mode, centre) is added to it and the unchanged detector is
run. The residual series is cached outside git (<workspace>/lro_data/wp3_4_cache/a_res_h1.npz). Units SI.
"""
from __future__ import annotations

import json
import time

import numpy as np

import wp3_4_common as W
from wp3_4_common import R
import phase_f2s_lola_arc_structure as S
import wp3_4_injection as J

AMPS_M = (0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500)
LENGTHS_H = (8, 12)
MODES = ("N", "INPLANE")
STEP_TC_S = 6 * 3600.0
DT_A = 30.0                       # F2s step A grid
H_STENCIL = 1.0                   # F2s-1
F2S1_MEDIAN = 1.8261211001093635e-06   # phase_f2s_parts/A_h1.json envelope_median_mps2
DETECT_FRACTION = 0.9
POWER_LIMITS_M = (2.11, 8.44)     # F2s H_REF_CORE_MAX, E2 fit N RMS


def _cache_path():
    from lunar_od.project_paths import project_root
    p = project_root() / "lro_data" / "wp3_4_cache"
    p.mkdir(parents=True, exist_ok=True)
    return p / "a_res_h1.npz"


def lola_residual() -> dict:
    """F2s-1's a_res (R, T, N; m/s^2) on its 30 s grid, its revolution window and the mean motion."""
    path = _cache_path()
    if path.exists():
        with np.load(path) as z:
            return {k: z[k] for k in z.files}
    pb, spans = R.problem()
    et0 = pb.setup.et0
    x0, k, emp = W.e2_solution()
    t = np.arange(spans["F"][0], spans["P"][1], DT_A)
    ref = R.lola(et0, t)
    a_mod = S.model_accel(pb, t, ref, k, emp)
    acc = S.stencil(*[R.lola(et0, t + o)[:, 3:] for o in np.array([-2, -1, 1, 2]) * H_STENCIL], H_STENCIL)
    a_res = S.to_rtn(acc - a_mod, ref)
    r = np.linalg.norm(ref[:, :3], axis=1)
    sma = float(np.mean(1.0 / (2.0 / r - np.sum(ref[:, 3:] ** 2, axis=1) / pb.mu_m)))
    period = 2 * np.pi * np.sqrt(sma ** 3 / pb.mu_m)
    out = dict(t=t, a_res=a_res, period=np.array(period), window=np.array(int(round(period / DT_A))))
    np.savez_compressed(path, **out)
    return out


def power_table(z: dict) -> dict:
    t, a_res, n, window = z["t"], z["a_res"], 2 * np.pi / float(z["period"]), int(z["window"])
    table = {}
    for kind in MODES:
        for lh in LENGTHS_H:
            ls = lh * 3600.0
            centres = np.arange(t[0] + 0.5 * ls, t[-1] - 0.5 * ls + 1e-6, STEP_TC_S)
            rows = []
            for amp in AMPS_M:
                hits = [J.detected(J.detect(t, a_res + J.injection(t, tc, ls, amp, n, kind), window), tc, ls)
                        for tc in centres]
                rows.append(dict(amp_m=amp, detected=int(sum(hits)), n_centres=int(centres.size),
                                 fraction=float(np.mean(hits))))
            a_det = next((r["amp_m"] for r in rows if r["fraction"] >= DETECT_FRACTION), None)
            table[f"{kind}_{lh}h"] = dict(rows=rows, A_det_m=a_det)
            print(kind, lh, "A_det", a_det, [r["fraction"] for r in rows], flush=True)
    return table


def main() -> None:
    t0 = time.time()
    z = lola_residual()
    base = J.detect(z["t"], z["a_res"], int(z["window"]))
    g_det = dict(envelope_median=base["envelope_median"], f2s1_median=F2S1_MEDIAN,
                 relative=base["envelope_median"] / F2S1_MEDIAN - 1.0, found=base["found"],
                 PASS=bool(abs(base["envelope_median"] / F2S1_MEDIAN - 1.0) <= 0.01 and not base["found"]))
    print("G_DET", json.dumps(g_det), flush=True)
    table = power_table(z)
    a = table["N_12h"]["A_det_m"]
    if a is not None and a <= POWER_LIMITS_M[0]:
        decision = "F2S_POWER_SUFFICIENT"
    elif a is not None and a <= POWER_LIMITS_M[1]:
        decision = "F2S_POWER_PARTIAL"
    else:
        decision = "F2S_POWER_INSUFFICIENT"
    out = dict(predeclaration=W.PRE, G_DET=g_det, decision_on_N_12h=decision, table=table,
               mean_motion_rad_s=2 * np.pi / float(z["period"]), window_samples=int(z["window"]),
               elapsed_s=time.time() - t0)
    W.write_part("C_detection_power", out)
    print(decision, flush=True)


if __name__ == "__main__":
    main()
