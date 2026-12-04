"""F3 WP3.4: merge the part files, apply the predeclared labels and the overall decision.

Predeclaration: studies/phase17/configs/wp3_4_lro_dynamic_hypotheses_predeclaration.json. A part that does not
exist is reported as not run; no label is invented for it. Units: m.
"""
from __future__ import annotations

import json

import wp3_4_common as W

OUT = W.PARTS.parent / "wp3_4_lro_dynamic_hypotheses.json"
LIN_LIMIT_M = 0.2
NOT_RUN = {"H1_GRGM900C_600_own_frame": "coefficient file not on disk; downloading needs the owner's OK",
           "H4_panel_SRP": "no panel/box-wing SRP model in src/lunar_od"}


def _part(name: str) -> dict | None:
    path = W.PARTS / f"{name}.json"
    return json.loads(path.read_text(encoding="utf-8")) if path.exists() else None


def label(s_track: float) -> str:
    if s_track >= 0.25:
        return "MATERIAL"
    if s_track >= 0.05:
        return "MINOR"
    if s_track <= -0.05:
        return "ADVERSE"
    return "IMMATERIAL"


def _entry(name, g_ref, g_h, g_e0, qualifiers, extra, gates_ok):
    s_track = (g_ref - g_h) / g_ref
    lab = label(s_track) if gates_ok else "INCONCLUSIVE"
    return dict(hypothesis=name, G_T_ref_m=g_ref, G_T_m=g_h, S_track=s_track, S_E0=(g_ref - g_h) / g_e0,
                label=lab, qualifiers=qualifiers, **extra)


def track_a(g_e2, g_e0, gates) -> list:
    out = []
    for hyp, name, gate in (("tide", "A-H3", gates.get("G_TIDE_SIZE", True)), ("cnsn", "A-H5", True),
                            ("n600", "A-H2", True)):
        p = _part(f"A_{hyp}")
        if p is None:
            out.append(dict(hypothesis=name, label="NOT_RUN", reason="no part file (run did not finish)"))
            continue
        m = p["metrics"]
        q = [] if p["status"] == "STATIONARY" else ["NOT_CONVERGED"]
        out.append(_entry(name, g_e2, m["G"]["T"], g_e0, q, dict(
            status=p["status"], iterations=len(p["iterations"]), k_srp=p["k_srp"],
            empirical_mps2=p["empirical_mps2"], fit_rms_rtn_F_m=m["fit_rms_rtn_F_m"],
            fit_rms_rtn_day262_m=m["fit_rms_rtn_day262_m"], doppler_proj_G_mmps=m["doppler_proj"]["G_mmps"],
            growth_mean_P_T_m=m["growth_mean_P"]["T"]), gates["G_REPRO_A"] and gate))
    return out


def track_b(g_e0, gates) -> tuple[list, dict]:
    sol = _part("B_solve")
    if sol is None:
        return [dict(hypothesis="B", label="NOT_RUN", reason="no B_solve part")], {}
    base = _part("B_score_E0")
    g_base = base["metrics"]["G"]["T"] if base else None
    gates["G_BASE_B"] = bool(base is not None and abs(g_base - g_e0) <= 0.1)
    out = []
    for hyp in ("H3", "H5", "H7", "H6", "H67", "H2"):
        sc, s = _part(f"B_score_{hyp}"), sol[hyp]
        if sc is None or base is None:
            out.append(dict(hypothesis=f"B-{hyp}", label="NOT_RUN", reason="nonlinear score missing",
                            G_T_linear_m=s["linear_metrics"]["G"]["T"]))
            continue
        g_lin = s["linear_metrics"]["G"]["T"]
        g_nl_grid = sc["metrics_grid_only"]["G"]["T"]
        q = ["LINEARISATION_LIMITED"] if abs(g_lin - g_nl_grid) > LIN_LIMIT_M else []
        gate = gates["G_REF_B"] and gates["G_BASE_B"] and (hyp not in ("H6", "H67") or gates["G_TT_COL"])
        out.append(_entry(f"B-{hyp}", g_base, sc["metrics"]["G"]["T"], g_e0, q, dict(
            G_T_linear_m=g_lin, G_T_nonlinear_grid_only_m=g_nl_grid,
            G_T_linear_base_m=sol["E0"]["linear_metrics"]["G"]["T"], k_srp=s["k_srp"], biases_m=s["biases_m"],
            doppler_bias_mps=s["doppler_bias_mps"], empirical_mps2=s["empirical_mps2"],
            time_tag_s=s["time_tag_s"], time_tag_sigma_s=s["time_tag_sigma_s"], chi2_263=s["chi2_263"],
            chi2_263_base=sol["E0"]["chi2_263"], residuals=s["residuals"],
            fit_rms_rtn_F_m=sc["fit_rms_rtn_F_m"]), gate))
    return out, dict(G_T_B_E0_m=g_base)


def main() -> None:
    gates = {}
    rep = _part("A_repro")
    gates["G_REPRO_A"] = bool(rep and rep["G_REPRO_A"]["PASS"])
    ts = _part("A_tide_size")
    gates["G_TIDE_SIZE"] = bool(ts and ts["G_TIDE_SIZE"]["PASS"])
    g0 = _part("B_reference_g0")
    gates["G_REF_B"] = bool(g0 and g0["PASS"])
    cols = _part("B_columns")
    gates["G_TT_COL"] = bool(cols and cols["G_TT_COL"]["PASS"])
    det = _part("C_detection_power")
    gates["G_DET"] = bool(det and det["G_DET"]["PASS"])
    f2r = W.f2r_parts()
    g_e0, g_e2 = f2r["E0"]["metrics"]["G"]["T"], f2r["E2"]["metrics"]["G"]["T"]
    hyps = track_a(g_e2, g_e0, gates)
    b, b_info = track_b(g_e0, gates)
    hyps += b
    run = [h for h in hyps if "S_E0" in h]
    if not (gates["G_REPRO_A"] and gates["G_REF_B"]):
        decision = "WP34_INCONCLUSIVE"
    elif any(h["S_E0"] >= 0.75 and h["label"] == "MATERIAL" and not h["qualifiers"] for h in run):
        decision = "WP34_EXPLAINED"
    elif any(h["S_E0"] >= 0.25 for h in run):
        decision = "WP34_PARTIALLY_EXPLAINED"
    else:
        decision = "WP34_NOT_EXPLAINED"
    out = dict(predeclaration=W.PRE, decision=decision, gates=gates, G_T_E0_f2r_m=g_e0, G_T_E2_f2r_m=g_e2,
               **b_info, hypotheses=hyps, not_run=NOT_RUN,
               detection_power=None if det is None else dict(decision_on_N_12h=det["decision_on_N_12h"],
                                                             A_det_m={k: v["A_det_m"] for k, v in
                                                                      det["table"].items()}, G_DET=det["G_DET"]),
               gate_details=dict(A_repro=rep and rep["G_REPRO_A"], A_tide_size=ts and ts["G_TIDE_SIZE"],
                                 B_g0=g0 and {k: g0[k] for k in ("PASS", "checks", "sha256")},
                                 B_columns=cols))
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(json.dumps(dict(decision=decision, gates=gates), indent=1))
    for h in hyps:
        print(json.dumps({k: h.get(k) for k in ("hypothesis", "label", "G_T_m", "S_track", "S_E0", "qualifiers")}))


if __name__ == "__main__":
    main()
