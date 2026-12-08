"""F3 phase gate: re-score the committed WP3.1-WP3.4 records and the test runs.

Predeclaration: ``studies/phase17/configs/f3_phase_gate_predeclaration.json``
(owner-approved 2026-12-07 before any computation, D1 option A).  No campaign is
re-run and no LRO tracking or LOLA data is read: G1-G5 and G7 read committed
result JSONs, reports and assurance files; G4(b) and G6 read the JUnit XML files
of the gate's own test runs under ``outputs/f3_gate/``.

Usage (repository root, package installed)::

    python studies/phase17/scripts/f3_phase_gate.py

writes ``studies/phase17/results/f3_phase_gate_values.json`` and prints the verdict.
"""
from __future__ import annotations

import csv
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "studies" / "phase17" / "results"
REP = ROOT / "studies" / "phase17" / "reports"
CFG = ROOT / "studies" / "phase17" / "configs"
GATE_OUT = ROOT / "outputs" / "f3_gate"
PREDECLARATION = CFG / "f3_phase_gate_predeclaration.json"
OUT = RES / "f3_phase_gate_values.json"
BUDGET = ROOT / "docs" / "development" / "numerical-core" / "error_budget.csv"
MATRIX = ROOT / "docs" / "assurance" / "verification-matrix.csv"
ASSUMPTIONS = ROOT / "docs" / "assurance" / "assumptions-and-limits.md"
AMENDMENTS = ROOT / "docs" / "assurance" / "amendment-log.md"

THRESHOLD_OD = 0.1  # WP3.1/S5 predeclared OD_MATERIAL threshold (|dtheta/sigma|)
COMPLEX_STEP_PLAN = 1e-9  # vv-program WP3.2 oracle column
OREKIT_PLAN_M_PER_DAY = 1e-3  # vv-program WP3.2 oracle column (1 mm/day)

# Programme WP3.1 term list -> survey key, and where a material term went.
WP31_TERMS = [
    ("lunar k2 tide", "TIDE"),
    ("albedo/IR (Knocke)", "LRP"),
    ("Earth shadow", "EARTH_SHADOW"),
    ("1PN Schwarzschild", "PN"),
    ("Venus/Jupiter", "PLANETS"),
    ("box-wing/panel SRP (LRO)", None),
    ("Earth J2 orientation", "EARTH_J2"),
    ("Sun light-time direction", "SRP_LIGHT_TIME"),
]
ROUTE = {
    "TIDE": "WP3.2 S1",
    "LRP": "WP3.2 S2",
    "EARTH_SHADOW": "WP3.2 S3",
    "SRP_LIGHT_TIME": "WP3.2 S4",
    "EARTH_J2": "existing opt-in production term (assumptions-and-limits table, S5)",
}
BOUNDED_PATTERNS = {"PN": r"1PN", "PLANETS": r"Venüs ve Jüpiter"}
STAGES = {
    "S1": ("TIDE", "wp3_2_s1_lunar_tide.md", "test_closed_form_matches_iers_coefficients_through_the_production_harmonic_engine"),
    "S2": ("LRP", "wp3_2_s2_lunar_radiation.md", "test_axis_cases_match_the_closed_form_and_the_1d_integral"),
    "S3": ("EARTH_SHADOW", "wp3_2_s3_earth_shadow.md", "test_illumination_matches_the_spherical_cap_oracle"),
    "S4": ("SRP_LIGHT_TIME", "wp3_2_s4_srp_light_time.md", "test_force_law_matches_the_lorentz_transformed_radiation_force"),
}
TERM_WORDS = {
    "TIDE": ["tide", "love", "k2"],
    "LRP": ["albedo", "lunar radiation", "infrared", "lrp"],
    "EARTH_SHADOW": ["earth shadow", "earth's shadow", "earth umbra"],
    "SRP_LIGHT_TIME": ["light time", "light-time", "poynting", "aberration"],
}
BUDGET_PATTERN = re.compile(r"TIDE|LRP|LUNAR_RADIATION|ALBEDO|EARTH_SHADOW|SRP_LIGHT_TIME|LIGHT_TIME", re.I)


def _load(path: Path) -> Any:
    return json.loads(path.read_text(encoding="utf-8"))


def _rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def gate_g1() -> dict[str, Any]:
    """WP3.1 screening: every programme term, its responses and its route."""
    p0 = _load(RES / "wp3_1_materiality_survey.json")["summary"]
    a2_doc = _load(RES / "wp3_1_materiality_survey_a2.json")
    a2, a2_dec = a2_doc["summary"], a2_doc["decisions"]
    s5_doc = _load(RES / "wp3_2_s5_replication.json")
    s5, s5_rep = s5_doc["classes"], s5_doc["replication"]
    assumptions = ASSUMPTIONS.read_text(encoding="utf-8")
    rows, unmet, oracle_open = [], [], []
    for name, key in WP31_TERMS:
        if key is None:
            rows.append({"term": name, "key": None, "screened": False,
                         "note": "out of WP3.1 scope (predeclaration), deferred to WP3.4 H4, not run"})
            oracle_open.append(f"{name}: no recorded |dtheta/sigma|")
            continue
        r_a2 = a2[key]["max_response"]
        r_s5 = s5[key]["max_usable_response"]
        material = max(r_a2, r_s5) >= THRESHOLD_OD
        route = ROUTE.get(key)
        bounded = bool(re.search(BOUNDED_PATTERNS[key], assumptions)) if key in BOUNDED_PATTERNS else None
        ok = (route is not None) if material else bool(bounded)
        if not ok:
            unmet.append(name)
        rows.append({"term": name, "key": key, "screened": True,
                     "P0_max": p0[key]["max_response"], "A2_max": r_a2, "S5_max": r_s5,
                     "A2_decision": a2_dec[key], "S5_replication": s5_rep[key],
                     "material": material, "route": route, "bounded_in_assumptions": bounded,
                     "acceptance_ok": ok})
    return {"terms": rows, "acceptance_pass": not unmet, "acceptance_unmet": unmet,
            "oracle_open": oracle_open,
            "note": "P0 as predeclared is WP3_1_INCONCLUSIVE; scope from exploratory A2, replicated by predeclared S5"}


def _report_status(report: str) -> str:
    text = (REP / report).read_text(encoding="utf-8")
    m = re.search(r"^S\d \(as predeclared\)\s*=\s*(.+)$", text, re.M)
    return m.group(1).strip() if m else "NOT FOUND"


def _amplitude(stage: str) -> dict[str, Any]:
    if stage == "S1":
        d = _load(RES / "wp3_2_s1_gate_values.json")
        v = d["T_G2_G3_G4"]
        val = max(v["g2_acc"], v["g2_grad"], v["g2_sum"])
        return {"gate": "T_G2", "value": val, "limit": d["thresholds"]["g2"], "verdict": d["verdicts"]["T_G2"]}
    if stage == "S2":
        d = _load(RES / "wp3_2_s2_gate_values.json")
        return {"gate": "L_G3", "verdict": d["verdicts"]["L_G3"],
                "limit": "closed forms 1e-10, adaptive reference 3e-4 (report L_G3)"}
    if stage == "S3":
        d = _load(RES / "wp3_2_s3_gate_values.json")
        a, t = d["E_G3"]["a"], d["thresholds"]
        ok = a["precondition"] <= t["e_g3a_precondition"] and a["worst"] <= t["e_g3a"]
        return {"gate": "E_G3(a)", "value": a["worst"], "limit": t["e_g3a"],
                "precondition": a["precondition"], "precondition_limit": t["e_g3a_precondition"],
                "verdict": "PASS" if ok else "FAIL"}
    d = _load(RES / "wp3_2_s4_gate_values.json")
    a, t = d["LT_G3"]["a"], d["thresholds"]
    ratio = a["control_min"] / a["worst"]
    ok = (a["worst"] <= t["lt_g3a"] and ratio >= t["lt_g3a_control_ratio"]
          and a["precondition"] <= t["lt_g3a_precondition"])
    return {"gate": "LT_G3(a)", "value": a["worst"], "limit": t["lt_g3a"],
            "control_ratio": ratio, "control_ratio_limit": t["lt_g3a_control_ratio"],
            "verdict": "PASS" if ok else "FAIL"}


def _complex_step(stage: str) -> dict[str, Any]:
    if stage == "S1":
        v = _load(RES / "wp3_2_s1_gate_values.json")["T_G2_G3_G4"]["g4_complex_step"]
    elif stage == "S2":
        v = _load(RES / "wp3_2_s2_gate_values.json")["L_G4"]["complex_step"]
    else:
        name = "wp3_2_s3_gate_values.json" if stage == "S3" else "wp3_2_s4_gate_values.json"
        has_cs = "complex" in (RES / name).read_text(encoding="utf-8").lower()
        return {"status": "missing" if not has_cs else "check", "value": None,
                "note": "gradient checked by finite differences only (threshold 1e-6); not tested to the plan criterion"}
    return {"status": "met" if v < COMPLEX_STEP_PLAN else "failed", "value": v, "limit": COMPLEX_STEP_PLAN,
            "note": "complex-step check of the term's position gradient (its STM contribution)"}


def _orekit(key: str) -> dict[str, Any]:
    cases = _load(CFG / "wp5_1_orekit_oracle_predeclaration.json")["dynamics_cases"]
    hits = [c for c, text in cases.items() if any(w in text.lower() for w in TERM_WORDS[key])]
    return {"status": "met" if hits else "missing", "cases": hits,
            "searched": "WP5.1 dynamics_cases " + ", ".join(cases), "limit_m_per_day": OREKIT_PLAN_M_PER_DAY}


def gate_g2() -> dict[str, Any]:
    """WP3.2 oracle column per term."""
    out, open_items = {}, []
    for stage, (key, report, amp_test) in STAGES.items():
        amp, cs, ok = _amplitude(stage), _complex_step(stage), _orekit(key)
        status = _report_status(report)
        qualified = status.lower().startswith("every gate pass")
        out[stage] = {"term": key, "a_amplitude": {**amp, "test": amp_test}, "b_complex_step": cs,
                      "c_orekit": ok, "d_qualification": status, "qualified": qualified}
        if amp["verdict"] != "PASS":
            open_items.append(f"{stage} {amp['gate']} FAIL as predeclared")
        if cs["status"] != "met":
            open_items.append(f"{stage} complex-step < 1e-9 {cs['status']}")
        if ok["status"] != "met":
            open_items.append(f"{stage} Orekit per-term fixture missing")
        if not qualified:
            open_items.append(f"{stage} NOT QUALIFIED as predeclared")
    return {"terms": out, "pass": not open_items, "open_items": open_items}


def gate_g3() -> dict[str, Any]:
    """WP3.2 acceptance: an error-budget row per implemented term."""
    with BUDGET.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    hits = [r for r in rows if BUDGET_PATTERN.search(" ".join((r["profile"], r["experiment"], r["metric"])))]
    found = {k: [r["profile"] + "/" + r["experiment"] + "/" + r["metric"] for r in hits if k in
                 (r["profile"] + r["experiment"] + r["metric"]).upper()] for k, *_ in STAGES.values()}
    missing = [k for k, v in found.items() if not v]
    return {"file": _rel(BUDGET), "rows_total": len(rows), "rows_per_term": found,
            "missing_terms": missing, "acceptance_pass": not missing,
            "owner_decision": "D1 option A: computed as is, no routing"}


def _junit_cases(path: Path) -> list[dict[str, str]]:
    cases = []
    for tc in ET.parse(path).getroot().iter("testcase"):
        outcome = "passed"
        for child in tc:
            tag = child.tag
            msg = child.attrib.get("message", "")
            if tag == "skipped":
                outcome = "xfailed" if child.attrib.get("type") == "pytest.xfail" or "xfail" in msg.lower() else "skipped"
            elif tag in ("failure", "error"):
                outcome = "failed" if tag == "failure" else "error"
        cases.append({"name": tc.attrib.get("name", ""), "classname": tc.attrib.get("classname", ""),
                      "outcome": outcome})
    return cases


def gate_g4() -> dict[str, Any]:
    """WP3.3: validity documentation, K_G1 re-run, WP5.1 reference point."""
    w = _load(RES / "wp3_3_integrator_certification.json")
    with BUDGET.open(encoding="utf-8", newline="") as fh:
        integ = [r for r in csv.DictReader(fh) if r["profile"].startswith("INTEGRATOR_")]
    profiles = {k.split("/")[0] for k in w["validity"]}
    a_ok = len(w["validity"]) == 16 and len(profiles) == 8 and len(integ) == 192
    recorded = {f"{r['profile']}-{r['case']}": r["status"] for r in w["k_g1"]}
    junit = GATE_OUT / "targeted.xml"
    rerun: dict[str, str] = {}
    if junit.exists():
        for c in _junit_cases(junit):
            if c["name"].startswith("test_two_body_10rev_closure["):
                rerun[c["name"][len("test_two_body_10rev_closure["):-1]] = c["outcome"]
    rec_pass = sorted(k for k, s in recorded.items() if s == "PASS")
    re_pass = sorted(k for k, s in rerun.items() if s == "passed")
    reproduced = bool(rerun) and rec_pass == re_pass and all(
        s in ("passed", "xfailed") for s in rerun.values())
    dyn = _load(RES / "wp5_1_orekit_oracle.json")["dynamics"]
    orekit = {c: {"O_D_max_dr_m": v["O_D_max_dr_m"], "O_D_pass": v["O_D_pass"],
                  "O_L_max_dr_m": v["O_L_max_dr_m"], "O_L_pass": v["O_L_pass"]} for c, v in dyn.items()}
    open_items = [f"K_G1 FAIL (strict xfail): {k}" for k, s in sorted(recorded.items()) if s != "PASS"]
    open_items += [f"WP5.1 O_L FAIL {c}" for c, v in orekit.items() if not v["O_L_pass"]]
    open_items += [f"WP3.3 orbit {o} {v['status']}" for o, v in w["orbit_status"].items() if v["status"] != "CONCLUSIVE"]
    return {"a_validity_documented": {"validity_entries": len(w["validity"]), "profiles": sorted(profiles),
                                      "integrator_budget_rows": len(integ), "pass": a_ok},
            "b_k_g1": {"recorded": recorded, "rerun": rerun, "recorded_pass": rec_pass, "rerun_pass": re_pass,
                       "reproduced": reproduced},
            "c_orekit_reference": orekit, "orbit_status": w["orbit_status"],
            "acceptance_pass": a_ok, "reproduction_pass": reproduced, "open_items": open_items}


def gate_g5() -> dict[str, Any]:
    """WP3.4: share reported for every predeclared hypothesis."""
    h = _load(RES / "wp3_4_lro_dynamic_hypotheses.json")
    pre = _load(CFG / "wp3_4_lro_dynamic_hypotheses_predeclaration.json")
    rows, unmet = {}, []
    for key in pre["hypotheses"]:
        tag = key.split("_")[0]
        runs = [{"run": x["hypothesis"], "S_E0": x["S_E0"], "label": x["label"],
                 "qualifiers": x.get("qualifiers", [])} for x in h["hypotheses"]
                if x["hypothesis"].split("-")[-1] == tag]
        if tag == "H8":
            dp = h["detection_power"]
            rows[key] = {"detection_power": dp["decision_on_N_12h"], "A_det_m": dp["A_det_m"]}
        elif runs:
            rows[key] = {"runs": runs}
        elif key in h["not_run"]:
            rows[key] = {"not_run": h["not_run"][key]}
        else:
            rows[key] = {"missing": True}
            unmet.append(key)
    data = pre["data"]
    scope_ok = data["fit_days"] == ["2009260", "2009261", "2009262"] and data["scoring_day"].startswith("2009263")
    return {"decision": h["decision"], "wp34_gates": h["gates"], "wp34_gates_all_pass": all(h["gates"].values()),
            "hypotheses": rows, "fit_days": data["fit_days"], "scoring_day": "2009263",
            "data_scope_ok": scope_ok, "acceptance_pass": not unmet and scope_ok and all(h["gates"].values()),
            "acceptance_unmet": unmet, "open_items": [f"{k} NOT RUN: {v}" for k, v in h["not_run"].items()]}


def gate_g6() -> dict[str, Any]:
    """Regression: targeted, nightly and reference JUnit files."""
    out, ok = {}, True
    for run in ("targeted", "nightly", "reference"):
        path = GATE_OUT / f"{run}.xml"
        if not path.exists():
            out[run] = {"present": False}
            ok = False
            continue
        cases = _junit_cases(path)
        counts: dict[str, int] = {}
        for c in cases:
            counts[c["outcome"]] = counts.get(c["outcome"], 0) + 1
        bad = [f"{c['classname']}::{c['name']}" for c in cases if c["outcome"] in ("failed", "error")]
        out[run] = {"present": True, "counts": counts, "failed_or_error": bad,
                    "xfailed": sorted(f"{c['classname']}::{c['name']}" for c in cases if c["outcome"] == "xfailed")}
        ok = ok and not bad
    return {"runs": out, "pass": ok}


def gate_g7() -> dict[str, Any]:
    """Traceability of the F3 REQ rows and plan-named tests."""
    with MATRIX.open(encoding="utf-8", newline="") as fh:
        rows = {r["requirement"]: r for r in csv.DictReader(fh)}
    reqs = {k: {"work_package": rows[k]["work_package"], "status": rows[k]["status"],
                "evidence_empty": not rows[k]["evidence"].strip()}
            for k in ("REQ-DYN-006", "REQ-DYN-007", "REQ-DATA-003", "AC-3")}
    tests_text = "\n".join(p.read_text(encoding="utf-8", errors="ignore") for p in (ROOT / "tests").glob("test_*.py"))
    named = {"test_<term>_vs_published_amplitude": {
                 "literal_name_exists": "vs_published_amplitude" in tests_text,
                 "covered_by": {s: f"tests/test_wp3_2_*::{t}" for s, (_, _, t) in STAGES.items()}},
             "test_two_body_10rev_closure": {
                 "literal_name_exists": "def test_two_body_10rev_closure" in tests_text,
                 "covered_by": "tests/test_wp3_3_integrator_certification.py"}}
    not_passed = [k for k, v in reqs.items() if not v["status"].startswith("passed")]
    return {"requirements": reqs, "plan_named_tests": named, "pass": not not_passed, "not_passed": not_passed}


def verdict(g: dict[str, Any]) -> tuple[str, list[str], list[str]]:
    fail, partial = [], []
    if not g["G6"]["pass"]:
        fail.append("G6 regression")
    if not g["G4"]["reproduction_pass"]:
        fail.append("G4(b) K_G1 not reproduced")
    for name, ok in (("G1", g["G1"]["acceptance_pass"]), ("G3", g["G3"]["acceptance_pass"]),
                     ("G4(a)", g["G4"]["acceptance_pass"]), ("G5", g["G5"]["acceptance_pass"])):
        if not ok:
            fail.append(f"{name} acceptance unmet")
    partial += g["G1"]["oracle_open"] + g["G2"]["open_items"] + g["G4"]["open_items"] + g["G5"]["open_items"]
    partial += [f"{r} not passed" for r in g["G7"]["not_passed"]]
    return ("FAIL" if fail else "PARTIAL" if partial else "PASS"), fail, partial


def main() -> int:
    pre = _load(PREDECLARATION)
    if pre.get("status") != "APPROVED_BY_OWNER":
        print("predeclaration not approved; refusing to compute", file=sys.stderr)
        return 2
    g = {"G1": gate_g1(), "G2": gate_g2(), "G3": gate_g3(), "G4": gate_g4(), "G5": gate_g5(),
         "G6": gate_g6(), "G7": gate_g7()}
    v, fail, partial = verdict(g)
    record = {"predeclaration": _rel(PREDECLARATION), "subject": pre["subject"], "gates": g,
              "verdict": v, "fail_reasons": fail, "open_items": partial}
    OUT.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"F3 gate verdict: {v}")
    for r in fail:
        print("  FAIL:", r)
    print(f"  open items: {len(partial)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
