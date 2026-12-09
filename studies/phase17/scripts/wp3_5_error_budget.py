"""F3 WP3.5: error-budget rows for the WP3.2 force terms, generated from committed records.

Predeclaration: studies/phase17/configs/wp3_5_error_budget_predeclaration.json (owner approved
2026-12-09, decisions D1-D3 = A). For each WP3.2 term (TIDE, LRP, EARTH_SHADOW, SRP_LIGHT_TIME) it
builds 13 rows of docs/development/numerical-core/error_budget.csv:

* A OMISSION (status DIAGNOSTIC): the 1-day model error made when the term is omitted, from the
  WP3.2 S5 hold-out replication (18 cells, production terms) and the WP3.1 A2 survey (9 cells).
  Metrics range [m], range_rate [m/s], position_1d [m], od_response [sigma]; maximum and RMS over
  the cells of the per-cell maximum.
* B IMPLEMENTATION (PASS iff maximum <= limit): residual error of the implemented term, from the
  WP3.2 S1-S4 gate-value records and their predeclared thresholds.
* C OREKIT (NOT_ATTEMPTED): the programme's per-term Orekit fixture (< 1 mm/day) does not exist.

Nothing is propagated or fitted: every value is read from a record (R1: every metric recomputes
from its own record). Units are SI as recorded. Only rows whose profile starts with ``TERM_`` are
replaced; the other rows of the CSV keep their exact text and order.

Usage: ``python studies/phase17/scripts/wp3_5_error_budget.py [--check]``.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import platform
import subprocess
import sys
from pathlib import Path
from typing import Any

__all__ = ["COLUMNS", "TERMS", "build_rows", "format_cell", "render_csv", "main"]

ROOT = Path(__file__).resolve().parents[3]
RES = ROOT / "studies" / "phase17" / "results"
BUDGET = ROOT / "docs" / "development" / "numerical-core" / "error_budget.csv"
RECORD = RES / "wp3_5_error_budget.json"
PRE = "studies/phase17/configs/wp3_5_error_budget_predeclaration.json"

COLUMNS = ("profile", "experiment", "metric", "rms", "maximum", "unit", "limit",
           "normalized_maximum", "status", "reference_change", "scope")
TERMS = ("TIDE", "LRP", "EARTH_SHADOW", "SRP_LIGHT_TIME")
SOURCES = {
    "S5": RES / "wp3_2_s5_replication.json",
    "A2": RES / "wp3_1_materiality_survey_a2.json",
    "TIDE": RES / "wp3_2_s1_gate_values.json",
    "LRP": RES / "wp3_2_s2_gate_values.json",
    "EARTH_SHADOW": RES / "wp3_2_s3_gate_values.json",
    "SRP_LIGHT_TIME": RES / "wp3_2_s4_gate_values.json",
}
#: S1 B_G3_RECOVERY limit |dr0| < 1e-3 m (wp3_2_s1_lunar_tide_predeclaration.json); the S1
#: gate-value record does not repeat it in its "thresholds" block.
S1_B_G3_DR_M = 1e-3
#: Programme oracle "Orekit fixture (< 1 mm/day, per term)", docs/assurance/vv-program.md WP3.2.
OREKIT_LIMIT_M = 1e-3


def _load(key: str) -> dict[str, Any]:
    return json.loads(SOURCES[key].read_text(encoding="utf-8"))


def _rel(path: Path) -> str:
    return path.relative_to(ROOT).as_posix()


def format_cell(value: object) -> str:
    """CSV text of one cell: empty for None, repr for floats (as the existing rows)."""
    if value is None:
        return ""
    if isinstance(value, float):
        return repr(value)
    return str(value)


def _row(term: str, experiment: str, metric: str, *, rms: float | None, maximum: float | None,
         unit: str, limit: float | None, status: str, reference_change: float | None,
         scope: str) -> dict[str, object]:
    normalized = maximum / limit if maximum is not None and limit else None
    return {"profile": f"TERM_{term}", "experiment": experiment, "metric": metric, "rms": rms,
            "maximum": maximum, "unit": unit, "limit": limit, "normalized_maximum": normalized,
            "status": status, "reference_change": reference_change, "scope": scope}


# --- A: omission -------------------------------------------------------------------------------

_OMISSION_METRICS = (  # (metric, record field, unit, limit key, floor applies)
    ("range", "max_dy_range_m", "m", "range_sigma", True),
    ("range_rate", "max_dy_range_rate_mps", "m/s", "range_rate_sigma", False),
    ("position_1d", "max_dr_m", "m", None, True),
    ("od_response", "response", "sigma", "threshold", False),
)


def _omission_rows(term: str, key: str, record: dict[str, Any]) -> list[dict[str, object]]:
    cells = record["cells"]
    limits = {"range_sigma": float(record["noise"]["DSN_REALISTIC"][0]),
              "range_rate_sigma": float(record["noise"]["DSN_REALISTIC"][1]),
              "threshold": float(record["threshold"])}
    floors = [float(c["terms"][term].get("floor_m", c.get("floor_m"))) for c in cells]
    label = {"S5": "WP3.2 S5 hold-out replication, production opt-in term, D2 profile",
             "A2": "WP3.1 A2 survey, WP3.1 study implementation, production profile"}[key]
    experiment = f"OMISSION/{key}_{len(cells)}_CELLS"
    rows = []
    for metric, field, unit, limit_key, floor_applies in _OMISSION_METRICS:
        values = [float(c["terms"][term][field]) for c in cells]
        i_max = max(range(len(values)), key=values.__getitem__)
        rms = math.sqrt(sum(v * v for v in values) / len(values))
        scope = (f"{label}; 1-day arc, term omitted vs included; {field} per cell, maximum and RMS "
                 f"over {len(cells)} cells (max at {cells[i_max]['cell']}); limit = "
                 f"{'DSN_REALISTIC noise sigma' if limit_key and 'sigma' in limit_key else 'materiality threshold' if limit_key else 'none predeclared'}"
                 f"; reference_change = largest cell numerical floor; {_rel(SOURCES[key])}")
        rows.append(_row(term, experiment, metric, rms=rms, maximum=values[i_max], unit=unit,
                         limit=limits[limit_key] if limit_key else None, status="DIAGNOSTIC",
                         reference_change=max(floors) if floor_applies else None, scope=scope))
    return rows


# --- B: implementation -------------------------------------------------------------------------

def _implementation(term: str, metric: str, gate: str, value: float, unit: str, limit: float,
                    note: str = "") -> dict[str, object]:
    status = "PASS" if value <= limit else "FAIL"
    scope = (f"WP3.2 implementation residual, gate {gate} as predeclared; PASS iff maximum <= limit"
             f"{'; ' + note if note else ''}; {_rel(SOURCES[term])}")
    return _row(term, f"IMPLEMENTATION/{gate}", metric, rms=None, maximum=value, unit=unit,
                limit=limit, status=status, reference_change=None, scope=scope)


def _path_max(cases: dict[str, Any], field: str) -> float:
    return max(float(c[field][k]) for c in cases.values() for k in ("42", "48"))


def _dr0_max(block: dict[str, Any]) -> float:
    return max(float(block[k]["dr0_m"]) for k in ("bls_lm", "srif"))


def _tide_rows(d: dict[str, Any]) -> list[dict[str, object]]:
    t, v = d["thresholds"], d["T_G2_G3_G4"]
    return [
        _implementation("TIDE", "oracle_relative", "T_G2",
                        max(v["g2_acc"], v["g2_grad"], v["g2_sum"]), "relative", t["g2"]),
        _implementation("TIDE", "stm_complex_step_relative", "T_G4", v["g4_complex_step"],
                        "relative", t["g4_cs"]),
        _implementation("TIDE", "path_position", "T_G6", _path_max(d["T_G6"], "position_vs_6_state_m"),
                        "m", t["g6_pos"], "6- vs 42/48-state positions, J2 and harmonic cases"),
        _implementation("TIDE", "od_recovery_dr0", "B_G3", _dr0_max(d["B_G3"]), "m", S1_B_G3_DR_M,
                        "BLS-LM and SRIF"),
    ]


def _lrp_rows(d: dict[str, Any]) -> list[dict[str, object]]:
    t = d["thresholds"]
    return [
        _implementation("LRP", "oracle_relative", "L_G3", d["L_G3"]["adaptive_worst"], "relative",
                        t["l_g3_c"], "adaptive-quadrature reference"),
        _implementation("LRP", "stm_complex_step_relative", "L_G4", d["L_G4"]["complex_step"],
                        "relative", t["l_g4_cs"]),
        _implementation("LRP", "path_position", "L_G6", _path_max(d["L_G6"], "position_vs_6_state_m"),
                        "m", t["l_g6_pos"], "6- vs 42/48-state positions, 4 harmonics/tide cases; "
                        f"recorded gate {d['verdicts']['L_G6']}"),
        _implementation("LRP", "od_recovery_dr0", "LB_G3", _dr0_max(d["LB_G3"]), "m",
                        t["lb_g3_dr"], "BLS-LM and SRIF"),
    ]


def _earth_shadow_rows(d: dict[str, Any]) -> list[dict[str, object]]:
    t, a = d["thresholds"], d["E_G3"]["a"]
    pre_ok = a["precondition"] <= t["e_g3a_precondition"]
    g4 = d["E_G4"]
    return [
        _implementation("EARTH_SHADOW", "oracle_absolute", "E_G3(a)", a["worst"], "1", t["e_g3a"],
                        f"illumination fraction vs spherical-geometry oracle; oracle precondition "
                        f"{format_cell(a['precondition'])} vs {format_cell(t['e_g3a_precondition'])}: "
                        f"composite gate {'PASS' if pre_ok else 'FAIL'} as recorded"),
        _implementation("EARTH_SHADOW", "gradient_fd_relative", "E_G4",
                        max(g4["grad_da_conical"], g4["grad_da_no_shadow"], g4["grad_nu"]),
                        "relative", t["e_g4"], "4-point central difference, not complex step"),
        _implementation("EARTH_SHADOW", "path_position", "E_G6", _path_max(d["E_G6"], "position_m"),
                        "m", t["e_g6_pos"], "6- vs 42/48-state positions, 5 cases"),
        _implementation("EARTH_SHADOW", "od_recovery_dr0", "EB_G3", _dr0_max(d["EB_G3"]), "m",
                        t["eb_g3_dr"], "BLS-LM and SRIF"),
    ]


def _srp_light_time_rows(d: dict[str, Any]) -> list[dict[str, object]]:
    t, a, g4 = d["thresholds"], d["LT_G3"]["a"], d["LT_G4"]
    ratio = a["control_min"] / a["worst"]
    floor_ratio = max(float(c["max_on_m"]) / (t["lt_g6_floor_factor"] * float(c["max_off_m"])
                                               + t["lt_g6_floor_add_m"]) for c in d["LT_G6"].values())
    return [
        _implementation("SRP_LIGHT_TIME", "oracle_relative", "LT_G3(a)", a["worst"], "relative",
                        t["lt_g3a"], f"Lorentz oracle; negative-control ratio {format_cell(ratio)} vs "
                        f"{format_cell(t['lt_g3a_control_ratio'])}: composite gate "
                        f"{'PASS' if ratio >= t['lt_g3a_control_ratio'] else 'FAIL'} as recorded"),
        _implementation("SRP_LIGHT_TIME", "gradient_fd_relative", "LT_G4",
                        max(g4["abc"]["pos_conical"], g4["abc"]["pos_no_shadow"], g4["d"]["pos"]),
                        "relative", t["lt_g4_pos"], "position gradients (a) and (d), FD steps as "
                        "predeclared; exploratory step diagnostic attributes the excess to the FD step"),
        _implementation("SRP_LIGHT_TIME", "path_position_ratio", "LT_G6", floor_ratio, "ratio", 1.0,
                        "package-on disagreement / (2 x package-off disagreement + 1e-6 m), worst case"),
        _implementation("SRP_LIGHT_TIME", "od_recovery_dr0", "LTB_G3", _dr0_max(d["LTB_G3"]), "m",
                        t["ltb_g3_dr"], "BLS-LM and SRIF"),
    ]


_IMPLEMENTATION = {"TIDE": _tide_rows, "LRP": _lrp_rows, "EARTH_SHADOW": _earth_shadow_rows,
                   "SRP_LIGHT_TIME": _srp_light_time_rows}


def _orekit_row(term: str) -> dict[str, object]:
    return _row(term, "OREKIT/per_term_fixture", "position_1d", rms=None, maximum=None, unit="m",
                limit=OREKIT_LIMIT_M, status="NOT_ATTEMPTED", reference_change=None,
                scope="Programme oracle Orekit fixture < 1 mm/day per term; no fixture exists "
                      "(WP5.1 D1a-D3 do not contain WP3.2 terms); owner decision D2 A")


def build_rows() -> list[dict[str, object]]:
    """The 52 TERM_* rows in predeclared order: per term A (S5, A2), B, C."""
    s5, a2 = _load("S5"), _load("A2")
    rows: list[dict[str, object]] = []
    for term in TERMS:
        rows += _omission_rows(term, "S5", s5) + _omission_rows(term, "A2", a2)
        rows += _IMPLEMENTATION[term](_load(term))
        rows.append(_orekit_row(term))
    return rows


def render_csv(existing: str, rows: list[dict[str, object]]) -> str:
    """Existing CSV text with its TERM_* lines replaced by ``rows``; other lines kept verbatim."""
    newline = "\r\n" if "\r\n" in existing else "\n"
    kept = [ln for ln in existing.splitlines() if ln and not ln.startswith("TERM_")]
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=COLUMNS, lineterminator="\n")
    writer.writerows([{k: format_cell(v) for k, v in r.items()} for r in rows])
    return newline.join(kept + buf.getvalue().splitlines()) + newline


def _git(*args: str) -> str:
    return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True,
                          check=True).stdout.strip()


def _sha256_lf(path: Path) -> str:
    """SHA-256 of the file with CRLF normalized to LF (the repository's stored bytes)."""
    return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()


def _record(rows: list[dict[str, object]]) -> dict[str, Any]:
    status_counts: dict[str, int] = {}
    for r in rows:
        status_counts[str(r["status"])] = status_counts.get(str(r["status"]), 0) + 1
    return {"study": "F3 WP3.5 error-budget rows", "predeclaration": PRE,
            "commit": _git("rev-parse", "HEAD"), "src_status": _git("status", "--porcelain", "--", "src"),
            "python": platform.python_version(),
            "sources": {k: {"path": _rel(p), "sha256_lf": _sha256_lf(p)} for k, p in SOURCES.items()},
            "budget": _rel(BUDGET), "rows": rows, "row_count": len(rows),
            "status_counts": status_counts}


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--check", action="store_true",
                        help="exit 1 if error_budget.csv differs from a regeneration")
    args = parser.parse_args(argv)
    rows = build_rows()
    with BUDGET.open(encoding="utf-8", newline="") as fh:
        existing = fh.read()
    rendered = render_csv(existing, rows)
    if args.check:
        same = rendered == existing
        print(f"{_rel(BUDGET)}: {'up to date' if same else 'DIFFERS from regeneration'} ({len(rows)} TERM rows)")
        return 0 if same else 1
    with BUDGET.open("w", encoding="utf-8", newline="") as fh:
        fh.write(rendered)
    RECORD.write_text(json.dumps(_record(rows), indent=2) + "\n", encoding="utf-8")
    print(f"wrote {len(rows)} TERM rows to {_rel(BUDGET)} and {_rel(RECORD)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
