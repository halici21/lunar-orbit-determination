"""Record-keeping contracts for strict xfails and the verification matrix (L7).

1. Every strict expected failure in ``tests/`` is a known, recorded FAIL: it is listed in
   :data:`STRICT_XFAIL_TRACE` and the trace names an existing row of
   ``docs/assurance/amendment-log.md``.  The rule comes from the F3 phase gate's G6
   criterion ("strict xfails are listed with an amendment row",
   ``studies/phase17/configs/f3_phase_gate_predeclaration.md``); the gate report
   (``docs/validation/f3-phase-gate-2026-12-07.md``) found five strict xfails without a row.
   A strict expected failure is ``pytest.mark.xfail`` with ``strict=True`` (or the
   ``xfail_strict`` ini default) or ``unittest.expectedFailure`` (an unexpected success
   fails the run).  The tests are found by collecting, not by reading source text, because
   several files build their xfail marks inside ``pytest.param`` helpers.
2. Every row of ``docs/assurance/verification-matrix.csv`` has the header's column count.

These tests check records only.  They never change a test outcome, a tolerance or an
xfail's strictness.
"""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[1]
TESTS = ROOT / "tests"
AMENDMENT_LOG = ROOT / "docs" / "assurance" / "amendment-log.md"
VERIFICATION_MATRIX = ROOT / "docs" / "assurance" / "verification-matrix.csv"

_K_G1 = "2026-11-26 | WP3.3 (C_G1, R_G2, K_G1)"
_E_G6_XFAIL = "2026-11-26 | WP3.2 S3 (E_G6-A sonucu ve xfail)"
_L_G6 = "2026-11-21 | WP3.2 S2 (L_G6 kararı)"
_S4 = "2026-11-27 | WP3.2 S4 (LT_G3(a), LT_G4(a), LT_G4(d))"
_EU_M8 = "2026-12-12 | EU M8 (G4, D1–D6)"
_S2B = "2026-12-12 | WP3.2 S2-B (B_G3, B_G5)"

#: pytest node id (exact, or without its ``[param]`` suffix to cover every parameter)
#: -> the amendment-log row ("date | work" cells) that records the FAIL.
STRICT_XFAIL_TRACE: dict[str, str] = {
    "tests/test_wp3_3_integrator_certification.py::test_two_body_10rev_closure": _K_G1,
    "tests/test_wp3_2_earth_shadow.py::test_illumination_matches_the_spherical_cap_oracle":
        "2026-11-25 | WP3.2 S3 (E_G3(a) kararı)",
    "tests/test_wp3_2_earth_shadow.py::test_earth_shadow_stm_matches_repropagation_and_omitting_its_gradient_does_not":
        _E_G6_XFAIL,
    "tests/test_wp3_2_earth_shadow.py::test_six_42_and_48_state_paths_carry_the_same_earth_shadow": _E_G6_XFAIL,
    "tests/test_wp3_2_lunar_radiation.py::test_six_42_and_48_state_paths_carry_the_same_lrp": _L_G6,
    "tests/test_wp3_2_lunar_radiation.py::test_gradient_is_exact_near_the_sun_line": _S2B,
    "tests/test_wp3_2_srp_light_time.py::test_force_law_matches_the_lorentz_transformed_radiation_force": _S4,
    "tests/test_wp3_2_srp_light_time.py::test_gradients_match_finite_differences_of_the_wp3_1_term": _S4,
    "tests/test_wp3_2_srp_light_time.py::test_gradients_composed_with_the_earth_shadow_match_finite_differences": _S4,
    "tests/test_frame_spice_validation.py::SxformInterpolationDiagnostics::"
    "test_production_linear_sxform_interpolation_meets_the_station_state_gate": "2026-12-06 | WP7.3 (T6, TST-03)",
    "tests/test_doppler_model_review.py::R4FourEventDerivativeQualification::"
    "test_p12_richardson_gate_fails_as_computed_at_the_shortest_count_interval":
        "2026-12-06 | WP7.3 (T7, R4-P12 Richardson)",
    "tests/test_wp5_2_gravity_vs_pyshtools.py::test_grail_coefficients_vs_pyshtools_reader":
        "2026-12-09 | WP5.2 (G_COEF)",
    # Rows added 2026-12-09 for the five strict xfails the F3 gate reported without a row.
    "tests/test_external_oracle.py::test_o_l_production_propagator_equals_the_aligned_force_model[D2-50]":
        "2026-12-09 | F7 xfail izi (WP5.1 O_L D2-50)",
    "tests/test_external_oracle.py::test_o_l_production_propagator_equals_the_aligned_force_model[D2-100]":
        "2026-12-09 | F7 xfail izi (WP5.1 O_L D2-100)",
    "tests/test_external_oracle.py::test_o_m3_counted_doppler_agrees_with_orekit_within_1_um_per_s[cd_ssb]":
        "2026-12-09 | F7 xfail izi (WP5.1 O_M3 cd_ssb)",
    "tests/test_assessment_evidence.py::test_est01_six_and_augmented_paths_agree_at_estimator_tolerance[1e-10-1e-11]":
        "2026-12-09 | F7 xfail izi (EST-01 1e-10-1e-11)",
    "tests/test_assessment_evidence.py::test_est01_six_and_augmented_paths_agree_at_estimator_tolerance[1e-08-1e-10]":
        "2026-12-09 | F7 xfail izi (EST-01 1e-08-1e-10)",
    "tests/test_grail_real_doppler_residual_rms.py::test_grail_real_doppler_residual_rms":
        "2026-12-11 | WP5.5 (G1, G2)",
    "tests/test_guard_boundaries.py::test_d1_cholesky_update_at_large_scale": _EU_M8,
    "tests/test_guard_boundaries.py::test_d2_cholesky_update_at_small_scale": _EU_M8,
    "tests/test_guard_boundaries.py::test_d3_cholesky_update_is_not_refused_at_small_scale": _EU_M8,
    "tests/test_guard_boundaries.py::test_d4_cholesky_update_with_a_zero_diagonal": _EU_M8,
    "tests/test_guard_boundaries.py::test_d5_cholesky_update_refuses_non_finite_input": _EU_M8,
    "tests/test_guard_boundaries.py::test_d6_equilibrated_condition_of_a_large_design": _EU_M8,
}

_DUMP_PLUGIN = '''
import json, os
def _strict(item):
    for mark in item.iter_markers(name="xfail"):
        if mark.kwargs.get("strict", item.config.getini("xfail_strict")):
            return "pytest.mark.xfail(strict=True)"
    for owner in (getattr(item, "obj", None), getattr(item, "cls", None)):
        if getattr(owner, "__unittest_expecting_failure__", False):
            return "unittest.expectedFailure"
    return None
def pytest_collection_finish(session):
    rows = {item.nodeid: kind for item in session.items if (kind := _strict(item))}
    with open(os.environ["XFAIL_DUMP"], "w", encoding="utf-8") as handle:
        json.dump(rows, handle, indent=1, sort_keys=True)
'''


def _files_that_can_hold_an_xfail() -> list[str]:
    """Test files whose text names an xfail or expectedFailure (collecting only these keeps the run short)."""
    this = Path(__file__).resolve()
    return sorted(
        str(path.relative_to(ROOT)).replace(os.sep, "/")
        for path in TESTS.rglob("test_*.py")
        if path.resolve() != this
        and re.search(r"xfail|expectedFailure", path.read_text(encoding="utf-8", errors="replace"))
    )


def _collect_strict_xfails(tmp_path: Path) -> dict[str, str]:
    (tmp_path / "xfail_dump_plugin.py").write_text(_DUMP_PLUGIN, encoding="utf-8")
    dump = tmp_path / "strict_xfails.json"
    env = os.environ.copy()
    env.update(PYTHONPATH=str(tmp_path), XFAIL_DUMP=str(dump), LUNAR_OD_RECORD_TESTS="0",
               QT_QPA_PLATFORM="offscreen")
    files = _files_that_can_hold_an_xfail()
    assert files, "no test file names an xfail; the trace check would be vacuous"
    result = subprocess.run([sys.executable, "-m", "pytest", "--collect-only", "-q", "-p", "no:cacheprovider",
                             "-p", "xfail_dump_plugin", *files],
                            cwd=ROOT, env=env, capture_output=True, text=True, timeout=600)
    assert result.returncode == 0 and dump.is_file(), result.stdout[-3000:] + result.stderr[-3000:]
    return json.loads(dump.read_text(encoding="utf-8"))


def _amendment_row_keys() -> list[str]:
    """``"date | work"`` of every amendment-log table row (header and separator excluded)."""
    keys = []
    for line in AMENDMENT_LOG.read_text(encoding="utf-8").splitlines():
        cells = [cell.strip() for cell in line.strip().strip("|").split("|")]
        if line.startswith("|") and len(cells) >= 5 and re.fullmatch(r"\d{4}-\d{2}(-\d{2})?", cells[0]):
            keys.append(f"{cells[0]} | {cells[1]}")
    return keys


def _trace_key(node: str) -> str | None:
    if node in STRICT_XFAIL_TRACE:
        return node
    base = node.split("[", 1)[0]
    return base if base in STRICT_XFAIL_TRACE else None


def test_trace_rows_name_existing_amendment_log_rows():
    keys = _amendment_row_keys()
    assert len(keys) > 50, "amendment-log table not parsed"
    bad = {node: row for node, row in STRICT_XFAIL_TRACE.items() if keys.count(row) != 1}
    assert not bad, f"trace entries whose amendment row is missing or not unique: {json.dumps(bad, indent=1)}"


def test_every_strict_xfail_is_traced_to_an_amendment_row_and_no_trace_is_stale(tmp_path):
    found = _collect_strict_xfails(tmp_path)
    assert found, "collection found no strict xfail; the plugin no longer sees the marks"
    untraced = sorted(node for node in found if _trace_key(node) is None)
    used = {_trace_key(node) for node in found}
    stale = sorted(set(STRICT_XFAIL_TRACE) - used)
    assert not untraced, (f"{len(untraced)} strict xfails without an amendment-log row "
                          f"(add the row, then the STRICT_XFAIL_TRACE entry):\n" + "\n".join(untraced))
    assert not stale, f"STRICT_XFAIL_TRACE entries that match no strict xfail: {stale}"


def test_every_verification_matrix_row_has_the_header_column_count():
    with VERIFICATION_MATRIX.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.reader(handle))
    header = rows[0]
    assert header == ["requirement", "method", "work_package", "evidence", "status", "findings"]
    wrong = {row[0] if row else f"line {n}": len(row) for n, row in enumerate(rows[1:], start=2)
             if len(row) != len(header)}
    assert not wrong, f"rows without {len(header)} columns (quote fields that contain a comma): {wrong}"
