"""SPICE example reports run to completion from any working directory.

Regression for three defects that stopped these drivers: the ephemeris table ended at the
last truth epoch, so the VODE Adams steps past it raised ``EphemerisCoverageError``; the
fixture path was relative to a working directory that no longer exists; and the two-way
Doppler drivers unloaded the SPICE kernels before they evaluated two-way residuals, which
need ITRF93 (``StationStateEvaluationError``).

The oracle is the known truth: the observations are noise-free and the estimator uses the
truth's own dynamics. This is a completion and recovery check, not an accuracy claim.
``real_visibility_bls_ukf_matrix.py`` has the same correction but is a 7-day manual campaign.
"""

from __future__ import annotations

import csv
import importlib
from pathlib import Path
import shutil
import sys

import pytest

from lunar_od.spice_loader import load_spice_kernels
from tests.slow import slow

ROOT = Path(__file__).resolve().parents[1]
#: Metres. The reports start up to 128-463 m from the truth and end at most 4.6 m from it
#: (measured 2026-12-10); 50 m is below the first and ten times the second.
MAX_FINAL_POSITION_ERROR_M = 50.0


@pytest.fixture(autouse=True)
def _kernels():
    try:
        load_spice_kernels()
    except FileNotFoundError as exc:
        pytest.skip(f"SPICE kernels not available: {exc}")


def _run_script(script: str, argv: list[str], tmp_path, monkeypatch) -> Path:
    """Run ``script`` with its repository root moved to ``tmp_path``; return its results directory."""
    module = importlib.import_module(f"examples.{script}")
    assert module.ROOT == ROOT
    shutil.copytree(ROOT / "fixtures", tmp_path / "repo" / "fixtures")
    monkeypatch.setattr(module, "ROOT", tmp_path / "repo")
    monkeypatch.setattr(sys, "argv", [f"{script}.py", *argv])
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    module.main()

    assert not any(elsewhere.iterdir())
    return tmp_path / "repo" / "results"


def _read_csv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def _run_report(script: str, tmp_path, monkeypatch) -> list[dict[str, str]]:
    """Run ``script`` without arguments; return the rows of its one summary CSV."""
    (summary,) = _run_script(script, [], tmp_path, monkeypatch).glob("*_summary.csv")
    return _read_csv(summary)


def test_formal_bias_handoff_report_completes(tmp_path, monkeypatch):
    rows = _run_report("formal_bias_handoff_report", tmp_path, monkeypatch)
    assert len(rows) == 6  # 2 start modes x 3 arcs
    assert max(float(row["final_position_error_m"]) for row in rows) < MAX_FINAL_POSITION_ERROR_M


@slow
@pytest.mark.parametrize(
    ("script", "num_rows"),
    [
        ("formal_handoff_report", 18),  # 2 measurement types x 3 start modes x 3 arcs
        ("formal_handoff_process_noise_report", 48),  # 2 x 2 start modes x 4 noise levels x 3 arcs
    ],
)
def test_formal_handoff_reports_complete(script, num_rows, tmp_path, monkeypatch):
    rows = _run_report(script, tmp_path, monkeypatch)
    assert len(rows) == num_rows
    assert max(float(row["final_position_error_m"]) for row in rows) < MAX_FINAL_POSITION_ERROR_M


def test_compare_range_rate_physics_keeps_kernels_for_two_way_residuals(tmp_path, monkeypatch):
    results = _run_script(
        "compare_range_rate_physics", ["--duration-h", "1", "--count-interval-s", "60"], tmp_path, monkeypatch
    )
    (row,) = _read_csv(results / "range_rate_physics_comparison_summary.csv")
    assert int(row["num_observations"]) > 0
    # Noise-free observations evaluated with the model that generated them: identical arithmetic,
    # so the residual is exactly zero (0.0 m/s measured 2026-12-11 at the 4 h default).
    assert float(row["two_way_obs_with_two_way_model_rr_residual_rms_mps"]) == 0.0
    # The geometric model misses the 1.4 m/s two-way difference: about 1e4 sigma measured; 100 is far below it.
    assert float(row["two_way_obs_with_geometric_model_rr_residual_rms_sigma"]) > 100.0


#: Every arc, so that the last one ends at the last truth epoch; with ``EPHEMERIS_TAIL_S = 0`` both
#: drivers below raise ``EphemerisCoverageError`` at 11-16 s past it (measured 2026-12-11).
ALL_ARCS_12H = ["--duration-h", "12", "--max-arcs", "100"]


@slow
def test_quick_two_way_spice_campaign_completes(tmp_path, monkeypatch):
    results = _run_script("quick_two_way_spice_campaign", ALL_ARCS_12H, tmp_path, monkeypatch)
    rows = _read_csv(results / "quick_two_way_spice_summary.csv")
    assert [row["scenario"] for row in rows] == ["Two-way cold", "Two-way hot"]
    assert all(int(row["num_arcs"]) == 7 for row in rows)
    # 1.9 m at most, measured 2026-12-11.
    assert max(float(row["max_final_position_error_m"]) for row in rows) < MAX_FINAL_POSITION_ERROR_M


@slow
def test_two_way_doppler_bls_ukf_comparison_completes(tmp_path, monkeypatch):
    results = _run_script("two_way_doppler_bls_ukf_comparison", ALL_ARCS_12H, tmp_path, monkeypatch)
    (aggregate,) = (results / "two_way_doppler_bls_ukf").glob("*_aggregate.csv")
    rows = {row["estimator_type"]: row for row in _read_csv(aggregate)}
    assert set(rows) == {"bls_lm", "ukf"}
    assert int(rows["bls_lm"]["num_arcs"]) == 7
    # Completion check. Measured 2026-12-11: BLS-LM median 0.033 m, but one arc ends 467 m from the
    # truth; the UKF median is 123 m. Only the BLS-LM median is bounded.
    assert float(rows["bls_lm"]["median_final_position_error_m"]) < MAX_FINAL_POSITION_ERROR_M
