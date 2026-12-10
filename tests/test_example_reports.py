"""SPICE example reports run to completion from any working directory.

Regression for two defects that stopped these drivers: the ephemeris table ended at the
last truth epoch, so the VODE Adams steps past it raised ``EphemerisCoverageError``, and
the fixture path was relative to a working directory that no longer exists.

The oracle is the known truth: the observations are noise-free and the estimator uses the
truth's own dynamics. This is a completion and recovery check, not an accuracy claim.
``real_visibility_bls_ukf_matrix.py`` has the same correction but is a 7-day manual campaign.
"""

from __future__ import annotations

import csv
import importlib
from pathlib import Path
import shutil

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


def _run_report(script: str, tmp_path, monkeypatch) -> list[dict[str, str]]:
    """Run ``script`` with its repository root moved to ``tmp_path``; return its summary rows."""
    module = importlib.import_module(f"examples.{script}")
    assert module.ROOT == ROOT
    shutil.copytree(ROOT / "fixtures", tmp_path / "repo" / "fixtures")
    monkeypatch.setattr(module, "ROOT", tmp_path / "repo")
    elsewhere = tmp_path / "elsewhere"
    elsewhere.mkdir()
    monkeypatch.chdir(elsewhere)

    module.main()

    assert not any(elsewhere.iterdir())
    (summary,) = (tmp_path / "repo" / "results").glob("*_summary.csv")
    with summary.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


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
