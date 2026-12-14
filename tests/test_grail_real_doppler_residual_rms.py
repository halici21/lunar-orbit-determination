"""F5 WP5.5 (REQ-DATA-006): GRAIL real two-way Doppler post-fit residuals meet G1 and G2 on >= 2 arcs (L5).

Predeclaration: ``studies/phase17/configs/wp5_5_second_dataset_predeclaration.md`` sections 8, 9 and 11.
The test reads the per-arc residual series that ``studies/phase17/scripts/wp5_5_grail_od.py`` wrote to
``studies/phase17/results/wp5_5_second_dataset.json`` and recomputes, with the predeclared rules and
without kernels or downloaded data:

* G1: post-fit Doppler RMS (observed - computed, m/s, no mean removed) < 1.0e-4 m/s per arc;
* G2: pooled per-pass Ljung-Box p > 0.01 per arc. A pass is one station's intervals in time order; a gap
  > 300 s between the end of one interval and the start of the next starts a new pass; passes with < 60
  intervals leave the test, not the RMS; ``ljung_box_test(max_lag=10, fitted_parameters=0)``; the arc
  statistic is the sum of Q and of the degrees of freedom, p = chi-square tail.

WP5.5 needs both gates on at least two independent arcs (the reader gates R1-R3 are recorded separately in
``wp5_5_reader_gates.json``).
"""
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

import numpy as np
import pytest
from scipy.stats import chi2

from lunar_od.diagnostics import ljung_box_test

ROOT = Path(__file__).resolve().parents[1]
RESULT = ROOT / "studies" / "phase17" / "results" / "wp5_5_second_dataset.json"
COUNT_TIME_S = 10.0
PASS_GAP_S = 300.0
LB_MIN_INTERVALS, LB_MAX_LAG = 60, 10
G1_RMS_MPS, G2_P = 1.0e-4, 0.01
MIN_ARCS = 2


def _arcs() -> dict:
    return json.loads(RESULT.read_text(encoding="utf-8"))["arcs"]


def _passes(series: list) -> list[list[float]]:
    """Post-fit residuals grouped into passes (UTC interval starts; no leap second falls inside an arc day)."""
    by_station: dict[str, list[tuple[datetime, float]]] = {}
    for utc_start, station, _d1, post in series:
        by_station.setdefault(station, []).append((datetime.fromisoformat(utc_start), post))
    out = []
    for rows in by_station.values():
        rows.sort()
        cur = [rows[0]]
        for prev, row in zip(rows, rows[1:]):
            if (row[0] - prev[0]).total_seconds() - COUNT_TIME_S > PASS_GAP_S:
                out.append([v for _, v in cur])
                cur = []
            cur.append(row)
        out.append([v for _, v in cur])
    return out


def _gates(series: list) -> tuple[float, float]:
    rms = float(np.sqrt(np.mean(np.square([row[3] for row in series]))))
    q, dof = 0.0, 0
    for p in _passes(series):
        if len(p) >= LB_MIN_INTERVALS:
            lb = ljung_box_test(p, max_lag=LB_MAX_LAG, fitted_parameters=0)
            q, dof = q + lb.statistic, dof + lb.dof
    return rms, float(chi2.sf(q, dof))


def test_recomputed_gate_values_equal_the_recorded_ones():
    """The recorded RMS and pooled p come from the same series (driver and test agree on the rules)."""
    for arc, rec in _arcs().items():
        if "postfit" not in rec:
            continue
        rms, p = _gates(rec["series"])
        # float64 summation order differs between driver and test: 1e-12 relative
        assert rms == pytest.approx(rec["postfit"]["rms"], rel=1e-12), arc
        assert p == pytest.approx(rec["postfit"]["ljung_box"]["p_value"], rel=1e-9, abs=1e-300), arc


@pytest.mark.xfail(strict=True, reason="WP5.5 G1/G2 FAIL as computed; amendment-log row "
                                       "'2026-12-11 | WP5.5 (G1, G2)'")
def test_grail_real_doppler_residual_rms():
    passing = []
    for arc, rec in _arcs().items():
        if "postfit" not in rec:
            continue
        rms, p = _gates(rec["series"])
        if rms < G1_RMS_MPS and p > G2_P:
            passing.append(arc)
    assert len(passing) >= MIN_ARCS, f"arcs passing G1 and G2: {passing}"
