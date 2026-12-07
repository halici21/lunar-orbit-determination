"""WP3.4 track C: the synthetic arc-switch signal against the CW operator, and the detector's behaviour."""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from numpy.testing import assert_allclose

ROOT = Path(__file__).resolve().parents[1]
SCRIPTS = ROOT / "studies" / "phase17" / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import phase_f1_lro_residuals as F1  # noqa: E402
import phase_f2_lro_od as F2  # noqa: E402

from tests import campaign_state  # noqa: E402

# wp3_4_injection reuses F2s-1's detector helpers; importing phase_f2s_lola_arc_structure calls
# phase_f2_lro_od.use_historical_numerics(), which rebinds F2.SOLVER_BACKEND ("legacy") and
# F1.EXACT_EPOCH_STATIONS (False) for the whole process. Undo it right after the import (REQ-SW-004).
_SAVED = {module: campaign_state.snapshot(module) for module in (F1, F2)}
import wp3_4_injection as J  # noqa: E402

for _module, _saved in _SAVED.items():
    campaign_state.restore(_module, _saved)

N = 2.0 * np.pi / 6787.16          # LRO mean motion (rad/s), F2s-1 period
L = 12 * 3600.0
TC = 2.0e5


def _cw_operator(t, x, h):
    """CW left-hand side by 4th-order central differences of the position x(t) (columns x, y, z)."""
    d1 = (x[:-4] - 8 * x[1:-3] + 8 * x[3:-1] - x[4:]) / (12 * h)
    d2 = (-x[:-4] + 16 * x[1:-3] - 30 * x[2:-2] + 16 * x[3:-1] - x[4:]) / (12 * h * h)
    xc = x[2:-2]
    return np.column_stack([d2[:, 0] - 2 * N * d1[:, 1] - 3 * N * N * xc[:, 0],
                            d2[:, 1] + 2 * N * d1[:, 0],
                            d2[:, 2] + N * N * xc[:, 2]])


def test_injection_equals_cw_operator_on_the_displacement():
    h = 5.0
    t = np.arange(TC - 0.7 * L, TC + 0.7 * L, h)
    for kind in ("N", "INPLANE"):
        w, _, _ = J.taper(t, TC, L)
        m, _ = J.mode(t, TC, N, kind)
        fd = _cw_operator(t, 3.0 * w[:, None] * m, h)
        a = J.injection(t, TC, L, 3.0, N, kind)[2:-2]
        # The cosine taper is C1: w'' jumps by (pi/L)^2/2 at both ends, so a stencil (half-width 2h) that
        # straddles an end differs from the analytic one-sided value; those samples are excluded.
        tc = t[2:-2]
        keep = np.abs(np.abs(tc - TC) - 0.5 * L) > 2.5 * h
        # FD truncation ~ h^4 x^(6) ~ (5 s)^4 * 3 m * n^6 ~ 1e-16; the bound is float64 cancellation in d2:
        # 30 * 3 m * eps / (12 h^2) ~ 3e-16 m/s^2 per term, times ~1e3 margin
        assert_allclose(a[keep], fd[keep], rtol=0.0, atol=1e-12)


def test_free_mode_outside_the_taper_has_no_residual():
    t = np.array([TC - 0.6 * L, TC + 0.6 * L, TC + 3 * L])
    for kind in ("N", "INPLANE"):
        assert_allclose(J.injection(t, TC, L, 100.0, N, kind), 0.0, atol=0.0)   # exact: w' = w'' = 0


def test_detector_flags_a_large_switch_and_not_white_noise():
    rng = np.random.default_rng(20261204)
    dt = 30.0
    t = np.arange(0.0, 3.6 * 86400.0, dt)
    noise = rng.normal(0.0, 1e-6, (t.size, 3))
    window = int(round(6787.16 / dt))
    quiet = J.detect(t, noise, window)
    assert not J.detected(quiet, TC, L)
    loud = J.detect(t, noise + J.injection(t, TC, L, 2000.0, N, "N"), window)
    assert J.detected(loud, TC, L)


def test_importing_the_injection_module_leaves_f2_numerics_unchanged(tmp_path, monkeypatch):
    """Order independence: F2's adapter test still passes after this module imported wp3_4_injection."""
    assert F2.SOLVER_BACKEND == _SAVED[F2]["SOLVER_BACKEND"]
    assert F1.EXACT_EPOCH_STATIONS is _SAVED[F1]["EXACT_EPOCH_STATIONS"]
    from tests import test_f2_qualified_adapter as adapter
    adapter.test_new_run_cannot_overwrite_historical_record(tmp_path, monkeypatch)
