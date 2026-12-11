"""The scenario runner samples the ephemeris past the last truth epoch.

Regression for the crash of ``examples/run_scenario_config.py`` (also the desktop
bridge) on the default 4 h scenario with SRIF and hot start: the ephemeris table
ended at the last truth epoch, the estimators' VODE Adams propagation stepped up
to 78 s past it, and ``MoonCenteredEphemeris`` refused the query (10 s margin).
The ``EphemerisCoverageError`` was raised inside the VODE callback and reached the
caller as ``ValueError: Function to integrate must not return a tuple``; in some
runs the callback error was swallowed and the run wrote results anyway.

The oracle is the known truth: observations are noise-free and the estimator uses
the truth's own dynamics. This is a completion and recovery check, not an
accuracy claim. The coverage check in ``lunar_od.ephemeris`` stays unchanged.
"""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pytest

from lunar_od.scenario_config import scenario_config_from_mapping
from tests.slow import slow

_ROOT = Path(__file__).resolve().parents[1]
#: Metres. Noise-free hot-start SRIF ends 1.3e-3 to 1.65 m from the truth on these
#: scenarios (measured 2026-12-11); the first arc starts 173-502 m from it.
#: 10 m is above the first and below the second.
_MAX_FINAL_POSITION_ERROR_M = 10.0


def _runner():
    spec = importlib.util.spec_from_file_location(
        "ephemeris_tail_runner", _ROOT / "examples" / "run_scenario_config.py"
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def _run(tmp_path, measurement_type: str, network: str):
    config = scenario_config_from_mapping({
        "name": f"tail_{measurement_type}_{network}",
        "measurement_type": measurement_type,
        "estimator_type": "srif",
        "start_mode": "hot",
        "network": network,
        "output_dir": str(tmp_path),
    })
    captured = {}

    def keep(final, arcs, t_eval_s, truth, epoch_utc):
        captured.update(arcs=arcs, t_eval_s=t_eval_s)

    result = _runner().run_configured_scenario(config, manifest_dir=tmp_path, artifact_callback=keep)
    return result, captured["arcs"], captured["t_eval_s"]


def _check(result, arcs, t_eval_s) -> None:
    # The scenario is only a regression for the defect if its last arc observes
    # up to the last truth epoch: the estimator then propagates to the span end.
    assert float(arcs[-1].pass_geo.t_s[-1]) == float(t_eval_s[-1])
    assert len(result.arc_results) == len(arcs)
    for arc in result.arc_results:
        assert np.all(np.isfinite(arc.estimated_state))
        assert arc.final_position_error_m < _MAX_FINAL_POSITION_ERROR_M


# A callback error swallowed by the integrator surfaces only as an unraisable
# exception; make it fail the test instead of passing silently.
@pytest.mark.filterwarnings("error::pytest.PytestUnraisableExceptionWarning")
def test_srif_last_arc_reaching_the_span_end_completes(tmp_path):
    result, arcs, t_eval_s = _run(tmp_path, "position", "multi")
    _check(result, arcs, t_eval_s)
    provenance = (tmp_path / "tail_position_multi_run_provenance.json").read_text(encoding="utf-8")
    assert '"ephemeris_tail_s": 3600.0' in provenance


@slow
@pytest.mark.filterwarnings("error::pytest.PytestUnraisableExceptionWarning")
@pytest.mark.parametrize(
    ("measurement_type", "network"),
    [("position", "single"), ("range_rate", "single"), ("range_rate", "multi")],
)
def test_srif_default_scenarios_complete(measurement_type, network, tmp_path):
    _check(*_run(tmp_path, measurement_type, network))
