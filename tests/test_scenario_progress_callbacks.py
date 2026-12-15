"""D4 progress callbacks of the scenario chain only observe the run.

``run_batch_arc_sequence(arc_callback=...)`` and
``run_configured_scenario(stage_callback=..., arc_callback=...)`` feed the desktop
Koşu page (desktop design brief §9.2). The contract: the callbacks see every arc in
order, the stages in order, and a run with callbacks is bit-identical to a run without.
"""
from __future__ import annotations

import contextlib
import math

import numpy as np
import pytest

from lunar_od import propagate_augmented_state, run_batch_arc_sequence
from tests.test_scenarios import _build_position_arc, _synthetic_station

_MU_MOON = 4902.800066e9  # m^3/s^2, the value test_scenarios uses for its synthetic arcs


def _earth(t):
    return np.tile(np.array([384400e3, 0.0, 0.0]), (np.size(np.asarray(t)), 1))


def _sun(t):
    return np.tile(np.array([149.6e9, 0.0, 0.0]), (np.size(np.asarray(t)), 1))


def _two_arcs():
    r0 = 1737.4e3 + 100e3
    x0 = np.array([r0, 30e3, -20e3, -15.0, math.sqrt(_MU_MOON / r0), 4.0])
    t_all_s = np.arange(0.0, 2101.0, 60.0)
    x_aug0 = np.concatenate([x0, np.eye(6).reshape(-1, order="F")])
    truth = propagate_augmented_state(t_all_s, x_aug0, _MU_MOON, 0.0, 0.0, _earth, _sun,
                                      rtol=1e-12, atol=1e-13)[:, :6]
    stations = (_synthetic_station(0.0, 0.0, 0.0), _synthetic_station(0.0, 90.0, 0.0),
                _synthetic_station(45.0, -30.0, 500.0))
    return (_build_position_arc(1, 0, 8, t_all_s, truth, stations),
            _build_position_arc(2, 12, 20, t_all_s, truth, stations))


def _run(arcs, **extra):
    bank = (np.array([40.0, -30.0, 20.0, 0.02, -0.015, 0.01]), np.array([200.0, -160.0, 90.0, 0.08, -0.06, 0.03]))
    return run_batch_arc_sequence(arcs, "position", "formal", "bls_lm", _MU_MOON, 0.0, 0.0, _earth, _sun,
                                  cold_start_bank=bank, label="d4", rtol=1e-12, atol=1e-13, **extra)


def test_arc_callback_sees_every_arc_in_order_and_changes_nothing():
    arcs = _two_arcs()
    seen = []
    observed = _run(arcs, arc_callback=lambda index, count, arc: seen.append((index, count, arc)))
    plain = _run(arcs)
    assert [(index, count) for index, count, _ in seen] == [(0, 2), (1, 2)]
    assert all(arc is result for (_, _, arc), result in zip(seen, observed.arc_results))
    # Bit-identical: the callback runs after the arc is stored and before the formal handoff.
    for with_cb, without in zip(observed.arc_results, plain.arc_results):
        assert np.array_equal(with_cb.estimated_state, without.estimated_state)
        assert np.array_equal(with_cb.posterior_covariance, without.posterior_covariance)
        assert with_cb.stats.final_cost == without.stats.final_cost
        assert with_cb.stop_reason == without.stop_reason


def test_arc_callback_is_refused_with_parallel_arcs():
    with pytest.raises(ValueError, match="parallel"):
        run_batch_arc_sequence((), "position", "cold", "bls_lm", _MU_MOON, 0.0, 0.0, _earth, _sun,
                               parallel=True, arc_callback=lambda *_: None)


def test_runner_reports_stages_in_order_and_hands_the_arc_callback_on(tmp_path):
    from tests.test_r0b_f1_executed_physics import _RunnerHarness, _config, runner
    stages = []

    def on_arc(*_):
        raise AssertionError("the mocked batch never calls it")

    with contextlib.ExitStack() as stack:
        harness = _RunnerHarness(stack, str(tmp_path))
        runner.run_configured_scenario(_config(), manifest_dir=tmp_path,
                                       stage_callback=lambda stage, count: stages.append((stage, count)),
                                       arc_callback=on_arc)
        assert harness.batch_spy.call_args.kwargs["arc_callback"] is on_arc
        # Kernels load after the kernel stage is announced, not before.
        assert harness.spice_load_spy.call_count == 1
    assert stages == [("kernels", None), ("measurements", None), ("solve", 1), ("report", 1)]


def test_runner_without_callbacks_passes_none_to_the_batch(tmp_path):
    from tests.test_r0b_f1_executed_physics import _RunnerHarness, _config, runner
    with contextlib.ExitStack() as stack:
        harness = _RunnerHarness(stack, str(tmp_path))
        runner.run_configured_scenario(_config(), manifest_dir=tmp_path)
        assert harness.batch_spy.call_args.kwargs["arc_callback"] is None
