"""D5b: a scenario's own epoch and initial orbit (``lunar_od.initial_orbit``).

The orbit is Keplerian elements of the state in a rotating lunar principal-axes frame at
the epoch, the convention of ``fixtures/spice_snapshots.json`` (exported by
``tests/export_python_port_spice_fixtures.m``). Oracles: the fixture's own elements,
principal-axes state, ``sxform`` matrix and MCI J2000 state; SPICE ``conics``; and the
scenario runner with its boundaries stubbed (``tests/test_r0b_f1_executed_physics``).
"""
from __future__ import annotations

import contextlib
import json
import math
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest

from lunar_od.initial_orbit import (
    MoonPaOrbit,
    initial_orbit_from_mapping,
    initial_state_mci_j2000,
    keplerian_state,
    validate_epoch_utc,
)
from lunar_od.scenario_config import (
    ScenarioConfig,
    load_scenario_config_json,
    scenario_config_from_mapping,
    write_normalized_scenario_config,
)

_FIXTURE = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "spice_snapshots.json")
                      .read_text(encoding="utf-8"))
_INITIAL = _FIXTURE["initial_state"]
_BASE = {"name": "d5b", "measurement_type": "range_rate", "estimator_type": "bls_lm",
         "start_mode": "cold", "network": "multi"}


def _fixture_orbit(frame: str = "MOON_PA_DE421") -> MoonPaOrbit:
    elements = _INITIAL["orbit"]
    return MoonPaOrbit(_INITIAL["semi_major_axis_m"], elements["ecc"], elements["inc_rad"],
                       elements["raan_rad"], elements["argp_rad"], elements["nu_rad"], frame)


def _orbit_mapping(**changes) -> dict:
    orbit = {"semi_major_axis_m": 1_937_400.0, "eccentricity": 0.05, "inclination_rad": 1.2,
             "raan_rad": 0.4, "argp_rad": -0.3, "true_anomaly_rad": 2.0}
    return {**orbit, **changes}


def test_fixture_elements_give_the_fixture_state_through_its_own_sxform():
    state_pa = keplerian_state(_fixture_orbit(), _INITIAL["mu_moon_m3_s2"])
    expected_pa = np.r_[_INITIAL["r_moon_pa_m"], _INITIAL["v_moon_pa_mps"]]
    # Same formula and float64 inputs as the MATLAB export; round-off of |r| ~ 1.8e6 m and
    # |v| ~ 1.6e3 m/s at a few ulp.
    np.testing.assert_allclose(state_pa[:3], expected_pa[:3], rtol=0, atol=1e-9)
    np.testing.assert_allclose(state_pa[3:], expected_pa[3:], rtol=0, atol=1e-12)
    transform = np.asarray(_FIXTURE["transforms"]["moon_pa_to_j2000_sxform"])
    # The fixture state is the sxform image (rotation AND rate): measured 3.6e-15 m/s apart.
    np.testing.assert_allclose(transform @ state_pa, _INITIAL["state_mci_j2000_m_mps"], rtol=0, atol=1e-9)
    rotation_only = np.r_[transform[:3, :3] @ state_pa[:3], transform[:3, :3] @ state_pa[3:]]
    assert np.abs(rotation_only - _INITIAL["state_mci_j2000_m_mps"]).max() > 1.0  # 4.8 m/s without the rate


def test_keplerian_state_agrees_with_spice_conics():
    import spiceypy as spice

    rng = np.random.default_rng(20261214)
    mu = 4.9028e12  # m^3/s^2; any positive GM, the same one goes to both sides
    checked = 0
    while checked < 300:
        a, e = rng.uniform(1.8e6, 2.0e7), rng.uniform(0.0, 0.95)
        if a * (1.0 - e) <= 1.75e6:
            continue
        orbit = MoonPaOrbit(a, e, rng.uniform(0.0, math.pi), rng.uniform(-7, 7), rng.uniform(-7, 7),
                            rng.uniform(-7, 7))
        nu = orbit.true_anomaly_rad
        eccentric = 2.0 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
        mean = eccentric - e * math.sin(eccentric)
        expected = np.asarray(spice.conics([a * (1 - e), e, orbit.inclination_rad, orbit.raan_rad,
                                            orbit.argp_rad, mean, 0.0, mu], 0.0))
        state = keplerian_state(orbit, mu)
        # conics solves Kepler's equation back from the mean anomaly; measured worst 1.4e-12
        # relative for e <= 0.95 (float64 round-off amplified near periapsis of eccentric orbits).
        np.testing.assert_allclose(state[:3], expected[:3], rtol=0, atol=1e-10 * np.linalg.norm(expected[:3]))
        np.testing.assert_allclose(state[3:], expected[3:], rtol=0, atol=1e-10 * np.linalg.norm(expected[3:]))
        checked += 1


@pytest.mark.parametrize(("changes", "message"), [
    ({"eccentricity": 1.0}, "elliptic"),
    ({"eccentricity": -0.1}, "elliptic"),
    ({"semi_major_axis_m": 1_800_000.0, "eccentricity": 0.05}, "inside the Moon"),
    ({"inclination_rad": 3.2}, r"\[0, pi\]"),
    ({"raan_rad": float("nan")}, "finite"),
    ({"argp_rad": True}, "finite"),
    ({"frame": "MOON_PA"}, "frame"),
])
def test_an_impossible_or_ambiguous_orbit_is_refused(changes, message):
    with pytest.raises(ValueError, match=message):
        initial_orbit_from_mapping(_orbit_mapping(**changes))


def test_orbit_objects_need_every_element_and_no_other_key():
    with pytest.raises(ValueError, match="missing"):
        initial_orbit_from_mapping({k: v for k, v in _orbit_mapping().items() if k != "raan_rad"})
    with pytest.raises(ValueError, match="unknown"):
        initial_orbit_from_mapping(_orbit_mapping(altitude_m=1.0))
    with pytest.raises(ValueError, match="object or null"):
        initial_orbit_from_mapping([1, 2, 3])
    assert initial_orbit_from_mapping(None) is None


@pytest.mark.parametrize("epoch", ["2027-03-02 23:32:37", "2027-03-02T23:32:37.250", "2016-12-31 23:59:60"])
def test_utc_epochs_in_the_str2et_form_are_kept_unchanged(epoch):
    assert validate_epoch_utc(epoch) == epoch


@pytest.mark.parametrize("epoch", ["2027-02-30 00:00:00", "2027-03-02", "02.03.2027 23:32", "2027-03-02 24:00:00",
                                   " 2027-03-02 23:32:37", 20270302])
def test_other_epoch_texts_are_refused(epoch):
    with pytest.raises(ValueError, match="epoch_utc"):
        validate_epoch_utc(epoch)


@pytest.mark.parametrize("extra", [{"epoch_utc": "2027-03-02 23:32:37"},
                                   {"initial_orbit_moon_pa": _orbit_mapping()}])
def test_epoch_and_orbit_come_together_or_not_at_all(extra):
    with pytest.raises(ValueError, match="together"):
        scenario_config_from_mapping({**_BASE, **extra})


def test_a_scenario_file_with_an_orbit_round_trips(tmp_path):
    config = scenario_config_from_mapping({**_BASE, "epoch_utc": "2027-03-05T00:00:00",
                                           "initial_orbit_moon_pa": _orbit_mapping(frame="MOON_PA_DE421")})
    path = write_normalized_scenario_config(config, tmp_path / "d5b.json")
    assert load_scenario_config_json(path) == config
    assert json.loads(path.read_text(encoding="utf-8"))["initial_orbit_moon_pa"]["frame"] == "MOON_PA_DE421"
    plain = scenario_config_from_mapping(_BASE)
    assert plain.epoch_utc is None and plain.initial_orbit_moon_pa is None


def _harness_run(tmp_path, config, sxform=None):
    from tests.test_r0b_f1_executed_physics import _FIXTURE as HARNESS_FIXTURE, _RunnerHarness, runner
    with contextlib.ExitStack() as stack:
        harness = _RunnerHarness(stack, str(tmp_path))
        stub = sys.modules["spiceypy"]
        stub.str2et = lambda text: 1000.0 if text == config.epoch_utc else 0.0
        if sxform is not None:
            stub.sxform = sxform
        runner.run_configured_scenario(config, manifest_dir=tmp_path)
    provenance = json.loads((tmp_path / f"{config.name}_run_provenance.json").read_text(encoding="utf-8"))
    return harness, provenance["run_options"], HARNESS_FIXTURE


def test_runner_without_an_orbit_uses_the_fixture_epoch_and_state(tmp_path):
    harness, options, fixture = _harness_run(tmp_path, scenario_config_from_mapping(_BASE))
    x0 = harness.truth_spy.call_args.args[1]
    assert np.array_equal(x0, np.asarray(fixture["initial_state"]["state_mci_j2000_m_mps"], dtype=float))
    assert options["epoch_utc"] == fixture["epoch_utc"]
    assert options["initial_state_source"] == "fixtures/spice_snapshots.json"
    assert options["initial_state_mci_j2000_m_mps"] == list(x0)


def test_runner_turns_the_scenario_orbit_into_the_truth_state(tmp_path):
    transform = np.asarray(_FIXTURE["transforms"]["moon_pa_to_j2000_sxform"])
    calls = []

    def sxform(source, target, et):
        calls.append((source, target, et))
        return transform

    config = scenario_config_from_mapping({**_BASE, "epoch_utc": "2027-03-05 00:00:00",
                                           "initial_orbit_moon_pa": _orbit_mapping()})
    harness, options, _ = _harness_run(tmp_path, config, sxform)
    truth_args = harness.truth_spy.call_args.args
    assert calls == [("MOON_PA_DE440", "J2000", 1000.0)]  # the frame named by the orbit, at the epoch's ET
    # Truth GM (argument 2) converts the elements: the same bits as the dynamics use.
    expected = transform @ keplerian_state(config.initial_orbit_moon_pa, truth_args[2])
    assert np.array_equal(truth_args[1], expected)
    assert options["epoch_utc"] == "2027-03-05 00:00:00"
    assert options["initial_state_source"] == "initial_orbit_moon_pa"
    assert options["initial_state_mci_j2000_m_mps"] == list(expected)


def test_runner_refuses_half_initial_conditions_before_reading_the_fixture(tmp_path):
    from tests.test_r0b_f1_executed_physics import _RunnerHarness, runner
    config = replace(scenario_config_from_mapping(_BASE), epoch_utc="2027-03-05 00:00:00")
    assert isinstance(config, ScenarioConfig)
    with contextlib.ExitStack() as stack:
        harness = _RunnerHarness(stack, str(tmp_path))
        with pytest.raises(ValueError, match="together"):
            runner.run_configured_scenario(config, manifest_dir=tmp_path)
        assert harness.fixture_reads == 0 and harness.spice_load_spy.call_count == 0


def test_the_de421_frame_at_the_fixture_epoch_reproduces_the_fixture_state():
    import spiceypy as spice

    from lunar_od.spice_loader import load_spice_kernels
    from tests import spice_pool
    saved = spice_pool.snapshot()
    load_spice_kernels()
    try:
        et = spice.str2et(_FIXTURE["epoch_utc"])
        state = initial_state_mci_j2000(_fixture_orbit("MOON_PA_DE421"), et, _INITIAL["mu_moon_m3_s2"])
        de440 = initial_state_mci_j2000(_fixture_orbit("MOON_PA_DE440"), et, _INITIAL["mu_moon_m3_s2"])
    finally:
        spice_pool.restore(saved)
    # Same leapseconds and DE421 orientation kernel as the MATLAB export: measured 0.0 m and
    # 3.6e-15 m/s apart, so the bound is float64 round-off of a 6x6 product.
    np.testing.assert_allclose(state[:3], _INITIAL["state_mci_j2000_m_mps"][:3], rtol=0, atol=1e-6)
    np.testing.assert_allclose(state[3:], _INITIAL["state_mci_j2000_m_mps"][3:], rtol=0, atol=1e-9)
    # The DE440 realization moves the same elements by about 1.25 m (measured 2026-12-14).
    assert 0.1 < np.abs(de440[:3] - state[:3]).max() < 10.0
