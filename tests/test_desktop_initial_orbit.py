"""D5b desktop: the run's epoch and initial orbit on the Senaryo form and the designer hand-off.

Oracles: the fixture ``fixtures/spice_snapshots.json`` (its elements and its MOON_PA state,
which ``tests/export_python_port_spice_fixtures.m`` made), the unit definitions of NIST
SP 811 (``lunar_od.units``), the scenario config the runner reads
(``scenario_config_from_mapping``), and, with the SPICE kernels, the run provenance that a
real desktop job writes.
"""
import json
import math
import os
import subprocess
import sys
from dataclasses import asdict, replace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import numpy as np
import pytest
from PyQt5.QtCore import QDateTime, QSettings, Qt
from PyQt5.QtWidgets import QApplication, QPushButton

from lunar_od import scenario_config_from_mapping
from lunar_od.constants import R_MOON_M
from lunar_od.initial_orbit import MoonPaOrbit, keplerian_state
from lunar_od.units import km_to_m
from models.scenario_model import ScenarioModel
from services import environment_readiness as readiness
from services.archived_scenario import form_from_mapping
from services.initial_orbit_form import (designer_orbit, fixture_epoch_utc, fixture_initial_orbit,
                                         normalized_initial_conditions, orbit_summary)
from services.scenario_execution import execution_payload, prepare_desktop_job, submission_text
from services.scenario_preview import FIELD_WIDGETS, scenario_preview

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = json.loads((ROOT / "fixtures" / "spice_snapshots.json").read_text(encoding="utf-8"))
EPOCH = "2027-06-01 12:00:00"
_APP = None


@pytest.fixture
def app():
    """One QApplication kept alive for the module: a widget without one aborts the process."""
    global _APP
    _APP = QApplication.instance() or QApplication([])
    return _APP


@pytest.fixture
def page(app):
    from controllers.scenario_builder_controller import ScenarioBuilderController
    widget = ScenarioBuilderController()
    widget.show()
    app.processEvents()
    yield widget
    widget.close()


def _with_orbit(model=None, epoch=EPOCH, orbit=None):
    return replace(model or ScenarioModel(), epoch_utc=epoch, initial_orbit=orbit or fixture_initial_orbit())


def test_designer_elements_convert_to_si_and_radians():
    orbit = designer_orbit(200.0, 0.01, 90.0, 45.0, 180.0, 30.0)
    # NIST SP 811 Table 6 (1 degree = pi/180 rad) and Table 5 (1 km = 1000 m); one rounding
    # each in the constant and the product, so 2**-51 relative.
    assert orbit["semi_major_axis_m"] == pytest.approx(R_MOON_M + 200_000.0, rel=2.0**-51)
    for key, degrees in (("inclination_rad", 90.0), ("raan_rad", 45.0), ("argp_rad", 180.0),
                         ("true_anomaly_rad", 30.0)):
        assert orbit[key] == pytest.approx(degrees * math.pi / 180.0, rel=2.0**-51)
    assert orbit["eccentricity"] == 0.01 and orbit["frame"] == "MOON_PA_DE440"
    assert "MOON_PA_DE440 · a = 1937.400 km · e = 0.0100 · i = 90.000°" in orbit_summary(orbit)


def test_a_designer_orbit_through_the_moon_is_refused_in_turkish():
    # a - R = 50 km with e = 0.9: periapsis 1787.4 km * 0.1 is far inside the Moon.
    with pytest.raises(ValueError, match="^Başlangıç yörüngesi: .*periapsis"):
        designer_orbit(50.0, 0.9, 90.0, 0.0, 0.0, 0.0)


def test_fixture_elements_give_the_fixture_body_fixed_state():
    orbit = MoonPaOrbit(**fixture_initial_orbit())
    state = keplerian_state(orbit, FIXTURE["constants"]["mu_moon_km3_s2"] * km_to_m(1.0) ** 3)
    initial = FIXTURE["initial_state"]
    # MATLAB made the fixture from the same elements and GM: equal to float64 round-off of a
    # 1.8e6 m position (1e-6 m) and a 1.6e3 m/s velocity (1e-9 m/s).
    np.testing.assert_allclose(state[:3], initial["r_moon_pa_m"], rtol=0.0, atol=1e-6)
    np.testing.assert_allclose(state[3:], initial["v_moon_pa_mps"], rtol=0.0, atol=1e-9)
    assert fixture_epoch_utc() == FIXTURE["epoch_utc"]


def test_a_form_without_initial_conditions_submits_the_same_config_as_before():
    config, _ = execution_payload(ScenarioModel())
    assert "epoch_utc" not in config and "initial_orbit_moon_pa" not in config
    assert scenario_config_from_mapping(config).initial_orbit_moon_pa is None


def test_a_form_with_initial_conditions_submits_them_to_the_runner():
    model = _with_orbit()
    config, _ = execution_payload(model)
    assert config["epoch_utc"] == EPOCH and config["initial_orbit_moon_pa"] == fixture_initial_orbit()
    parsed = scenario_config_from_mapping(config)
    assert parsed.epoch_utc == EPOCH and parsed.initial_orbit_moon_pa == MoonPaOrbit(**fixture_initial_orbit())
    assert json.loads(submission_text(model))["form"]["initial_orbit"] == fixture_initial_orbit()


@pytest.mark.parametrize("change, message, widget", [
    (dict(initial_orbit=None), "Epok ve başlangıç yörüngesi birlikte", "nameEdit"),
    (dict(epoch_utc="2027-02-30 00:00:00"), "Epok (UTC): epoch_utc", "epochEdit"),
    (dict(initial_orbit={"semi_major_axis_m": 1.0}), "Başlangıç yörüngesi: ", "initial_value"),
])
def test_invalid_initial_conditions_are_refused_and_name_their_field(change, message, widget):
    model = replace(_with_orbit(), **change)
    with pytest.raises(ValueError, match=message.replace("(", r"\(").replace(")", r"\)")):
        execution_payload(model)
    preview = scenario_preview(model)
    assert not preview.valid
    if widget != "nameEdit":  # the half-set pair names no single widget
        assert preview.error_widget == widget


def test_archived_forms_from_before_d5b_load_with_the_fixture():
    form = asdict(ScenarioModel())
    for key in ("epoch_utc", "initial_orbit"):
        form.pop(key)
    model = form_from_mapping(form)
    assert model.epoch_utc is None and model.initial_orbit is None
    form = asdict(_with_orbit())
    assert form_from_mapping(form) == _with_orbit()


def test_editing_the_epoch_takes_the_fixture_orbit_and_the_fixture_button_resets(page, app):
    value = QDateTime.fromString(EPOCH, "yyyy-MM-dd HH:mm:ss")
    value.setTimeSpec(Qt.UTC)
    page.epochEdit.setDateTime(value)
    app.processEvents()
    model = page._widgets_to_model()
    assert model.epoch_utc == EPOCH and model.initial_orbit == fixture_initial_orbit()
    assert page._preview.valid and json.loads(page.jsonPreview.toPlainText())["config"]["epoch_utc"] == EPOCH
    assert "MOON_PA_DE440" in page.initial_value.text() and page.fixtureOrbitButton.isEnabled()
    page.fixtureOrbitButton.click()
    model = page._widgets_to_model()
    assert model.epoch_utc is None and model.initial_orbit is None
    assert page.epochEdit.dateTime().toString("yyyy-MM-dd HH:mm:ss") == fixture_epoch_utc()
    assert "epoch_utc" not in json.loads(page.jsonPreview.toPlainText())["config"]
    assert not page.fixtureOrbitButton.isEnabled()


def test_a_sent_orbit_keeps_the_form_epoch_and_a_locked_form_refuses_it(page):
    orbit = designer_orbit(500.0, 0.05, 60.0, 10.0, 20.0, 30.0)
    assert page.set_initial_orbit(orbit)
    model = page._widgets_to_model()
    assert model.initial_orbit == orbit and model.epoch_utc == fixture_epoch_utc()
    second = designer_orbit(300.0, 0.0, 90.0, 0.0, 0.0, 0.0)
    page._set_env_pending(True)
    try:
        assert not page.set_initial_orbit(second)
        assert page._widgets_to_model().initial_orbit == orbit
    finally:
        page._set_env_pending(False)


def test_the_designer_sends_its_elements_to_the_scenario_page(tmp_path, monkeypatch, app):
    import app as desktop
    from controllers.environment_controller import EnvironmentController
    settings = QSettings(str(tmp_path / "window.ini"), QSettings.IniFormat)
    monkeypatch.setattr(desktop, "QSettings", lambda *args: settings)
    monkeypatch.setattr(EnvironmentController, "refresh", lambda *args, **kwargs: True)
    window = desktop.MainWindow()
    try:
        window.navigate("orbit_designer")
        designer = window._pages["visibility"].track._orbit_designer
        for key, value in (("alt_km", 400.0), ("e", 0.02), ("inc_deg", 85.0), ("raan_deg", 30.0),
                           ("argp_deg", 90.0), ("nu0_deg", 0.0)):
            designer._spins[key].setValue(value)
        designer.findChild(QPushButton, "sendOrbitToScenarioButton").click()
        app.processEvents()
        assert window._active_page == "scenario"
        model = window._pages["scenario"]._widgets_to_model()
        assert model.initial_orbit == designer_orbit(400.0, 0.02, 85.0, 30.0, 90.0, 0.0)
        assert model.epoch_utc == fixture_epoch_utc()
        assert designer._send_status.text() == "Senaryoya gönderildi."
    finally:
        window.close()
        app.processEvents()


def test_the_pre_run_check_samples_the_form_epoch(tmp_path, monkeypatch):
    import spiceypy as spice
    epochs = []
    monkeypatch.setattr(spice, "str2et", lambda epoch: epochs.append(epoch) or 0.0)
    for name in ("spkezr", "sxform", "pxform"):
        monkeypatch.setattr(spice, name, lambda *args: None)
    monkeypatch.setattr(spice, "kclear", lambda: None)
    report = readiness._check_spice({"load_spice_kernels": lambda path: None}, tmp_path, 1.0, 600.0, 3600.0, EPOCH)
    assert epochs == [EPOCH] and f"UTC {EPOCH}" in report["detail"]
    readiness._check_spice({"load_spice_kernels": lambda path: None}, tmp_path, 1.0, 600.0, 3600.0)
    assert epochs[-1] == FIXTURE["epoch_utc"]


def test_a_real_desktop_job_starts_from_the_sent_orbit(tmp_path):
    from lunar_od import spice_loader
    spice_loader.required_kernel_paths()  # kernel-backed: fails, not skips, without kernels
    orbit = designer_orbit(150.0, 0.01, 88.0, 15.0, 40.0, 10.0)
    model = replace(_with_orbit(orbit=orbit), name="d5b_real_job", output_dir=str(tmp_path),
                    duration_days=0.25, max_arcs=1, estimator_type="bls_lm")
    job_path, folder, _ = prepare_desktop_job(model, tmp_path)
    completed = subprocess.run(
        [sys.executable, "-u", str(ROOT / "desktop_app" / "scenario_job.py"), str(job_path)],
        capture_output=True, text=True, encoding="utf-8", timeout=600, cwd=ROOT,
        env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    assert completed.returncode == 0, completed.stderr[-3000:]
    provenance = next(folder.rglob("d5b_real_job_run_provenance.json"))
    options = json.loads(provenance.read_text(encoding="utf-8"))["run_options"]
    assert options["initial_state_source"] == "initial_orbit_moon_pa"
    import spiceypy as spice

    from tests import spice_pool
    saved = spice_pool.snapshot()
    spice_loader.load_spice_kernels()
    try:  # back to the body-fixed frame with SPICE's own inverse state transformation
        pa_state = np.asarray(spice.sxform("J2000", "MOON_PA_DE440", spice.str2et(EPOCH))) @ np.asarray(
            options["initial_state_mci_j2000_m_mps"])
    finally:
        spice_pool.restore(saved)
    # The position of a conic does not depend on GM: equal to the elements' position within
    # float64 round-off of the 6x6 product on a 1.9e6 m vector (1e-6 m).
    expected = keplerian_state(MoonPaOrbit(**orbit), 1.0)
    np.testing.assert_allclose(pa_state[:3], expected[:3], rtol=0.0, atol=1e-6)
    # Vis-viva, v^2 = GM (2/r - 1/a) (vis-viva equation, `vallado_2013`), with the lunar GM of either
    # DE kernel: gm_de431 and gm_de440 differ by 1.1e-8 relative, so 1e-7 covers the choice.
    r = np.linalg.norm(pa_state[:3])
    gm = FIXTURE["constants"]["mu_moon_km3_s2"] * km_to_m(1.0) ** 3
    assert np.dot(pa_state[3:], pa_state[3:]) == pytest.approx(
        gm * (2.0 / r - 1.0 / orbit["semi_major_axis_m"]), rel=1e-7)


def test_an_opened_form_with_a_malformed_orbit_is_invalid_and_the_page_stays_usable(page, app):
    # Review finding (D5b): the preview summarized the raw dict and raised KeyError in a Qt slot.
    model = replace(page._widgets_to_model(), epoch_utc=EPOCH, initial_orbit={"frame": "MOON_PA_DE440"})
    preview = scenario_preview(model)
    assert not preview.valid and preview.initial_orbit is None and preview.error_widget == "initial_value"
    page._model_to_widgets(model)
    page._update_json()
    page.seedSpin.setValue(page.seedSpin.value() + 1)
    app.processEvents()
    assert not page.runScenarioBtn.isEnabled() and "MCI J2000" in page.initial_value.text()


@pytest.mark.parametrize("epoch", ["1999-12-31 23:59:59", "2125-01-01 00:00:00", "2016-12-31 23:59:60",
                                   "2027-06-01 12:00:00.5"])
def test_an_epoch_the_edit_cannot_show_is_refused(epoch):
    # Review finding (D5b): the edit (2000 to 2124, whole seconds) showed another epoch than the model's.
    model = _with_orbit(epoch=epoch)
    with pytest.raises(ValueError, match=r"^Epok \(UTC\): form 2000-01-01 00:00:00 ile 2124-12-31 23:59:59"):
        execution_payload(model)
    assert scenario_preview(model).error_widget == "epochEdit"
    assert normalized_initial_conditions("2027-06-01T12:00:00", fixture_initial_orbit())[0] == "2027-06-01T12:00:00"
