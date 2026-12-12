"""D5 Senaryo preview: the submitted JSON, validation that names its field, and the run identity.

Oracles: the bytes ``prepare_desktop_job`` writes (``submission.json``) and the job it
runs (``job.json``); a hand-written table of the field each validation message is about;
closed-form counts of the planned schedule; and, with the SPICE kernels, the force-model
manifest that a real desktop job writes.
"""
import json
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PyQt5.QtCore import QSettings
from PyQt5.QtWidgets import QApplication, QPlainTextEdit, QWidget

from controllers.scenario_builder_controller import ScenarioBuilderController
from models.scenario_model import ScenarioModel
from services.scenario_execution import SUBMISSION_FILE, prepare_desktop_job
from services.scenario_preview import FIELD_WIDGETS, scenario_preview
from styles.tokens import Status
from widgets.scenario_preview_panel import spice_problem

ROOT = Path(__file__).resolve().parents[1]
# Characters that QTextDocument::toPlainText() rewrites (Qt 5.15 qtextdocument.cpp): no-break
# space, line and paragraph separators, and the two frame markers.
_REWRITTEN = "\u00a0\u2028\u2029\ufdd0\ufdd1"
_APP = None


@pytest.fixture
def app():
    """One QApplication kept alive for the module: a widget without one aborts the process."""
    global _APP
    _APP = QApplication.instance() or QApplication([])
    return _APP


@pytest.fixture
def page(app):
    widget = ScenarioBuilderController()
    widget.resize(1280, 860)
    widget.show()
    app.processEvents()
    yield widget
    widget.close()


def test_preview_is_byte_identical_to_the_submitted_json_and_the_job_runs_it(page, tmp_path):
    probe = QPlainTextEdit()
    probe.setPlainText(_REWRITTEN)
    assert probe.toPlainText() != _REWRITTEN  # why the serializer escapes these characters
    description = f"Işık zamanı ve ğ ş ö ç ü{_REWRITTEN}sonra"
    page._model_to_widgets(replace(page._widgets_to_model(), name="d5_byte_check", description=description,
                                   output_dir=str(tmp_path), estimator_type="srif"))
    page._update_json()
    assert page._widgets_to_model().description == description
    shown = page.jsonPreview.toPlainText()
    job_path, folder, _ = prepare_desktop_job(page._widgets_to_model(), tmp_path)
    assert (folder / SUBMISSION_FILE).read_bytes() == shown.encode("utf-8")
    submitted, job = json.loads(shown), json.loads(job_path.read_text(encoding="utf-8"))
    assert submitted["form"]["description"] == description
    assert submitted["config"] == {key: value for key, value in job["config"].items() if key != "output_dir"}
    assert (submitted["options"], submitted["form"]) == (job["options"], job["form"])


def test_invalid_input_blocks_the_start_button_and_names_its_field(page):
    assert all(isinstance(getattr(page, name), QWidget) for _, name in FIELD_WIDGETS)
    assert page.runScenarioBtn.isEnabled() and page._preview.valid
    page.steps["tracking"].set_expanded(False)
    page.arcDurSpin.setValue(page.arcStrideSpin.value() + 1.0)
    QApplication.processEvents()
    assert not page.runScenarioBtn.isEnabled()
    assert page.preview.pill.property("status") == Status.FAIL.value
    assert "Yay süresi (sa)" in page.preview.pill.text() and "Yay süresi (sa)" in page.run_hint.text()
    assert page.arcDurSpin.property("invalid") is True
    assert page.steps["tracking"].expanded and page.advanced_form.isVisible()
    assert page.jsonPreview.toPlainText() == "" and page._preview.error in page.jsonPreview.placeholderText()
    page.arcDurSpin.setValue(page.arcStrideSpin.value() - 1.0)
    assert page.runScenarioBtn.isEnabled() and page.arcDurSpin.property("invalid") is False
    page.nameEdit.setText("iki kelime")
    assert not page.runScenarioBtn.isEnabled() and page.nameEdit.property("invalid") is True
    assert "Ad" in page.preview.pill.text()


@pytest.mark.parametrize(("change", "widget"), [
    ({"name": "a b"}, "nameEdit"),
    ({"network_name": "dsn"}, "networkCombo"),
    ({"arc_mode": "manual"}, "arcModeCombo"),
    ({"duration_days": 0.0}, "durationSpin"),
    ({"state_step_s": float("nan")}, "stepSpin"),
    ({"arc_duration_h": 0.0}, "arcDurSpin"),
    ({"arc_stride_h": 0.0}, "arcStrideSpin"),
    ({"gap_threshold_s": -1.0}, "gapThreshSpin"),
    ({"arc_duration_h": 7.0, "arc_stride_h": 6.0}, "arcDurSpin"),
    ({"duration_days": 365.0, "state_step_s": 10.0}, "stepSpin"),
    ({"duration_days": 365.0, "arc_duration_h": 0.005, "arc_stride_h": 0.01}, "arcStrideSpin"),
    ({"random_seed": 2**32}, "seedSpin"),
    ({"elevation_mask_deg": 90.0}, "elevMaskSpin"),
    ({"ephemeris_step_s": 0.0}, None),
    ({"min_visibility_samples": 1}, None),
])
def test_each_validation_message_names_the_widget_that_holds_its_value(change, widget):
    preview = scenario_preview(replace(ScenarioModel(), **change))
    assert not preview.valid
    assert preview.error_widget == widget, preview.error


def test_planned_windows_follow_the_runner_grid():
    # 1 d of 600 s samples, 2 h arcs every 6 h: windows start at 0, 6, 12 and 18 h (4 windows);
    # 2 h / 600 s = 12 steps, so a window holds 13 sample times.
    model = replace(ScenarioModel(), duration_days=1.0, state_step_s=600.0, arc_mode="prescribed",
                    arc_duration_h=2.0, arc_stride_h=6.0, max_arcs=3)
    preview = scenario_preview(model)
    assert (preview.planned_windows, preview.window_samples, preview.arc_limit) == (4, 13, 3)
    assert scenario_preview(replace(model, arc_mode="visibility")).planned_windows is None


def test_force_fingerprint_names_the_force_model_only():
    base = scenario_preview(ScenarioModel())
    assert re.fullmatch(r"sha256:[0-9a-f]{64}", base.force_fingerprint)
    other = scenario_preview(replace(ScenarioModel(), estimator_type="ukf", measurement_type="position",
                                     duration_days=3.0, random_seed=7))
    assert other.force_fingerprint == base.force_fingerprint
    assert other.measurement_seed == 7 and other.cold_start_seed != base.cold_start_seed


def test_a_collapsed_step_summarises_its_values(page):
    step = page.steps["estimator"]
    step.set_expanded(False)
    page.estimatorCombo.setCurrentIndex(page.estimatorCombo.findData("ukf"))
    assert step.summary.isVisible() and not step.body.isVisible()
    assert "SR-UKF" in step.summary.text() and page.startModeCombo.currentText() in step.summary.text()
    force = page.steps["force"]
    assert not force.expanded and force.summary.isVisible()
    assert force.summary.text().startswith(", ".join(page._preview.force_on))


def test_only_spice_errors_open_the_settings_panel(page):
    ok = {"checks": [{"name": "Kernel klasörü", "status": "ok", "detail": "C:/kernels"}],
          "kernels": [{"name": "naif0012.tls", "status": "ok", "detail": "5 257 bayt"}]}
    package = {"checks": [{"name": "numba", "status": "error", "detail": "İçe aktarılamadı"},
                          {"name": "SPICE yükleme / örnek epoklar", "status": "pending", "detail": "çalıştırılmadı"}],
               "kernels": []}
    missing = {**ok, "kernels": [{"name": "naif0012.tls", "status": "error", "detail": "Dosya eksik"}]}
    assert spice_problem(None) == spice_problem(ok) == spice_problem(package) == ""
    assert spice_problem(missing) == "naif0012.tls: Dosya eksik"
    two = {**missing, "kernels": missing["kernels"] + [{"name": "pck00011.tpc", "status": "error", "detail": "Dosya boş"}]}
    assert spice_problem(two) == "naif0012.tls: Dosya eksik (2 sorunun ilki; tam liste Ayarlar › Ortam sayfasında)"
    page.preview.set_environment(missing)
    assert page.preview.spice_box.isVisible() and "naif0012.tls" in page.preview.spice_panel.why.text()
    page.preview.set_environment(ok)
    assert not page.preview.spice_box.isVisible() and page.preview.spice_panel is None


def test_the_form_is_locked_while_the_pre_run_check_runs(app, tmp_path, monkeypatch):
    import app as desktop
    from controllers.environment_controller import EnvironmentController
    settings = QSettings(str(tmp_path / "window.ini"), QSettings.IniFormat)
    monkeypatch.setattr(desktop, "QSettings", lambda *args: settings)
    callbacks = []
    monkeypatch.setattr(EnvironmentController, "refresh",
                        lambda self, **kwargs: callbacks.append(kwargs.get("callback")) or True)
    window = desktop.MainWindow()
    try:
        window.navigate("scenario")
        page = window._pages["scenario"]
        page._run_scenario()
        assert callbacks[-1] is not None
        assert not (page.formScroll.isEnabled() or page.importJsonBtn.isEnabled() or page.runScenarioBtn.isEnabled())
        callbacks[-1](False)
        assert page.formScroll.isEnabled() and page.importJsonBtn.isEnabled() and page.runScenarioBtn.isEnabled()
        assert window._active_page == "settings"
        window.navigate("scenario")
        page.preview.settings_button.click()
        assert window._active_page == "settings"
    finally:
        window.close()


def test_a_real_desktop_job_runs_the_previewed_submission_and_force_model(page, tmp_path):
    from lunar_od import spice_loader
    try:
        spice_loader.required_kernel_paths()
    except OSError as exc:
        pytest.skip(f"SPICE kernels unavailable: {exc}")
    model = replace(page._widgets_to_model(), name="d5_real_job", output_dir=str(tmp_path),
                    duration_days=0.5, max_arcs=1, estimator_type="bls_lm")
    page._model_to_widgets(model)
    page._update_json()
    preview, shown = page._preview, page.jsonPreview.toPlainText()
    job_path, folder, _ = prepare_desktop_job(page._widgets_to_model(), tmp_path)
    completed = subprocess.run(
        [sys.executable, "-u", str(ROOT / "desktop_app" / "scenario_job.py"), str(job_path)],
        capture_output=True, text=True, encoding="utf-8", timeout=600, cwd=ROOT,
        env={**os.environ, "PYTHONIOENCODING": "utf-8"})
    assert completed.returncode == 0, completed.stderr[-3000:]
    assert (folder / SUBMISSION_FILE).read_bytes() == shown.encode("utf-8")
    manifest = json.loads((folder / "d5_real_job_force_model_manifest.json").read_text(encoding="utf-8"))
    assert manifest["truth"]["fingerprint"] == preview.force_fingerprint
    payload = manifest["truth"]["canonical_payload"]
    enabled = {key for key, section in payload.items() if isinstance(section, dict) and section.get("enabled")}
    assert enabled == {"lunar_point_mass", "earth_third_body", "sun_third_body"}
    assert preview.force_on == ("Ay noktasal kütle", "Dünya üçüncü cisim", "Güneş üçüncü cisim")
