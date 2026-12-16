"""D5 Senaryo preview: the submitted JSON, validation that names its field, and the run identity.

Oracles: the bytes ``prepare_desktop_job`` writes (``submission.json``) and the job it
runs (``job.json``); a hand-written table of the field each validation message is about;
closed-form counts of the planned schedule on the runner's grid (its expression is read
from the byte-preserved runner); the page geometry for the keyboard order; and, with the
SPICE kernels, the force-model manifest that a real desktop job writes.
"""
import itertools
import json
import os
import re
import subprocess
import sys
from dataclasses import replace
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

import pytest
from PyQt5.QtCore import QPoint, QRect, QSettings, Qt
from PyQt5.QtWidgets import QAbstractSpinBox, QApplication, QPlainTextEdit, QScrollArea, QWidget

from controllers.scenario_builder_controller import ScenarioBuilderController
from models.scenario_model import ScenarioModel
from services.archived_scenario import ArchivedScenario
from services.scenario_execution import SUBMISSION_FILE, execution_payload, prepare_desktop_job
from services.scenario_preview import FIELD_WIDGETS, scenario_preview
from styles.tokens import Status
from widgets.scenario_preview_panel import plan_summary, spice_problem

ROOT = Path(__file__).resolve().parents[1]
#: The time grid of run_configured_scenario, as the byte-preserved runner writes it.
_RUNNER_GRID = ("t_eval_s = np.arange(0.0, config.duration_h * 3600.0 + config.sample_step_s, "
                "config.sample_step_s)")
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
    # 2499.84 h / 0.01 h = 249 984 windows by duration, but the 3599 s grid ends at
    # 2501 × 3599 s = 9 001 099 s, and 9 001 099 s / 36 s = 250 030.5 > 250 000.
    ({"duration_days": 104.16, "state_step_s": 3599.0, "arc_duration_h": 0.01, "arc_stride_h": 0.01},
     "arcStrideSpin"),
    # 0.5 h windows of 600 s samples hold 4 samples, below the 6 an arc needs.
    ({"arc_duration_h": 0.5, "arc_stride_h": 1.0}, "arcDurSpin"),
    # The runner grid of 0.1 d in 600 s steps ends at 9000 s (2.5 h); a 3 h window does not fit.
    ({"duration_days": 0.1, "arc_duration_h": 3.0, "arc_stride_h": 3.0}, "arcDurSpin"),
    ({"start_mode": "sqrt_formal", "estimator_type": "bls_lm"}, "startModeCombo"),
    ({"range_rate_physics": "two_way_counted_doppler", "measurement_type": "position"}, "rrPhysicsCombo"),
    ({"estimator_type": "ukf", "measurement_type": "position", "apply_light_time": True}, "lightTimeCheck"),
    ({"description": "a\ud800b"}, "descEdit"),
    ({"output_dir": "results\udc80"}, "outputDirEdit"),
    ({"ephemeris_step_s": 0.0}, None),
    ({"min_visibility_samples": 1}, None),
])
def test_each_validation_message_names_the_widget_that_holds_its_value(change, widget):
    preview = scenario_preview(replace(ScenarioModel(), **change))
    assert not preview.valid
    assert preview.error_widget == widget, preview.error


def test_every_choice_the_form_offers_gives_a_valid_preview_or_names_a_field(page):
    """Every combination of the choices that decide validity (144 forms)."""
    names = ("measTypeCombo", "rrPhysicsCombo", "estimatorCombo", "startModeCombo")
    combos = [getattr(page, name) for name in names]
    page._updating_from_model = True  # one preview per combination, not one per choice
    unnamed, invalid = [], 0
    for indices in itertools.product(*(range(combo.count()) for combo in combos)):
        for combo, index in zip(combos, indices):
            combo.setCurrentIndex(index)
        for light, stellar in ((False, False), (True, False), (True, True)):
            page.lightTimeCheck.setChecked(light)
            page.stellarCheck.setChecked(stellar)
            preview = scenario_preview(page._widgets_to_model())
            invalid += not preview.valid
            if not preview.valid and preview.error_widget is None:
                unnamed.append(preview.error)
    assert invalid > 0 and unnamed == []


def test_the_window_limit_uses_the_runner_grid_before_any_plan_is_built():
    model = replace(ScenarioModel(), duration_days=104.16, state_step_s=3599.0,
                    arc_duration_h=0.01, arc_stride_h=0.01)
    with pytest.raises(ValueError, match="^Planlı pencere sayısı"):
        execution_payload(model)  # the job is refused too, not only the preview


def test_planned_windows_follow_the_runner_grid():
    assert _RUNNER_GRID in (ROOT / "examples" / "run_scenario_config.py").read_text(encoding="utf-8")
    # 1 d of 600 s samples, 2 h arcs every 6 h: windows start at 0, 6, 12 and 18 h (4 windows);
    # 2 h / 600 s = 12 steps, so a window holds 13 sample times.
    model = replace(ScenarioModel(), duration_days=1.0, state_step_s=600.0, arc_mode="prescribed",
                    arc_duration_h=2.0, arc_stride_h=6.0, max_arcs=3)
    preview = scenario_preview(model)
    assert (preview.planned_windows, preview.window_samples, preview.arc_limit) == (4, 13, 3)
    assert scenario_preview(replace(model, arc_mode="visibility")).planned_windows is None
    # 1 d of 700 s samples: the runner's grid ends at 124 × 700 s = 86 800 s, past the day.
    # 1 h arcs every 1.1 h (3960 s): the 22nd window, 21 × 3960 s = 83 160 s to 86 760 s, fits
    # only on that grid (21 windows on a grid that stops at 86 400 s). A window that starts on a
    # sample holds 0, 700, …, 3500 s: 6 samples.
    longer = replace(model, state_step_s=700.0, arc_duration_h=1.0, arc_stride_h=1.1, max_arcs=None)
    assert (scenario_preview(longer).planned_windows, scenario_preview(longer).window_samples) == (22, 6)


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
        page.load_archived(_archived("arsiv_kosu"))
        assert page.nameEdit.text() == "arsiv_kosu" and page.restore_draft_button.isVisibleTo(page)
        page._run_scenario()
        assert callbacks[-1] is not None
        locked = (page.formScroll, page.importJsonBtn, page.runScenarioBtn, page.restore_draft_button)
        assert not any(widget.isEnabled() for widget in locked)
        submitted = page._widgets_to_model()
        page.load_archived(_archived("baska_kosu"))  # Arşiv › Ayarları düzenle while the check runs
        page.restore_previous_draft()
        assert page._widgets_to_model() == submitted and "form kilitli" in window._status_lbl.text()
        callbacks[-1](False)
        assert all(widget.isEnabled() for widget in locked)
        assert window._active_page == "settings"
        page.restore_previous_draft()
        assert page.nameEdit.text() == ScenarioModel().name
        window.navigate("scenario")
        page.preview.settings_button.click()
        assert window._active_page == "settings"
    finally:
        window.close()


def _archived(name, **changes):
    return ArchivedScenario(replace(ScenarioModel(), name=name, **changes),
                            {"run_id": name, "result_path": f"{name}.csv"}, ())


def _shown_whole(widget: QWidget) -> bool:
    """Whether every ancestor's rectangle holds the full height of ``widget`` on the screen.

    Height only: the offscreen test platform has no fonts, and its fallback metrics make the
    form 562 px wide in its 470 px column; with the Windows fonts of the captures it fits.
    """
    window = widget.window()
    clip = window.rect()
    holder = widget.parentWidget()
    while holder is not None:
        clip = clip.intersected(QRect(holder.mapTo(window, QPoint(0, 0)), holder.size()))
        holder = holder.parentWidget()
    shown = clip.intersected(QRect(widget.mapTo(window, QPoint(0, 0)), widget.size()))
    return shown.width() > 0 and shown.height() == widget.height()


def _main_window(tmp_path, monkeypatch, size):
    import app as desktop
    from controllers.environment_controller import EnvironmentController
    settings = QSettings(str(tmp_path / "window.ini"), QSettings.IniFormat)
    monkeypatch.setattr(desktop, "QSettings", lambda *args: settings)
    monkeypatch.setattr(EnvironmentController, "refresh", lambda self, **kwargs: True)
    window = desktop.MainWindow()
    window.resize(*size)
    window.show()
    return window


def _settle(app):
    for _ in range(5):
        app.processEvents()


# 1280 × 860 and 1024 × 700: the page area clips the form column; 760 × 420: the window minimum.
# The last change marks the last field of the form, which a short window shows only by
# scrolling the page past the action row; the other two keep both in view.
@pytest.mark.parametrize("size", [(1280, 860), (1024, 700), (760, 420)])
@pytest.mark.parametrize("change", [{"arc_mode": "visibility", "arc_stride_h": 0.0}, {"duration_days": -1.0},
                                    {"estimator_type": "bls_lm", "start_mode": "sqrt_formal"}])
def test_a_marked_field_is_revealed_whole_and_the_action_row_stays_in_view(app, tmp_path, monkeypatch,
                                                                           size, change):
    window = _main_window(tmp_path, monkeypatch, size)
    try:
        window.navigate("console")  # Sonuçlar › Ayarları düzenle opens the page from another one
        window.edit_archived_scenario(_archived("arsiv_kosu", **change))
        _settle(app)
        page = window._pages["scenario"]
        assert page._invalid_widget is not None and _shown_whole(page._invalid_widget)
        if "start_mode" not in change:
            assert _shown_whole(page.runScenarioBtn) and _shown_whole(page.run_hint)
    finally:
        window.close()


@pytest.mark.parametrize("size", [(1024, 700), (760, 420)])
def test_restoring_an_invalid_draft_from_a_scrolled_page_brings_back_field_and_action_row(app, tmp_path,
                                                                                          monkeypatch, size):
    window = _main_window(tmp_path, monkeypatch, size)
    try:
        window.navigate("scenario")
        page = window._pages["scenario"]
        page._model_to_widgets(replace(ScenarioModel(), arc_mode="visibility", arc_stride_h=0.0))
        page._update_json()
        window.navigate("console")
        window.edit_archived_scenario(_archived("arsiv_kosu"))
        _settle(app)
        bar = window.pageScroll.verticalScrollBar()
        bar.setValue(bar.maximum())  # the user scrolled the page past the action row
        _settle(app)
        page.restore_draft_button.click()
        _settle(app)
        assert page._invalid_widget is page.arcStrideSpin and _shown_whole(page.arcStrideSpin)
        assert _shown_whole(page.runScenarioBtn) and _shown_whole(page.run_hint)
    finally:
        window.close()


def test_the_plan_row_states_the_runner_arc_rule():
    for model in (ScenarioModel(), replace(ScenarioModel(), arc_mode="visibility", min_visibility_samples=9)):
        text = plan_summary(scenario_preview(model))
        assert f"en az {model.min_visibility_samples} örneği (görünür olsun olmasın)" in text
        assert "en az bir görünür örneği olan pencerede oluşabilir" in text


def test_a_marked_arc_field_stays_in_view_in_the_mode_that_hides_it(page):
    page._model_to_widgets(replace(page._widgets_to_model(), arc_mode="visibility", arc_stride_h=0.0))
    page._update_json()
    assert page._invalid_widget is page.arcStrideSpin
    assert page.arcStrideSpin.isVisibleTo(page) and page.arcStrideLabel.isVisibleTo(page)
    page.arcStrideSpin.setValue(6.0)
    assert page._preview.valid and not page.arcStrideSpin.isVisibleTo(page)
    page._model_to_widgets(replace(page._widgets_to_model(), arc_mode="prescribed", gap_threshold_s=-1.0))
    page._update_json()
    assert page._invalid_widget is page.gapThreshSpin and page.gapThreshSpin.isVisibleTo(page)


def test_keyboard_order_follows_the_screen(page):
    page.load_archived(_archived("arsiv_kosu"))  # shows the draft recovery button above the action row
    for step in page.steps.values():
        step.set_expanded(True)
    page.advanced_form_toggle.setChecked(True)
    page.preview_toggle.setChecked(True)
    QApplication.processEvents()
    columns = (page.formScroll, page.findChild(QScrollArea, "previewScroll"))

    def place(widget):  # the row above the columns, then each column top to bottom
        column = next((i for i, area in enumerate(columns, 1) if area is widget or area.isAncestorOf(widget)), 0)
        corner = widget.mapTo(page, QPoint(0, 0))
        return column, corner.y(), corner.x()
    stops, widget = [], page.nextInFocusChain()
    while widget is not page:
        if (widget.focusPolicy() & Qt.TabFocus and widget.isVisibleTo(page)
                and not isinstance(widget.parentWidget(), QAbstractSpinBox)):  # a spin box's own editor
            stops.append(widget)
        widget = widget.nextInFocusChain()
    assert stops[:4] == [page.restore_draft_button, page.runScenarioBtn, page.exportJsonBtn, page.importJsonBtn]
    assert stops == sorted(stops, key=place)


def test_a_job_that_cannot_be_written_leaves_no_folder(tmp_path):
    origin = {"schema": "lunar-od-derived-run-v1", "original_form": {"description": "a\ud800"}}
    with pytest.raises(ValueError, match="^Kaynak koşu bilgisi"):
        prepare_desktop_job(replace(ScenarioModel(), output_dir=str(tmp_path)), tmp_path, derived_from=origin)
    assert list(tmp_path.iterdir()) == []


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
