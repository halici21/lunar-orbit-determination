"""Senaryo page controller — configure a run, preview what it submits, save/open its settings, start it.

Layout (two columns, four steps) lives in ``controllers.scenario_layout``; the preview
(validation, metadata, submitted JSON) in ``services.scenario_preview`` (work package D5).
"""
from __future__ import annotations
import json
from pathlib import Path
from dataclasses import replace, asdict
from decimal import Decimal
from typing import TYPE_CHECKING

from PyQt5.QtWidgets import (
    QWidget, QFileDialog, QMessageBox, QApplication, QLabel, QPushButton, QDoubleSpinBox,
    QCheckBox, QComboBox, QScrollArea,
)
from PyQt5.QtCore import QDateTime, QEvent, QPoint, Qt, QTimer
from PyQt5 import uic

from controllers.scenario_geometry_controller import ScenarioGeometryController
from controllers.scenario_layout import EPOCH_FORMAT, build_scenario_layout, field_label
from services.project_paths import DESKTOP_APP_DIR, PYTHON_PORT
from services.scenario_preview import ScenarioPreview, scenario_preview
from models.scenario_model import ScenarioModel, PRESETS
from styles.artifact_workspace import ARTIFACT_STYLE
from styles.theme import C
from styles.workspace_light import set_role
from widgets.scenario_preview_panel import force_summary, initial_summary, plan_summary

if TYPE_CHECKING:
    from services.archived_scenario import ArchivedScenario

UI_PATH = DESKTOP_APP_DIR / "ui" / "pages" / "scenario_builder_page.ui"
# Space kept below a revealed field so its border and the next row edge show (layout choice).
_REVEAL_MARGIN_PX = 12
# Layout passes before a reveal. Measured: 4 settle every probed form state (5 window sizes,
# draft restore with the page scrolled, steps collapsed; D5 record); 8 leaves margin.
_SETTLE_PASSES = 8

# Readable labels for the stored identifiers; the identifier stays in itemData.
_CHOICES = {
    "arcModeCombo": (("prescribed", "Sabit aralıklı"), ("visibility", "Görünürlüğe göre")),
    "measTypeCombo": (("range_rate", "Menzil, açılar + menzil hızı"), ("position", "Menzil ve açılar")),
    "rrPhysicsCombo": (("geometric_instantaneous", "Geometrik (anlık)"),
                       ("two_way_counted_doppler", "İki yönlü sayılmış Doppler")),
    # The desktop executor supports exactly these two networks (scenario_execution.py).
    "networkCombo": (("multi", "Çoklu · Goldstone, Madrid, Canberra, İTÜ Ayazağa"),
                     ("single", "Tek · Canberra DSN")),
    "estimatorCombo": (("bls_lm", "BLS-LM (toplu)"), ("srif", "SRIF (karekök bilgi)"), ("ukf", "SR-UKF (sıralı)")),
    "startModeCombo": (("cold", "Soğuk · her yay bağımsız"), ("hot", "Sıcak · önceki yayın durumu"),
                       ("formal", "Formal · kovaryans aktarımı"), ("sqrt_formal", "Karekök formal")),
}
_PRESET_LABELS = {
    "Gaussian Baseline": ("Temel karşılaştırma · 1 gün",
                          "1 günlük BLS-LM / SR-UKF karşılaştırması: sabit yaylar, soğuk başlangıç, menzil hızı, çoklu ağ."),
    "28-Day Stability": ("Uzun süre kararlılığı · 28 gün",
                         "Uzun süreli sayısal kararlılık ve kestirici karşılaştırması: 112 sabit yay, formal aktarım."),
    "Sequential Tracking": ("Sıralı izleme · 3 gün",
                            "3 günlük parçalı SPICE görünürlüğüyle SR-UKF sıralı izleme."),
    "Two-Way Doppler": ("İki yönlü Doppler · 1 gün",
                        "Basitleştirilmiş iki yönlü sayılmış Doppler denemesi."),
    "BLS Ablation": ("BLS ölçüm karşılaştırması · 3 gün",
                     "BLS-LM ile yalnız konum ölçümleri ve menzil hızı eklenmiş ölçümlerin karşılaştırması."),
    "28-Day Network Visibility": ("Ağ görünürlüğü · 28 gün",
                                  "28 günlük İTÜ + DSN istasyon görünürlüğü."),
}


def _value(combo):
    """Stored identifier of the selected item (labels are for display only)."""
    data = combo.currentData()
    return data if data is not None else combo.currentText()


def _scroll_into_view(area: QScrollArea, widget: QWidget) -> None:
    """Scroll ``area`` vertically so all of ``widget`` lies in its viewport (top edge first)."""
    bar = area.verticalScrollBar()
    bottom = widget.mapTo(area.viewport(), QPoint(0, 0)).y() + widget.height() + _REVEAL_MARGIN_PX
    if bottom > area.viewport().height():
        bar.setValue(bar.value() + bottom - area.viewport().height())
    top = widget.mapTo(area.viewport(), QPoint(0, 0)).y() - _REVEAL_MARGIN_PX
    if top < 0:
        bar.setValue(bar.value() + top)


class ScenarioBuilderController(QWidget):
    def __init__(self, parent=None) -> None:
        super().__init__(parent)
        uic.loadUi(str(UI_PATH), self)
        self.setObjectName("artifactWorkspace")
        self.setAttribute(Qt.WA_StyledBackground, True)
        self.setStyleSheet(ARTIFACT_STYLE)
        self._current_model = ScenarioModel()
        self._updating_from_model = False
        self._archive_origin = None
        self._draft_before_archive = None
        self._preview: ScenarioPreview | None = None
        self._shown_submission: str | None = None
        self._invalid_widget: QWidget | None = None
        self._env_pending = False
        self._env_connected = False
        # Scroll to a newly marked field after the step that holds it has been laid out.
        self._reveal_timer = QTimer(self)
        self._reveal_timer.setSingleShot(True)
        self._reveal_timer.timeout.connect(self._reveal_invalid)
        self._setup()
        build_scenario_layout(self)
        self.geometry_runner = ScenarioGeometryController(self.geometry, self._widgets_to_model, self)
        self.epochEdit.dateTimeChanged.connect(self._on_epoch_edited)
        self.fixtureOrbitButton.clicked.connect(self.use_fixture_orbit)
        self._model_to_widgets(self._current_model)
        self._update_json()

    def _setup(self) -> None:
        self.origin_label = QLabel()
        self.origin_label.setWordWrap(True)
        self.origin_label.setTextFormat(Qt.PlainText)
        self.origin_label.setStyleSheet(f"color:{C.TEXT_PRIMARY}; padding:8px; background:{C.BG_PANEL};")
        self.restore_draft_button = QPushButton("Önceki taslağa dön")
        self.restore_draft_button.clicked.connect(self.restore_previous_draft)
        self.previewLayout.insertWidget(0, self.origin_label)
        self.previewLayout.insertWidget(1, self.restore_draft_button)
        self._show_origin()

        self.presetCombo.addItem("Özel ayarlar", None)
        for name in PRESETS:
            self.presetCombo.addItem(_PRESET_LABELS.get(name, (name,))[0], name)
        self.presetCombo.currentIndexChanged.connect(
            lambda _index: self._on_preset_selected(self.presetCombo.currentData()))
        for name, choices in _CHOICES.items():
            combo = getattr(self, name)
            combo.clear()
            for value, label in choices:
                combo.addItem(label, value)

        for widget in [self.nameEdit, self.descEdit, self.outputDirEdit]:
            widget.textChanged.connect(self._update_json)
        for spinbox in [
            self.durationSpin, self.stepSpin, self.arcDurSpin,
            self.arcStrideSpin, self.elevMaskSpin, self.gapThreshSpin,
        ]:
            spinbox.valueChanged.connect(self._update_json)
        self.seedSpin.valueChanged.connect(self._update_json)
        for name in _CHOICES:
            getattr(self, name).currentIndexChanged.connect(self._update_json)
        self.arcModeCombo.currentIndexChanged.connect(self._on_arc_mode_changed)
        self.noiseCheck.stateChanged.connect(self._update_json)

        self._arc_count_label = QLabel("")
        self._arc_count_label.setWordWrap(True)
        set_role(self._arc_count_label, "caption")
        self.arcGroup.layout().addRow("Tahmin", self._arc_count_label)

        self.copyJsonBtn.clicked.connect(self._copy_json)
        self.exportJsonBtn.clicked.connect(self._export_json)
        self.importJsonBtn.clicked.connect(self._import_json)
        self.runScenarioBtn.setProperty("primary", True)
        self.runScenarioBtn.clicked.connect(self._run_scenario)

        # Light time and aberration apply to position (range/az/el) measurements only.
        self.lightTimeCheck = QCheckBox("Tek yönlü ışık zamanı (CN)")
        self.lightTimeCheck.setToolTip("Menzil/azimut/yükseliş için yakınsamış Newton tek yönlü ışık zamanı düzeltmesi.\n"
                                       "Yalnız 'Menzil ve açılar' ölçümünde.")
        self.stellarCheck = QCheckBox("Yıldız sapınçlığı (+S)")
        self.stellarCheck.setToolTip("Işık zamanı çözümünün üstüne yıldız sapınçlığı uygular; ışık zamanı gerekir.")
        self.stellarModelCombo = QComboBox()
        self.stellarModelCombo.addItem("Ay merkezli hız (yerel MCI)", "local_mci")
        self.stellarModelCombo.addItem("Güneş sistemi ağırlık merkezi (SPICE SSB)", "spice_ssb")
        self.stellarModelCombo.setToolTip("+S için gözlemci hızının çerçevesi:\n"
                                          "  SPICE SSB — SPICE CN+S ile aynı (SSB hızı, ~1e-4 rad)\n"
                                          "  yerel MCI — Ay merkezli hız (daha ucuz, ~20 kat küçük)")
        meas_layout = self.measGroup.layout()
        meas_layout.addRow("Işık zamanı", self.lightTimeCheck)
        meas_layout.addRow("Sapınçlık", self.stellarCheck)
        meas_layout.addRow("Sapınçlık çerçevesi", self.stellarModelCombo)
        for _w in (self.lightTimeCheck, self.stellarCheck):
            _w.stateChanged.connect(self._update_json)
            _w.stateChanged.connect(self._on_aberration_changed)
        self.stellarModelCombo.currentIndexChanged.connect(self._update_json)
        self.measTypeCombo.currentIndexChanged.connect(self._on_aberration_changed)

    def resizeEvent(self, event) -> None:
        orientation = Qt.Horizontal if self.width() >= 840 else Qt.Vertical
        if self.splitter.orientation() != orientation:
            self.splitter.setOrientation(orientation)
        super().resizeEvent(event)

    def on_shown(self) -> None:
        environment = getattr(self.window(), "environment", None)
        if environment is not None and not self._env_connected:
            environment.changed.connect(self._show_environment)
            self._env_connected = True
        self._show_environment()

    def _show_environment(self) -> None:
        """A SPICE error in the last environment report shows an ErrorPanel in the preview."""
        environment = getattr(self.window(), "environment", None)
        self.preview.set_environment(None if environment is None else environment.report)

    def open_settings(self) -> None:
        if hasattr(self.window(), "navigate"):
            self.window().navigate("settings")

    # ------------------------------------------------------------------
    def _on_arc_mode_changed(self, _index: int | None = None) -> None:
        """Show the arc fields the mode uses, and in any mode the field a validation message names."""
        is_prescribed = _value(self.arcModeCombo) == "prescribed"
        rows = ((self.arcDurLabel, self.arcDurSpin, is_prescribed),
                (self.arcStrideLabel, self.arcStrideSpin, is_prescribed),
                (self.elevMaskLabel, self.elevMaskSpin, True),  # the station mask applies to planned windows too
                (self.gapThreshLabel, self.gapThreshSpin, not is_prescribed))
        for label, field, used in rows:
            shown = used or field is self._invalid_widget
            label.setVisible(shown)
            field.setVisible(shown)

    def _on_aberration_changed(self, _v=None) -> None:
        """Enable aberration controls only for position measurements; stellar
        aberration requires light time, and the frame combo requires stellar."""
        is_position = _value(self.measTypeCombo) == "position"
        self.lightTimeCheck.setEnabled(is_position)
        lt_on = is_position and self.lightTimeCheck.isChecked()
        self.stellarCheck.setEnabled(lt_on)
        self.stellarModelCombo.setEnabled(lt_on and self.stellarCheck.isChecked())

    def _update_arc_count(self, preview: ScenarioPreview) -> None:
        if not preview.valid:
            self._arc_count_label.setText("–")
        elif preview.planned_windows is None:
            gap_min = self.gapThreshSpin.value() / 60.0
            self._arc_count_label.setText(
                f"Görünürlük pencerelerine göre (yükseliş ≥ {self.elevMaskSpin.value():.0f}°, "
                f"boşluk ≤ {gap_min:.0f} dk)")
        else:
            self._arc_count_label.setText(plan_summary(preview))

    def _on_preset_selected(self, name) -> None:
        if name in PRESETS:
            self._archive_origin = None
            self._show_origin()
            self._current_model = ScenarioModel(**vars(PRESETS[name]))
            self.presetDescLabel.setText(_PRESET_LABELS.get(name, (name, self._current_model.description))[1])
            self._model_to_widgets(self._current_model)
            self._update_json()
        else:
            self.presetDescLabel.setText("")

    def _model_to_widgets(self, model: ScenarioModel) -> None:
        from services.archived_scenario import form_from_mapping
        form_from_mapping(asdict(model))
        numbers = ((self.durationSpin, model.duration_days), (self.stepSpin, model.state_step_s),
            (self.seedSpin, model.random_seed), (self.arcDurSpin, model.arc_duration_h),
            (self.arcStrideSpin, model.arc_stride_h), (self.elevMaskSpin, model.elevation_mask_deg),
            (self.gapThreshSpin, model.gap_threshold_s))
        # Check representability before touching the current draft. Never clip an
        # archived value to a widget's old range or quietly round its precision.
        for widget, value in numbers:
            if max(0, -Decimal(str(value)).as_tuple().exponent) > 323:
                raise ValueError("Kayıtlı sayı bu formun gösterim hassasiyetini aşıyor.")
        self._current_model = model
        self._updating_from_model = True
        try:
            self.nameEdit.setText(model.name)
            self.descEdit.setText(model.description)
            self.outputDirEdit.setText(model.output_dir)
            for widget, value in numbers:
                _set_number(widget, value)
            _set_combo(self.arcModeCombo, model.arc_mode)
            _set_combo(self.measTypeCombo, model.measurement_type)
            _set_combo(self.rrPhysicsCombo, model.range_rate_physics)
            _set_combo(self.networkCombo, model.network_name)
            self.noiseCheck.setChecked(model.noise_enabled)
            _set_combo(self.estimatorCombo, model.estimator_type)
            _set_combo(self.startModeCombo, model.start_mode)
            self.lightTimeCheck.setChecked(bool(getattr(model, "apply_light_time", False)))
            self.stellarCheck.setChecked(bool(getattr(model, "apply_stellar_aberration", False)))
            _set_combo(self.stellarModelCombo, getattr(model, "stellar_aberration_model", "local_mci"))
            self._show_epoch(model.epoch_utc)
        finally:
            self._updating_from_model = False
        self._on_arc_mode_changed()
        self._on_aberration_changed()

    def _widgets_to_model(self) -> ScenarioModel:
        is_position = _value(self.measTypeCombo) == "position"
        light_time = is_position and self.lightTimeCheck.isChecked()
        stellar = light_time and self.stellarCheck.isChecked()
        return replace(self._current_model,
            name=self.nameEdit.text().strip() or "unnamed",
            description=self.descEdit.text().strip(),
            output_dir=self.outputDirEdit.text().strip() or "results",
            duration_days=self.durationSpin.value(),
            state_step_s=self.stepSpin.value(),
            random_seed=int(self.seedSpin.value()),
            arc_mode=_value(self.arcModeCombo),
            arc_duration_h=self.arcDurSpin.value(),
            arc_stride_h=self.arcStrideSpin.value(),
            elevation_mask_deg=self.elevMaskSpin.value(),
            gap_threshold_s=self.gapThreshSpin.value(),
            measurement_type=_value(self.measTypeCombo),
            range_rate_physics=_value(self.rrPhysicsCombo),
            network_name=_value(self.networkCombo),
            noise_enabled=self.noiseCheck.isChecked(),
            estimator_type=_value(self.estimatorCombo),
            start_mode=_value(self.startModeCombo),
            apply_light_time=light_time,
            apply_stellar_aberration=stellar,
            stellar_aberration_model=_value(self.stellarModelCombo),
        )

    def _update_json(self, *_args) -> None:
        if self._updating_from_model:
            return
        model = self._widgets_to_model()
        self._current_model = model
        self._show_preview(scenario_preview(model))

    def _show_preview(self, preview: ScenarioPreview) -> None:
        """JSON, validation, metadata, step summaries and the start button of one preview."""
        self._preview = preview
        if preview.submission != self._shown_submission:
            self._shown_submission = preview.submission
            self.jsonPreview.setPlainText(preview.submission or "")
        self.jsonPreview.setPlaceholderText("" if preview.valid else f"Gönderilecek JSON yok: {preview.error}")
        widget = getattr(self, preview.error_widget) if preview.error_widget else None
        self._mark_invalid(widget)
        self.preview.set_labels(self._choice_labels())
        self.preview.set_preview(preview, field_label(self, widget) if widget is not None else "")
        self.fixtureOrbitButton.setEnabled(preview.initial_orbit is not None)
        self.geometry_runner.form_changed(preview.submission if preview.valid else None)
        self.initial_value.setText(initial_summary(preview))
        self._show_force(preview)
        self._update_arc_count(preview)
        self._update_step_summaries(preview)
        self.copyJsonBtn.setEnabled(preview.valid)
        self._sync_run_button()

    def _choice_labels(self) -> dict[str, str]:
        return {"estimator": self.estimatorCombo.currentText(), "measurement": self.measTypeCombo.currentText(),
                "network": self.networkCombo.currentText(),
                "duration": self.durationSpin.locale().toString(self.durationSpin.value(), "g", 6) + " gün"}

    def _show_force(self, preview: ScenarioPreview) -> None:
        values = ((self.force_on_value, ", ".join(preview.force_on) or "yok"),
                  (self.force_off_value, ", ".join(preview.force_off) or "yok"),
                  (self.srp_value, "açık" if preview.srp else "kapalı"),
                  (self.fingerprint_value, preview.force_fingerprint))
        for label, text in values:
            label.setText(text if preview.valid else "–")
        self.fingerprint_value.setCursorPosition(0)
        self.fingerprint_value.setToolTip(preview.force_fingerprint)

    def _update_step_summaries(self, preview: ScenarioPreview) -> None:
        locale = self.durationSpin.locale()
        noise = "gürültülü" if self.noiseCheck.isChecked() else "gürültüsüz"
        summaries = {
            "orbit": f"{locale.toString(self.durationSpin.value(), 'g', 6)} gün · "
                     f"{locale.toString(self.stepSpin.value(), 'g', 6)} s örnek · epok {preview.epoch_utc} UTC",
            "tracking": f"{self.measTypeCombo.currentText()} · {self.networkCombo.currentText()} · {noise}, "
                        f"tohum {int(self.seedSpin.value())} · yay: {self.arcModeCombo.currentText()}",
            "force": force_summary(preview) if preview.valid else "–",
            "estimator": f"{self.estimatorCombo.currentText()} · {self.startModeCombo.currentText()}",
        }
        for key, text in summaries.items():
            self.steps[key].set_summary(text)

    def _mark_invalid(self, widget: QWidget | None) -> None:
        """Mark the field a validation message names and open the step that holds it."""
        if widget is self._invalid_widget:
            return
        for field, state in ((self._invalid_widget, False), (widget, True)):
            if field is not None:
                field.setProperty("invalid", state)
                field.style().unpolish(field)
                field.style().polish(field)
        self._invalid_widget = widget
        self._on_arc_mode_changed()  # an arc field the mode hides stays in view while it is marked
        if widget is None:
            return
        for step in self.steps.values():
            if step.body.isAncestorOf(widget):
                step.set_expanded(True)
        if self.advanced_form.isAncestorOf(widget):
            self.advanced_form_toggle.setChecked(True)
        self._reveal_timer.start(0)

    def _reveal_invalid(self) -> None:
        """Scroll the whole marked field into view, keeping the action row in view if it can.

        A step or row that ``_mark_invalid`` just opened has no geometry until the posted
        layout requests run, so they run first. ``QScrollArea.ensureWidgetVisible`` keeps only
        a spin box's text cursor in view, so the field rectangle is scrolled here. The window's
        page scroll area first comes back to the top of the action row if the user scrolled
        past it, then scrolls down at most to it; the form column scrolls the rest. Only when
        the form column cannot scroll further (a field near its end in a short window) does
        the page scroll past the action row; the start button's hint still names the field.
        """
        widget = self._invalid_widget
        if widget is None:
            return
        self._settle_layouts()
        _scroll_into_view(self.formScroll, widget)
        outer = self._page_scroll_area()
        if outer is None:
            return
        page_bar = outer.verticalScrollBar()
        bar_top = self.action_bar.mapTo(outer.widget(), QPoint(0, 0)).y()
        page_bar.setValue(min(page_bar.value(), bar_top))
        overflow = (widget.mapTo(outer.viewport(), QPoint(0, 0)).y() + widget.height()
                    + _REVEAL_MARGIN_PX - outer.viewport().height())
        page_step = max(0, min(overflow, bar_top - page_bar.value()))
        page_bar.setValue(page_bar.value() + page_step)
        overflow -= page_step
        if overflow > 0:
            form_bar = self.formScroll.verticalScrollBar()
            room = widget.mapTo(self.formScroll.viewport(), QPoint(0, 0)).y() - _REVEAL_MARGIN_PX
            form_step = max(0, min(overflow, form_bar.maximum() - form_bar.value(), room))
            form_bar.setValue(form_bar.value() + form_step)
            overflow -= form_step
        if overflow > 0:
            page_bar.setValue(page_bar.value() + overflow)

    def _settle_layouts(self) -> None:
        """Run the posted layout requests, one nesting level per pass.

        A request climbs one level per pass (field row, step, form, page, window stack), and a
        word-wrapped label that a pass resizes posts a new one, so one pass is not enough.
        """
        for _ in range(_SETTLE_PASSES):
            QApplication.sendPostedEvents(None, QEvent.LayoutRequest)

    def _page_scroll_area(self) -> QScrollArea | None:
        """The nearest scroll area that holds this page (the window's page area), if any."""
        holder = self.parentWidget()
        while holder is not None and not isinstance(holder, QScrollArea):
            holder = holder.parentWidget()
        return holder

    def _set_env_pending(self, pending: bool) -> None:
        """Lock the form while the pre-run check runs, so the submitted form is the one shown."""
        self._env_pending = pending
        for widget in (self.formScroll, self.importJsonBtn, self.restore_draft_button):
            widget.setEnabled(not pending)
        self._sync_run_button()

    def _sync_run_button(self) -> None:
        """Start only a valid form, and not while the pre-run environment check runs."""
        valid = self._preview is not None and self._preview.valid
        self.runScenarioBtn.setEnabled(valid and not self._env_pending)
        if self._env_pending:
            hint = "Ortam kontrol ediliyor; form kilitli."
        elif not valid:
            name = field_label(self, self._invalid_widget) if self._invalid_widget is not None else "form"
            hint = f"Başlatılamaz: {name} geçersiz. Önizlemedeki mesaja bakın."
        else:
            hint = ""
        self.run_hint.setText(hint)
        self.runScenarioBtn.setToolTip(hint or "Formu yeni koşu kimliğiyle kaydet ve Çalıştır sayfasında başlat")

    # ------------------------------------------------------------------
    def _copy_json(self) -> None:
        if self._preview is not None and self._preview.valid:
            QApplication.clipboard().setText(self._preview.submission)

    def _export_json(self) -> None:
        path, _ = QFileDialog.getSaveFileName(
            self, "Senaryo ayarlarını kaydet",
            str(Path.home() / f"{self._current_model.name}.json"),
            "JSON dosyaları (*.json)",
        )
        if path:
            with open(path, "w", encoding="utf-8") as f:
                f.write(self._current_model.to_json())

    def _import_json(self) -> None:
        path, _ = QFileDialog.getOpenFileName(
            self, "Senaryo ayarlarını aç",
            str(Path.home()),
            "JSON dosyaları (*.json)",
        )
        if not path:
            return
        try:
            with open(path, "r", encoding="utf-8") as f:
                text = f.read()
            payload = json.loads(text)
            if not isinstance(payload, dict):
                raise ValueError("Senaryo JSON nesne olmalı.")
            unknown = set(payload) - set(ScenarioModel.__dataclass_fields__)
            if unknown:
                raise ValueError("Bu form JSON'unda desteklenmeyen alanlar var: " + ", ".join(sorted(unknown)))
            model = ScenarioModel.from_json(text)
            self._model_to_widgets(model)
            self._archive_origin = None
            self._show_origin()
            self._update_json()
            self.presetCombo.setCurrentIndex(0)
        except Exception as exc:
            QMessageBox.warning(self, "Ayarlar açılamadı", str(exc))

    def _run_scenario(self) -> None:
        """Validate the environment before persisting a new job or starting the solver."""
        from services.scenario_execution import execution_payload, prepare_desktop_job
        model = self._widgets_to_model()
        main_win = self.window()
        if not hasattr(main_win, "run_desktop_job"):
            return
        monitor = main_win._pages.get("run_monitor")
        if monitor and monitor._worker.is_running:
            main_win.navigate("run_monitor")
            main_win.set_status("Önce çalışan koşunun tamamlanmasını bekleyin veya iptal edin.")
            return
        try:
            execution_payload(model)
        except ValueError as exc:
            QMessageBox.warning(self, "Koşu oluşturulamadı", str(exc))
            return
        origin = self._archive_origin
        def launch(ready):
            self._set_env_pending(False)
            if not ready:
                main_win.navigate("settings")
                main_win.set_status("Koşu başlatılmadı; ortam raporundaki eksikleri giderin.")
                return
            monitor = main_win._pages.get("run_monitor")
            if monitor and monitor._worker.is_running:
                main_win.set_status("Başka bir koşu çalışıyor; önce tamamlanmasını bekleyin.")
                return
            try:
                path, folder, run_id = prepare_desktop_job(model, PYTHON_PORT, derived_from=origin)
            except (ValueError, OSError) as exc:
                QMessageBox.warning(self, "Koşu oluşturulamadı", str(exc))
                return
            main_win.run_desktop_job(path, folder, run_id)
        manager = getattr(main_win, "environment", None)
        if manager is not None:
            if manager.busy:
                main_win.set_status("Ortam kontrolü sürüyor; tamamlanınca koşuyu başlatın.")
                return
            self._set_env_pending(True)
            if not manager.refresh(model=model, callback=launch):
                self._set_env_pending(False)
                return
            main_win.set_status("Koşu öncesi ortam kontrol ediliyor…")
        else:
            launch(True)

    def _show_epoch(self, epoch_utc: object) -> None:
        """Show the form's epoch, or the fixture's; a text the edit cannot show stays in the model."""
        from services.initial_orbit_form import fixture_epoch_utc
        text = epoch_utc if isinstance(epoch_utc, str) else fixture_epoch_utc()
        value = QDateTime.fromString(text.replace("T", " ")[:19], EPOCH_FORMAT)
        value.setTimeSpec(Qt.UTC)
        if value.isValid():
            self.epochEdit.setDateTime(value)

    def _on_epoch_edited(self, value: QDateTime) -> None:
        """An edited epoch keeps the form's orbit, or takes the fixture's elements (D5b)."""
        if self._updating_from_model:
            return
        from services.initial_orbit_form import fixture_initial_orbit
        orbit = self._current_model.initial_orbit or fixture_initial_orbit()
        self._current_model = replace(self._current_model, epoch_utc=value.toString(EPOCH_FORMAT),
                                      initial_orbit=orbit)
        self._update_json()

    def use_fixture_orbit(self) -> None:
        """Run the fixture's epoch and state again."""
        if self._form_locked():
            return
        self._current_model = replace(self._current_model, epoch_utc=None, initial_orbit=None)
        self._updating_from_model = True
        try:
            self._show_epoch(None)
        finally:
            self._updating_from_model = False
        self._update_json()

    def set_initial_orbit(self, orbit: dict) -> bool:
        """Take an orbit from the orbit designer; ``False`` while the pre-run check locks the form."""
        if self._form_locked():
            return False
        from services.initial_orbit_form import fixture_epoch_utc
        epoch = self._current_model.epoch_utc or fixture_epoch_utc()
        self._current_model = replace(self._current_model, epoch_utc=epoch, initial_orbit=dict(orbit))
        self._updating_from_model = True
        try:
            self._show_epoch(epoch)
        finally:
            self._updating_from_model = False
        self.presetCombo.setCurrentIndex(0)
        self.steps["orbit"].set_expanded(True)
        self._update_json()
        return True

    def shutdown(self) -> None:
        """Stop the geometry process when the window closes."""
        self.geometry_runner.shutdown()

    def _form_locked(self) -> bool:
        """While the pre-run check runs, the form stays as submitted; the status bar says so."""
        if self._env_pending and hasattr(self.window(), "set_status"):
            self.window().set_status("Ortam kontrolü sürüyor; form kilitli, ayarlar değiştirilmedi.")
        return self._env_pending

    def load_archived(self, archived: ArchivedScenario) -> None:
        if self._form_locked():
            return
        previous = (replace(self._widgets_to_model()), self._archive_origin)
        self._model_to_widgets(replace(archived.model))
        self._draft_before_archive = previous
        self._archive_origin = archived.origin
        self.presetCombo.setCurrentIndex(0)
        self._update_json()
        self._show_origin()

    def _show_origin(self):
        self.origin_label.setVisible(self._archive_origin is not None)
        self.restore_draft_button.setVisible(self._draft_before_archive is not None)
        if self._archive_origin:
            self.origin_label.setText(f"Kaynak koşu: {self._archive_origin['run_id']}\n"
                "Ayarlar yeni taslağa alındı. Çalıştırınca yeni koşu kimliği ve değişiklik kaydı oluşturulur.")
            self.origin_label.setToolTip(self._archive_origin["result_path"])

    def restore_previous_draft(self) -> None:
        if self._draft_before_archive and not self._form_locked():
            model, origin = self._draft_before_archive
            self._model_to_widgets(model)
            self._archive_origin = origin
            self._draft_before_archive = None
            self.presetCombo.setCurrentIndex(0)
            self._update_json()
            self._show_origin()


# -------------------------------------------------------------------------
def _set_combo(combo, value: str) -> None:
    idx = combo.findData(value)
    if idx < 0:
        idx = combo.findText(value)
    if idx < 0:
        # An archived value outside the offered choices is shown, never replaced.
        combo.addItem(value, value)
        idx = combo.count() - 1
    combo.setCurrentIndex(idx)


def _set_number(widget, value):
    if isinstance(widget, QDoubleSpinBox):
        widget.setDecimals(max(widget.decimals(), max(0, -Decimal(str(value)).as_tuple().exponent)))
    widget.setRange(min(widget.minimum(), value), max(widget.maximum(), value))
    widget.setValue(value)
