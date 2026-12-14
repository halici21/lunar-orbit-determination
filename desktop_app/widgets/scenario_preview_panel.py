"""Right column of the Senaryo page (desktop design brief §9.1): what the start button submits.

Validation first (a status pill and the message that names the field), then the run's
required metadata (epoch and time scale, frame, initial state source, seeds, force-model
fingerprint), the arc plan and, on request, the submitted JSON itself. A SPICE error in
the last environment report shows an ``ErrorPanel`` with a way to Ayarlar › Ortam.
Numbers use the fixed-decimal style of ``widgets.readouts``.
Units: the preview holds SI values (m, m/s); this panel shows |r| in km (``lunar_od.units``).
"""
from __future__ import annotations

from collections.abc import Callable, Mapping

from PyQt5.QtCore import Qt
from PyQt5.QtWidgets import QGridLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from lunar_od.units import m_to_km
from services.scenario_preview import FIXTURE_PATH, ScenarioPreview
from styles.tokens import SPACING_PX, Status
from styles.workspace_light import set_role
from widgets.states import ErrorPanel, ErrorReport
from widgets.status_pill import StatusPill

__all__ = ["ScenarioPreviewPanel", "spice_problem", "force_summary", "plan_summary", "initial_summary"]

#: Rows of the metadata block, in order: key → label.
_ROWS: tuple[tuple[str, str], ...] = (
    ("estimator", "Kestirici"), ("measurement", "Ölçüm"), ("network", "İstasyon ağı"),
    ("duration", "Süre"), ("epoch", "Epok"), ("frame", "Çerçeve"), ("initial", "Başlangıç durumu"),
    ("seeds", "Seed"), ("force", "Kuvvet modeli"), ("plan", "Yay planı"),
)
#: Rows that need a valid form; an invalid form shows "–" there.
_PREVIEW_ROWS = ("seeds", "force", "plan")
#: Environment checks whose error means the SPICE data cannot serve a run.
_SPICE_CHECKS = ("Kernel klasörü", "SPICE yükleme / örnek epoklar")
_MISSING = "–"


def spice_problem(report: Mapping | None) -> str:
    """First SPICE error of an environment report and their number; empty when none or no report yet."""
    if not report:
        return ""
    rows = [row for row in report.get("checks", []) if row.get("name") in _SPICE_CHECKS]
    errors = [row for row in rows + list(report.get("kernels", [])) if row.get("status") == "error"]
    if not errors:
        return ""
    first = f"{errors[0]['name']}: {errors[0]['detail']}"
    if len(errors) == 1:
        return first
    return f"{first} ({len(errors)} sorunun ilki; tam liste Ayarlar › Ortam sayfasında)"


def force_summary(preview: ScenarioPreview) -> str:
    """Enabled terms, disabled terms and SRP in one line."""
    off = ", ".join(preview.force_off) or "yok"
    return f"{', '.join(preview.force_on)} · kapalı: {off} · GBR {'açık' if preview.srp else 'kapalı'}"


def initial_summary(preview: ScenarioPreview) -> str:
    """Frame, size and source of the initial state: the form's orbit or the run fixture."""
    if preview.initial_orbit is not None:
        from services.initial_orbit_form import orbit_summary
        return (f"{orbit_summary(preview.initial_orbit)} · epokta Ay asal eksenleri; koşu MCI J2000 "
                "durumunu SPICE sxform ile hesaplar.")
    return (f"MCI J2000 · |r| = {m_to_km(preview.initial_radius_m):.3f} km, |v| = {preview.initial_speed_mps:.3f} m/s · "
            f"{FIXTURE_PATH.parent.name}/{FIXTURE_PATH.name}.")


def plan_summary(preview: ScenarioPreview) -> str:
    """Planned windows (or the visibility rule), the arc limit and when a window can become an arc.

    The two conditions are necessary, not sufficient: the runner also skips a window whose
    measurements are all dropped later (``build_measurement_arcs`` in ``lunar_od.scenarios``).
    """
    limit = "" if preview.arc_limit is None else f" · en çok {preview.arc_limit} yay"
    rule = (f"Yay yalnız en az {preview.min_arc_samples} örneği (görünür olsun olmasın) ve en az "
            "bir görünür örneği olan pencerede oluşabilir.")
    if preview.planned_windows is None:
        return f"Görünürlük pencerelerine göre; yay sayısı koşuda belirlenir{limit}. {rule}"
    return (f"{preview.planned_windows} planlı pencere · pencerede en çok {preview.window_samples} örnek"
            f"{limit}. {rule}")


def _caption(text: str = "") -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    label.setTextFormat(Qt.PlainText)
    return set_role(label, "caption")


class ScenarioPreviewPanel(QWidget):
    """Validation, metadata, plan and JSON of the current form."""

    def __init__(self, json_panel: QWidget, json_toggle: QPushButton, open_settings: Callable[[], None],
                 parent: QWidget | None = None) -> None:
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(SPACING_PX[2])
        title = QLabel("Önizleme")
        title.setObjectName("workspaceSummaryTitle")
        layout.addWidget(title)
        self.pill = StatusPill(Status.UNKNOWN, parent=self)
        layout.addWidget(self.pill, 0, Qt.AlignLeft)
        self.message = _caption()
        layout.addWidget(self.message)
        self.spice_box = QWidget(self)
        self._spice_layout = QVBoxLayout(self.spice_box)
        self._spice_layout.setContentsMargins(0, 0, 0, 0)
        self.spice_panel: ErrorPanel | None = None
        self.settings_button = QPushButton("Ayarlar › Ortam")
        self.settings_button.clicked.connect(open_settings)
        self._spice_layout.addWidget(self.settings_button, 0, Qt.AlignLeft)
        self.spice_box.setVisible(False)
        layout.addWidget(self.spice_box)
        # A grid, not a QFormLayout: the form layout's height for width left wrapped values
        # (initial state, force model, plan) one line short once a block stands below (D5b).
        form = QGridLayout()
        form.setColumnStretch(1, 1)
        form.setHorizontalSpacing(SPACING_PX[4])
        self.values: dict[str, QLabel] = {}
        for key, label in _ROWS:
            value = QLabel()
            value.setTextFormat(Qt.PlainText)
            value.setWordWrap(True)
            value.setTextInteractionFlags(Qt.TextSelectableByMouse)
            row = len(self.values)
            form.addWidget(_caption(label), row, 0, Qt.AlignLeft | Qt.AlignTop)
            form.addWidget(value, row, 1)
            self.values[key] = value
        layout.addLayout(form)
        layout.addWidget(json_toggle, 0, Qt.AlignLeft)
        layout.addWidget(json_panel, 1)
        layout.addStretch()

    def set_labels(self, labels: Mapping[str, str]) -> None:
        """Form choices as the user reads them (estimator, measurement, network, duration)."""
        for key in ("estimator", "measurement", "network", "duration"):
            self.values[key].setText(labels[key])

    def set_preview(self, preview: ScenarioPreview, field_label: str = "") -> None:
        self.values["epoch"].setText(f"{preview.epoch_utc} UTC")
        self.values["frame"].setText("MCI J2000 (Ay merkezli, J2000 eksenleri)")
        self.values["initial"].setText(initial_summary(preview))
        if not preview.valid:
            self.pill.set_status(Status.FAIL, field_label or "form")
            self.message.setText((f"{field_label}: " if field_label else "") + preview.error)
            for key in _PREVIEW_ROWS:
                self.values[key].setText(_MISSING)
                self.values[key].setToolTip("")
            return
        self.pill.set_status(Status.PASS, "form geçerli")
        self.message.setText("JSON önizlemesi, Koşuyu başlat düğmesinin koşu klasörüne yazacağı "
                             "submission.json dosyasıyla bayt bayt aynıdır.")
        self.values["seeds"].setText(f"ölçüm {preview.measurement_seed} · soğuk başlangıç {preview.cold_start_seed}")
        self.values["force"].setText(f"{force_summary(preview)}\nparmak izi {preview.force_fingerprint[:19]}…")
        self.values["force"].setToolTip(preview.force_fingerprint)
        self.values["plan"].setText(plan_summary(preview))

    def set_environment(self, report: Mapping | None) -> None:
        """Show an ErrorPanel while the last environment report has a SPICE error."""
        problem = spice_problem(report)
        if self.spice_panel is not None:
            self.spice_panel.deleteLater()
            self.spice_panel = None
        self.spice_box.setVisible(bool(problem))
        if problem:
            self.spice_panel = ErrorPanel(ErrorReport(
                "SPICE verisi eksik; ortam hazır olana kadar koşu başlamaz.", problem,
                "Ayarlar › Ortam sayfasında kernel klasörünü seçin ve ortamı yeniden kontrol edin."), self.spice_box)
            self._spice_layout.insertWidget(0, self.spice_panel)
