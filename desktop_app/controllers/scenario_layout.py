"""Two-column Senaryo layout (desktop design brief §9.1, work package D5).

Left column (about 480 px): template, scenario identity and four steps: 1 Yörünge ve
epok, 2 İstasyonlar ve ölçümler, 3 Kuvvet modeli, 4 Kestirici. Each step shows a
one-line summary while collapsed. Right column: the live preview
(``widgets.scenario_preview_panel``) with the JSON that the start button submits, and
the geometry preview (``widgets.scenario_geometry_panel``, D5b). One
action row: Koşuyu başlat (primary), Kaydet…, Aç….

The form fields come from ``scenario_builder_page.ui``; this module moves them into the
steps and adds read-only rows. The action row stands above both columns. It sets on the
page: ``steps`` (key → StepSection), ``action_bar``,
``preview``, ``geometry``, ``preview_toggle``, ``advanced_form_toggle``, ``advanced_form``,
``run_hint``, the epoch edit ``epochEdit`` (UTC), ``fixtureOrbitButton``, and the read-only
labels ``initial_value``,
``force_on_value``, ``force_off_value``, ``srp_value`` and ``fingerprint_value``.
"""
from __future__ import annotations

from collections.abc import Iterable
from typing import TYPE_CHECKING

from PyQt5.QtCore import QDateTime, Qt
from PyQt5.QtWidgets import (QBoxLayout, QComboBox, QDateTimeEdit, QFormLayout, QHBoxLayout, QLabel, QLayout,
                             QLineEdit,
                             QPushButton, QScrollArea, QSizePolicy, QVBoxLayout, QWidget)

from styles.workspace_light import set_role
from widgets.scenario_geometry_panel import ScenarioGeometryPanel
from widgets.scenario_preview_panel import ScenarioPreviewPanel
from widgets.step_section import StepSection

if TYPE_CHECKING:
    from controllers.scenario_builder_controller import ScenarioBuilderController

__all__ = ["STEPS", "FORM_COLUMN_PX", "ADVANCED_TITLE", "EPOCH_FORMAT", "build_scenario_layout", "field_label"]

#: Step key → title (brief §9.1), in form order.
STEPS: tuple[tuple[str, str], ...] = (
    ("orbit", "Yörünge ve epok"), ("tracking", "İstasyonlar ve ölçümler"),
    ("force", "Kuvvet modeli"), ("estimator", "Kestirici"),
)
#: Form column width (brief §9.1: about 480 px).
FORM_COLUMN_PX = 480
#: Characters a choice box keeps room for. Qt cuts a longer label at the box edge without an
#: ellipsis; the open list always shows it in full, and the collapsed step summaries and the
#: preview column show the network, measurement and estimator choices in full.
_COMBO_MIN_CHARS = 12
ADVANCED_TITLE = "Gelişmiş: yay planı ve ölçüm modeli"
_FORCE_NOTE = ("Bu form kuvvet modelini değiştirmez; koşu senaryo yapılandırmasının varsayılan "
               "kuvvet modelini kullanır. Değerler, koşunun kuvvet modeli manifestini üreten "
               "çağrıyla hesaplanır.")


def _readonly() -> QLabel:
    label = QLabel("–")
    label.setTextFormat(Qt.PlainText)
    label.setWordWrap(True)
    label.setTextInteractionFlags(Qt.TextSelectableByMouse)
    return label


def _caption(text: str) -> QLabel:
    label = QLabel(text)
    label.setWordWrap(True)
    return set_role(label, "caption")


def _form() -> QFormLayout:
    form = QFormLayout()
    form.setContentsMargins(0, 0, 0, 0)
    form.setSpacing(10)
    form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
    return form


def _move_rows(source: QFormLayout, target: QFormLayout, fields: Iterable[QWidget]) -> None:
    """Move the rows of ``fields`` (label and field) from ``source`` to ``target``."""
    for field in fields:
        label = source.labelForField(field)
        source.takeRow(field)
        target.addRow(label, field)


def _body(*parts: QWidget | QLayout) -> QWidget:
    body = QWidget()
    column = QVBoxLayout(body)
    column.setContentsMargins(0, 0, 0, 0)
    column.setSpacing(10)
    for part in parts:
        if isinstance(part, QWidget):
            column.addWidget(part)
        else:
            column.addLayout(part)
    return body


#: UTC text of the epoch edit, the str2et form ``lunar_od.initial_orbit`` takes.
EPOCH_FORMAT = "yyyy-MM-dd HH:mm:ss"
# Earth orientation for the stations: the high-precision file from 2000-01-01, the long
# prediction file to 2125 (spice_loader); the pre-run check tests the run's own span.
_EPOCH_RANGE = ("2000-01-01 00:00:00", "2124-12-31 23:59:59")


def _epoch_edit() -> QDateTimeEdit:
    edit = QDateTimeEdit()
    edit.setObjectName("epochEdit")
    edit.setTimeSpec(Qt.UTC)
    edit.setDisplayFormat(EPOCH_FORMAT)
    low, high = (QDateTime.fromString(text, EPOCH_FORMAT) for text in _EPOCH_RANGE)
    for value in (low, high):
        value.setTimeSpec(Qt.UTC)
    edit.setDateTimeRange(low, high)
    edit.setToolTip("Koşunun epoku (UTC). Değiştirince başlangıç yörüngesi bu epokta Ay asal eksenlerinde\n"
                    "tanımlanır; yörünge tasarımından gelmediyse fikstürün 100 km kutupsal yörüngesi kullanılır.")
    return edit


def _orbit_step(page: ScenarioBuilderController) -> QWidget:
    form = _form()
    page.epochEdit = _epoch_edit()
    page.initial_value = _readonly()
    page.initial_value.setObjectName("initial_value")
    page.fixtureOrbitButton = QPushButton("Fikstüre dön")
    page.fixtureOrbitButton.setObjectName("fixtureOrbitButton")
    page.fixtureOrbitButton.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
    page.fixtureOrbitButton.setToolTip("Epoku ve başlangıç durumunu fixtures/spice_snapshots.json dosyasından al.")
    form.addRow(QLabel("Epok (UTC)"), page.epochEdit)
    form.addRow(QLabel("Başlangıç durumu"), page.initial_value)
    form.addRow(QLabel(""), page.fixtureOrbitButton)
    _move_rows(page.timeGroup.layout(), form, (page.durationSpin, page.stepSpin))
    return _body(form)


def _tracking_step(page: ScenarioBuilderController) -> QWidget:
    form = _form()
    _move_rows(page.measGroup.layout(), form, (page.measTypeCombo, page.networkCombo, page.noiseCheck))
    _move_rows(page.timeGroup.layout(), form, (page.seedSpin,))
    page.advanced_form_toggle = QPushButton(f"{ADVANCED_TITLE}  ›")
    page.advanced_form_toggle.setCheckable(True)
    set_role(page.advanced_form_toggle, "disclosure")
    page.advanced_form_toggle.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
    page.advanced_form = _body(page.arcGroup, page.measGroup)
    page.advanced_form.hide()

    def toggle(expanded: bool) -> None:
        page.advanced_form.setVisible(expanded)
        page.advanced_form_toggle.setText(f"{ADVANCED_TITLE}  {'⌄' if expanded else '›'}")
    page.advanced_form_toggle.toggled.connect(toggle)
    return _body(form, page.advanced_form_toggle, page.advanced_form)


def _force_step(page: ScenarioBuilderController) -> QWidget:
    form = _form()
    page.force_on_value, page.force_off_value = _readonly(), _readonly()
    page.srp_value = _readonly()
    page.fingerprint_value = QLineEdit()  # a 71-character token: scrolls instead of widening the column
    page.fingerprint_value.setReadOnly(True)
    for label, value in (("Açık terimler", page.force_on_value), ("Kapalı terimler", page.force_off_value),
                         ("Güneş basıncı (GBR)", page.srp_value), ("Parmak izi", page.fingerprint_value)):
        form.addRow(QLabel(label), value)
    return _body(_caption(_FORCE_NOTE), form)


def _estimator_step(page: ScenarioBuilderController) -> QWidget:
    form = _form()
    _move_rows(page.estimatorGroup.layout(), form, (page.estimatorCombo, page.startModeCombo))
    return _body(form)


def _build_steps(page: ScenarioBuilderController) -> None:
    form_layout = page.formLayout
    form_layout.setContentsMargins(0, 0, 20, 0)
    form_layout.setSpacing(10)
    set_role(page.presetDescLabel, "caption")
    for group in (page.timeGroup, page.arcGroup, page.measGroup, page.estimatorGroup):
        form_layout.removeWidget(group)
    bodies = {"orbit": _orbit_step(page), "tracking": _tracking_step(page),
              "force": _force_step(page), "estimator": _estimator_step(page)}
    page.steps = {key: StepSection(number, title, bodies[key], expanded=key != "force")
                  for number, (key, title) in enumerate(STEPS, start=1)}
    for group in (page.timeGroup, page.estimatorGroup):  # their rows now live in the steps
        group.hide()
        group.deleteLater()
    for step in page.steps.values():
        form_layout.insertWidget(form_layout.count() - 1, step)
    for group in (page.presetsGroup, page.identityGroup):
        group.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Maximum)
    page.formScroll.setMaximumWidth(FORM_COLUMN_PX + 40)
    for combo in page.formContents.findChildren(QComboBox):  # long labels must not widen the column
        combo.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        combo.setMinimumContentsLength(_COMBO_MIN_CHARS)
    _align_form_labels(page.formContents)


def _align_form_labels(root: QWidget) -> None:
    """One label column for every form row, so all fields start on the same edge."""
    labels = [form.itemAt(row, QFormLayout.LabelRole).widget()
              for form in root.findChildren(QFormLayout) for row in range(form.rowCount())
              if form.itemAt(row, QFormLayout.LabelRole) is not None
              and form.itemAt(row, QFormLayout.LabelRole).widget() is not None]
    width = max((label.sizeHint().width() for label in labels), default=0) + 12
    for label in labels:
        label.setMinimumWidth(width)


def _preview_column(page: ScenarioBuilderController) -> QScrollArea:
    page.preview_toggle = QPushButton("JSON önizlemesi  ›")
    page.preview_toggle.setCheckable(True)
    set_role(page.preview_toggle, "disclosure")
    page.previewLayout.setContentsMargins(0, 0, 0, 0)
    page.copyJsonBtn.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
    page.jsonPreview.setMinimumHeight(240)
    page.preview = ScenarioPreviewPanel(page.previewPanel, page.preview_toggle, page.open_settings)
    page.previewPanel.hide()

    def toggle(expanded: bool) -> None:
        page.previewPanel.setVisible(expanded)
        page.preview_toggle.setText(f"JSON önizlemesi  {'⌄' if expanded else '›'}")
    page.preview_toggle.toggled.connect(toggle)
    holder = QWidget()
    column = QVBoxLayout(holder)
    column.setContentsMargins(20, 12, 4, 12)
    column.addWidget(page.preview)
    page.geometry = ScenarioGeometryPanel(holder)
    column.addWidget(page.geometry)
    scroll = QScrollArea()
    scroll.setObjectName("previewScroll")
    scroll.setWidgetResizable(True)
    scroll.setWidget(holder)
    return scroll


def _action_bar(page: ScenarioBuilderController) -> QWidget:
    page.previewLayout.removeItem(page.actionButtonsLayout)
    bar = QWidget()
    bar.setObjectName("scenarioActionBar")
    row = QHBoxLayout(bar)
    row.setContentsMargins(0, 0, 0, 4)
    row.setSpacing(8)
    for button in (page.runScenarioBtn, page.exportJsonBtn, page.importJsonBtn):
        page.actionButtonsLayout.removeWidget(button)
        button.setSizePolicy(QSizePolicy.Maximum, QSizePolicy.Fixed)
        row.addWidget(button)
    page.run_hint = _caption("")
    row.addWidget(page.run_hint, 1)
    page.exportJsonBtn.setToolTip("Bu formun ayarlarını JSON dosyasına kaydet")
    page.importJsonBtn.setToolTip("Daha önce kaydedilmiş ayarları forma yükle")
    return bar


def _set_tab_order(page: ScenarioBuilderController) -> None:
    """Keyboard order follows the screen: draft recovery and the action row come before the form.

    ``QWidget.setTabOrder`` moves its second widget behind the first and ignores a widget
    without focus, so the page cannot anchor the chain. The row is joined up first; then the
    focusable widgets that the .ui created before it (the form scroll area, template and
    identity) move behind it.
    """
    actions = (page.restore_draft_button, page.runScenarioBtn, page.exportJsonBtn, page.importJsonBtn)
    ahead, widget = [], page.nextInFocusChain()
    while widget is not actions[0] and widget is not page:
        if widget.focusPolicy() != Qt.NoFocus and widget not in actions:
            ahead.append(widget)
        widget = widget.nextInFocusChain()
    chain = (*actions, *ahead)
    for first, second in zip(chain, chain[1:]):
        QWidget.setTabOrder(first, second)


def build_scenario_layout(page: ScenarioBuilderController) -> None:
    """Arrange the loaded Senaryo page in two columns under one action row."""
    root = page.layout()
    root.setDirection(QBoxLayout.TopToBottom)
    root.setContentsMargins(24, 12, 24, 16)
    root.setSpacing(12)
    # Provenance and draft recovery stay above both columns.
    for index, widget in enumerate((page.origin_label, page.restore_draft_button)):
        page.previewLayout.removeWidget(widget)
        root.insertWidget(index, widget)
    _build_steps(page)
    page.splitter.addWidget(_preview_column(page))
    page.splitter.setStretchFactor(0, 0)
    page.splitter.setStretchFactor(1, 1)
    page.splitter.setSizes([FORM_COLUMN_PX, 640])
    root.setStretchFactor(page.splitter, 1)
    # Above the columns: the shell gives every page at least 720 px, so a bottom row can fall
    # below a 900 px window; here the start button and its reason stay in view. Only a short
    # window that must show a marked field near the end of the form scrolls past them.
    page.action_bar = _action_bar(page)
    root.insertWidget(root.indexOf(page.splitter), page.action_bar)
    _set_tab_order(page)


def field_label(page: ScenarioBuilderController, widget: QWidget) -> str:
    """Text of the form label of ``widget``; its object name when it has none."""
    for form in page.formContents.findChildren(QFormLayout):
        label = form.labelForField(widget)
        if label is not None:
            return label.text()
    return widget.objectName()
