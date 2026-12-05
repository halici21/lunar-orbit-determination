"""Lunar OD desktop workspace and page navigation."""
from __future__ import annotations
import sys
import importlib
from pathlib import Path

from PyQt5.QtWidgets import (
    QMainWindow, QWidget, QLabel, QPushButton, QFrame,
    QSizePolicy, QProgressBar, QVBoxLayout, QButtonGroup, QShortcut, QScrollArea, QStackedWidget,
)
from PyQt5.QtCore import Qt, QSettings, QSize, QTimer
from PyQt5 import uic
from PyQt5.QtGui import QKeySequence

from styles.theme import C

DESKTOP_DIR = Path(__file__).resolve().parent
UI_PATH = DESKTOP_DIR / "ui" / "main_window.ui"

# (page ID, visible name, description)
_WORKSPACE_NAV = [
    ("scenario", "Senaryo", "Ölçüm, kestirici ve çalışma süresi"),
    ("run_monitor", "Canlı koşu", "Çalışan koşu ve işlem günlüğü"),
    ("archive", "Arşiv", "Koşular, raporlar ve test geçmişi"),
    ("console", "Analiz", "Yörünge, hata grafikleri ve ölçüm kayıtları"),
]
_TOOL_NAV = [
    ("stations", "İstasyonlar", "Yer istasyonları ve ağ kataloğu"),
    ("visibility", "Temas planı", "İstasyonların temas aralıkları"),
    ("ground_track", "Ay yüzey izi", "Yörüngenin Ay yüzeyindeki izi"),
    ("orbit_designer", "Yörünge tasarımı", "Yörünge geometrisi ve tasarım girdileri"),
    ("settings", "Ayarlar", "Python ortamı, SPICE verileri ve görünüm"),
]
_PRIMARY_NAV = _WORKSPACE_NAV + _TOOL_NAV[:-1]
_NAV = _WORKSPACE_NAV + _TOOL_NAV
_NAV_PARENT = {"comparison": "archive"}
_VISIBILITY_ROUTES = ("visibility", "ground_track", "orbit_designer")
_SHORTCUT_ORDER = ("scenario", "run_monitor", "console", "archive", "stations",
                   *_VISIBILITY_ROUTES)

_TITLES: dict[str, tuple[str, str]] = {
    page_id: (label, description) for page_id, label, description in _NAV
}
_TITLES["console"] = ("Yay analizi", "Kayıtlı zaman, yörünge ve kestirim tanılaması")
_TITLES["comparison"] = ("Koşu karşılaştırması", "Ortak epoklar, farklar ve kaynak ayarları")


class _VisiblePageStack(QStackedWidget):
    """A tall hidden page must not stretch every other page in the viewport."""
    def sizeHint(self):
        page = self.currentWidget()
        return page.sizeHint() if page else QSize(960, 720)

    def minimumSizeHint(self):
        page = self.currentWidget()
        return page.minimumSizeHint().expandedTo(QSize(0, 720)) if page else QSize(960, 720)

    def heightForWidth(self, width):
        page = self.currentWidget()
        if page and page.hasHeightForWidth():
            return page.heightForWidth(width)
        return self.minimumSizeHint().height()


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        uic.loadUi(str(UI_PATH), self)
        # Keep controls reachable on small/high-DPI desktops without compressing
        # scientific plots or removing advanced controls.
        self.setMinimumSize(760, 420)
        self.pageScroll = QScrollArea()
        self.pageScroll.setWidgetResizable(True)
        self.pageScroll.setFrameShape(QFrame.NoFrame)
        # Keep the scrollbar gutter: a page that appears/disappears the bar would
        # change every page's width by its thickness and force plot redraws.
        self.pageScroll.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOn)
        self.pageScroll.setAccessibleName("Çalışma alanı; taşan içerik kaydırılabilir")
        original_stack = self.pageStack
        parent_layout = original_stack.parentWidget().layout()
        parent_layout.replaceWidget(original_stack, self.pageScroll)
        self.pageStack = _VisiblePageStack()
        self.pageStack.setObjectName("pageStack")
        # Detach now: deferred deletion only runs in the event loop, and until then the
        # unused .ui stack would sit over the page header.
        original_stack.hide()
        original_stack.setParent(None)
        original_stack.deleteLater()
        self.pageStack.setMinimumWidth(960)
        self.pageScroll.setWidget(self.pageStack)

        self._settings = QSettings("LunarOD", "DesktopApp")
        from controllers.environment_controller import EnvironmentController
        self.environment = EnvironmentController(self._settings, self)
        from services.workspace_session import read_session
        self._workspace_session = read_session(self._settings)
        self._restored_pages = set()
        self._active_page = "scenario"
        self._latest_result = None
        self._nav_btns: dict[str, QPushButton] = {}
        self._pages: dict[str, QWidget] = {}

        self._apply_styles()
        self._build_nav()
        self._build_status_bar()
        self._load_pages()
        tutorial_menu = self.menuBar().addMenu("Örnek")
        tutorial_action = tutorial_menu.addAction("Verisiz sentetik eğitimi başlat")
        tutorial_action.triggered.connect(self.start_tutorial)
        tutorial_record = DESKTOP_DIR.parent / "docs/media/desktop/data/tutorial_seed_41000_ukf_updates.csv"
        if tutorial_record.is_file():
            recorded_action = tutorial_menu.addAction("Kayıtlı sentetik eğitimi aç")
            recorded_action.triggered.connect(lambda: self.open_recorded_tutorial(tutorial_record))
        self.examplesButton.setMenu(tutorial_menu)
        self.menuBar().hide()
        self._restore_geometry()
        active = self._workspace_session.get("active", "scenario")
        self.navigate(active if active in ("console", "comparison", "archive") else "scenario")
        self._startup_timer = QTimer(self)
        self._startup_timer.setSingleShot(True)
        self._startup_timer.timeout.connect(self.environment.refresh)
        self._startup_timer.start(0)

    # ------------------------------------------------------------------
    # UI setup
    # ------------------------------------------------------------------
    def _apply_styles(self) -> None:
        from styles.workspace_light import workspace_stylesheet
        self.setStyleSheet(workspace_stylesheet())
        self.setWindowTitle("Lunar OD · Çalışma alanı")
        self.sidebarFrame.setFixedWidth(166)
        self.pageHeaderFrame.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Maximum)
        self.pageSubLabel.setTextFormat(Qt.PlainText)
        self.pageSubLabel.setWordWrap(True)
        self.navScrollArea.setAccessibleName("Ana gezinme")

    def _build_nav(self) -> None:
        self._nav_group = QButtonGroup(self)
        self._nav_group.setExclusive(True)
        shortcuts = {page: number for number, page in enumerate(_SHORTCUT_ORDER, 1)}
        for category, entries in (("ÇALIŞMA ALANI", _WORKSPACE_NAV), ("ARAÇLAR", _TOOL_NAV)):
            label = QLabel(category, self.navWidget)
            label.setProperty("role", "navSection")
            self.navLayout.addWidget(label)
            for page_id, label, hint in entries:
                button = QPushButton(label, self.navWidget)
                button.setObjectName("workspaceNavButton")
                button.setCheckable(True)
                button.setCursor(Qt.PointingHandCursor)
                button.setAccessibleName(label)
                number = shortcuts.get(page_id)
                button.setToolTip(f"{hint} · Alt+{number}" if number else hint)
                button.clicked.connect(lambda _checked, page=page_id: self._navigate_from_shell(page))
                self._nav_group.addButton(button)
                self.navLayout.addWidget(button)
                self._nav_btns[page_id] = button
                if number:
                    shortcut = QShortcut(QKeySequence(f"Alt+{number}"), self)
                    shortcut.activated.connect(lambda page=page_id: self._navigate_from_shell(page))
        self.navLayout.addStretch()

    def _navigate_from_shell(self, page_id: str) -> None:
        self.navigate(page_id)
        page = self._pages.get("console")
        if page_id == "console" and hasattr(page, "show_charts"):
            page.show_charts()

    def _build_status_bar(self) -> None:
        sb = self.statusBar
        sb.setFixedHeight(28)
        sb.setSizeGripEnabled(False)
        self._status_lbl = QLabel("Hazır")
        self._status_lbl.setStyleSheet(f"color:{C.TEXT_MUTED}; padding:0 8px;")
        sb.addWidget(self._status_lbl)
        self.environment_button.setToolTip("Ortam ve SPICE kernel raporunu aç")
        self.environment_button.clicked.connect(lambda: self.navigate("settings"))
        self.environment.changed.connect(self._update_environment_status)
        self._progress = QProgressBar()
        self._progress.setFixedSize(180, 12)
        self._progress.setTextVisible(False)
        self._progress.setVisible(False)
        sb.addPermanentWidget(self._progress)

    def _update_environment_status(self):
        env = self.environment
        if env.busy:
            text = "Ortam · kontrol ediliyor"
        elif env.error:
            text = "Ortam · kontrol hatası"
        elif env.report:
            warnings = any(c["status"] == "warning" for c in env.report["checks"])
            text = ("Ortam · profil farkı" if warnings else "Ortam · kontrol geçti") if env.report["ready"] else "Ortam · eksikler var"
        else:
            text = "Ortam · kontrol bekleniyor"
        self.environment_button.setText(text)

    # ------------------------------------------------------------------
    # Page loading
    # ------------------------------------------------------------------
    def _load_pages(self) -> None:
        """Register pages; expensive modules are imported on first navigation."""
        sys.path.insert(0, str(DESKTOP_DIR))
        self._page_factories = {
            "console": ("controllers.tracking_console_controller", "TrackingConsoleController"),
            "archive": ("controllers.run_archive_controller", "RunArchiveController"),
            "run_monitor": ("controllers.run_monitor_controller", "RunMonitorController"),
            "comparison": ("controllers.recorded_comparison_controller", "RecordedComparisonController"),
            "scenario": ("controllers.scenario_builder_controller", "ScenarioBuilderController"),
            "stations": ("controllers.stations_controller", "StationsController"),
            "visibility": ("controllers.visibility_workspace_controller", "VisibilityWorkspaceController"),
            "settings": ("controllers.system_pages_controller", "SettingsController"),
        }

    def _ensure_page(self, page_id: str) -> QWidget | None:
        if page_id in self._pages:
            return self._pages[page_id]
        factory = self._page_factories.get(page_id)
        if factory is None:
            return None
        try:
            module_name, class_name = factory
            cls = getattr(importlib.import_module(module_name), class_name)
            widget = cls(self)
        except Exception as exc:
            widget = self._error_page(page_id, exc)
        if page_id == "console" and hasattr(widget, "resultLoaded"):
            widget.resultLoaded.connect(self._on_result_loaded)
            widget.loadFailed.connect(self._on_overview_load_failed)
            widget.comparisonRequested.connect(self.compare_runs)
            try:
                from controllers.mission_controller import MissionController
                widget.set_overview(MissionController(widget))
            except Exception as exc:
                widget.set_overview(self._error_page("console", exc))
        if page_id == "visibility" and hasattr(widget, "tabs"):
            widget.tabs.currentChanged.connect(self._visibility_location_changed)
        from styles.workspace_light import polish_page
        polish_page(widget)
        widget._workspace_size_policy = widget.sizePolicy()
        self._pages[page_id] = widget
        self.pageStack.addWidget(widget)
        return widget

    def _error_page(self, page_id: str, exc: Exception) -> QWidget:
        from PyQt5.QtWidgets import QVBoxLayout
        w = QWidget()
        lay = QVBoxLayout(w)
        lay.addStretch()
        msg = QLabel(f"Sayfa açılamadı: {page_id}\n\n{exc}\n\nYeniden deneyin veya başka bir sayfaya geçin.")
        msg.setTextFormat(Qt.PlainText)
        msg.setAlignment(Qt.AlignCenter)
        msg.setStyleSheet(f"color:{C.RED}; font-size:13px;")
        msg.setWordWrap(True)
        lay.addWidget(msg)
        retry = QPushButton("Yeniden dene")
        def retry_page():
            if self._pages.get(page_id) is w:
                self._pages.pop(page_id)
                self.pageStack.removeWidget(w)
                w.deleteLater()
            self.navigate(page_id)
        retry.clicked.connect(retry_page)
        lay.addWidget(retry, alignment=Qt.AlignCenter)
        lay.addStretch()
        return w

    # ------------------------------------------------------------------
    # Navigation
    # ------------------------------------------------------------------
    def navigate(self, page_id: str) -> None:
        if page_id == "mission":  # The overview is the first tab of Sonuçlar.
            self.navigate("console")
            console = self._pages.get("console")
            if hasattr(console, "show_overview"):
                console.show_overview()
            return
        location = page_id
        if location in _VISIBILITY_ROUTES:
            page_id = "visibility"
        page = self._ensure_page(page_id)
        if page is None:
            return
        self._active_page = page_id
        for other in self._pages.values():
            other.setSizePolicy(other._workspace_size_policy if other is page else
                                QSizePolicy(QSizePolicy.Ignored, QSizePolicy.Ignored))
        self.pageStack.setCurrentWidget(page)
        # Mission plots, catalogue and visibility panels can stack; other forms retain
        # their existing scrollable minimum width.
        # Single-column pages reflow down to laptop widths; the wide archive and
        # comparison tables keep a horizontal scroll instead of crushing columns.
        self.pageStack.setMinimumWidth(960 if page_id in {"archive", "comparison"} else 540)
        self.pageStack.updateGeometry()
        self.pageScroll.verticalScrollBar().setValue(0)
        self.pageScroll.horizontalScrollBar().setValue(0)
        if location in _VISIBILITY_ROUTES and hasattr(page, "show_tab"):
            page.show_tab(_VISIBILITY_ROUTES.index(location))
        self._show_location(location)
        if hasattr(page, "on_shown"):
            page.on_shown()
        from services.workspace_session import restore_page
        restore_page(self, page_id, page)

    def _visibility_location_changed(self, index: int) -> None:
        if self._active_page == "visibility" and 0 <= index < len(_VISIBILITY_ROUTES):
            self._show_location(_VISIBILITY_ROUTES[index])

    def _show_location(self, location: str) -> None:
        title, description = _TITLES.get(location, (location, ""))
        self.pageTitleLabel.setText(title)
        self.pageSubLabel.setText(description)
        highlighted = _NAV_PARENT.get(location, location)
        for page_id, button in self._nav_btns.items():
            button.setChecked(page_id == highlighted)

    def open_in_result_console(self, path: "Path") -> None:
        self.navigate("console")
        page = self._pages.get("console")
        if page and hasattr(page, "open_result"):
            page.open_folder(path) if path.is_dir() else page.open_result(path)

    def open_result_details(self) -> None:
        """Expose the shared loaded result's inspector without reopening its files."""
        self.navigate("console")
        console = self._pages.get("console")
        if hasattr(console, "details_toggle"):
            console.details_toggle.setChecked(True)
            console.inspector_tabs.setCurrentIndex(0)

    def overview(self):
        """The Sonuçlar overview tab (orbit, station map, Gantt), once created."""
        return getattr(self._pages.get("console"), "overview", None)

    def _on_result_loaded(self, result):
        console = self._pages.get("console")
        overview = self.overview()
        if hasattr(overview, "set_result"):
            overview.set_result(result, getattr(console, "loaded_details", {}))

    def _on_overview_load_failed(self, message):
        overview = self.overview()
        if hasattr(overview, "run_label"):
            previous = f"{overview.result.name} korunuyor. " if overview.result else ""
            overview.run_label.setText(previous + "Koşu açılamadı: " + message + " · Arşivden tekrar seçin.")

    def open_in_mission(self, path):
        if path.is_dir():
            self.open_in_result_console(path)  # Multiple-run folders need the visible picker.
            return
        self.navigate("mission")
        console = self._pages.get("console")
        overview = self.overview()
        if hasattr(overview, "run_label"):
            overview.run_label.setText("Koşu yükleniyor… Önceki görüntü yeni kaynak doğrulanana kadar korunur.")
        if hasattr(console, "open_result"):
            console.open_result(path)

    def open_recorded_tutorial(self, path: Path) -> None:
        self.navigate("console")
        page = self._pages.get("console")
        if hasattr(page, "show_charts"):
            page.show_charts()
            page.details_toggle.setChecked(True)
            page.inspector_tabs.setCurrentWidget(page.selected_page)
            page.open_result(path)

    def start_tutorial(self) -> None:
        """Start a data-free educational run through the normal process monitor."""
        import uuid
        from services.project_paths import RESULTS_DIR
        page = self._ensure_page("run_monitor")
        if page._worker.is_running:
            self.navigate("run_monitor")
            return
        run_id = uuid.uuid4().hex
        folder = RESULTS_DIR / "tutorial" / run_id[:12]
        folder.mkdir(parents=True, exist_ok=False)
        self.navigate("run_monitor")
        page.preset_script(str(DESKTOP_DIR.parent / "examples/desktop_tutorial.py"),
            extra_args=["--output", str(folder), "--run-id", run_id], auto_start=True,
            job_context={"folder": str(folder), "run_id": run_id})

    def run_desktop_job(self, job_path: "Path", folder: "Path", run_id: str) -> None:
        self.navigate("run_monitor")
        page = self._pages.get("run_monitor")
        if page and hasattr(page, "preset_script"):
            page.preset_script(str(DESKTOP_DIR / "scenario_job.py"), extra_args=[str(job_path)], auto_start=True,
                job_context={"folder": str(folder), "run_id": run_id})

    def compare_runs(self, left: Path, right: Path,
                     selection: tuple[str, int, tuple[float, float]] | None = None) -> None:
        self.navigate("comparison")
        page = self._pages.get("comparison")
        if page and hasattr(page, "set_files"):
            page.set_files(left, right, selection=selection)

    def edit_archived_scenario(self, archived) -> None:
        page = self._ensure_page("scenario")
        if page and hasattr(page, "load_archived"):
            page.load_archived(archived)
            self.navigate("scenario")

    # ------------------------------------------------------------------
    # Status bar helpers
    # ------------------------------------------------------------------
    def set_status(self, message: str, color: str = C.TEXT_MUTED) -> None:
        self._status_lbl.setText(message)
        self._status_lbl.setStyleSheet(f"color:{color}; padding:0 8px;")

    def show_progress(self, visible: bool = True) -> None:
        self._progress.setVisible(visible)
        if visible:
            self._progress.setRange(0, 0)
        else:
            self._progress.setRange(0, 1)
            self._progress.setValue(1)

    # ------------------------------------------------------------------
    def _restore_geometry(self) -> None:
        geo = self._settings.value("mainWindow/geometry")
        if geo:
            self.restoreGeometry(geo)

    def closeEvent(self, event) -> None:
        from services.workspace_session import save_session
        self._startup_timer.stop()
        self.environment.shutdown()
        save_session(self)
        for page in self._pages.values():
            if hasattr(page, "shutdown"):
                page.shutdown()
        self._settings.setValue("mainWindow/geometry", self.saveGeometry())
        super().closeEvent(event)
