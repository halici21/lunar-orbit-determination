"""Optional VisPy viewport for recorded lunar states, with a native Qt projection."""
from __future__ import annotations

import bisect
import logging

import numpy as np
from PyQt5.QtCore import QTimer, Qt
from PyQt5.QtGui import QOffscreenSurface, QOpenGLContext
from PyQt5.QtWidgets import QCheckBox, QHBoxLayout, QLabel, QPushButton, QStackedWidget, QVBoxLayout, QWidget

from services.tracking_results import TrackingResults
from styles.theme import C
from widgets.tracking_plots import StoredOrbit, elapsed

__all__ = ["RecordedOrbitView"]

_LOG = logging.getLogger(__name__)
_AXES = ("x_m", "y_m", "z_m")


def _has_opengl() -> bool:
    from vispy.gloo import gl

    context = QOpenGLContext()
    if not context.create() or context.format().version() < (2, 1):
        return False
    surface = QOffscreenSurface()
    surface.setFormat(context.format())
    surface.create()
    try:
        if not surface.isValid() or not context.makeCurrent(surface):
            return False
        # Check the same OpenGL library VisPy will use. Qt can have a valid
        # context from a different library on Windows (for example ANGLE).
        return bool(gl.glGetParameter(gl.GL_VERSION))
    finally:
        context.doneCurrent()
        surface.destroy()


class _OrbitScene:
    """Upload the stored Cartesian samples once per run. The scene uses km."""

    def __init__(self, parent: QWidget) -> None:
        from vispy import scene

        from lunar_od.constants import R_MOON_M

        self.canvas = scene.SceneCanvas(app="pyqt5", parent=parent, bgcolor=C.BG_PLOT, show=False)
        self.view = self.canvas.central_widget.add_view()
        self.camera = scene.cameras.TurntableCamera(elevation=27, azimuth=38, fov=0)
        self.view.camera = self.camera
        root = self.view.scene
        moon_radius_km = R_MOON_M * .001
        scene.visuals.Sphere(radius=moon_radius_km, rows=18, cols=32, shading="smooth",
                             color=C.BG_PANEL, edge_color=C.BORDER_FAINT, parent=root)
        self.path = scene.visuals.Line(color=C.TEXT_PRIMARY, parent=root, method="gl")
        self.points = scene.visuals.Markers(parent=root)
        self.estimates = scene.visuals.Markers(parent=root)
        self.cursor = scene.visuals.Markers(parent=root)
        for item in (self.path, self.points, self.estimates, self.cursor):
            item.set_gl_state(depth_test=True)
        self.times: list[float] = []
        self.positions = np.empty((0, 3), dtype=np.float32)
        self.has_estimates = False
        self._default_extent = moon_radius_km

    def set_result(self, result: TrackingResults) -> None:
        self.times = [row["t_s"] for row in result.states]
        self.positions = np.asarray([[row[k] * .001 for k in _AXES] for row in result.states],
                                    dtype=np.float32)
        self.path.set_data(pos=self.positions)
        self.points.set_data(self.positions, face_color=C.TEXT_PRIMARY, edge_width=0, size=5)
        self.has_estimates = result.metadata.get("state_role") == "truth" and result.metadata.get("record_kind") == "arc_solution"
        extent = max(self._default_extent, float(np.abs(self.positions).max()))
        if self.has_estimates:
            estimates = np.asarray([[row[k] * .001 for k in _AXES] for row in result.updates], dtype=np.float32)
            self.estimates.set_data(estimates, face_color=C.BG_PLOT, edge_color=C.NAV_ACTIVE, size=8)
            extent = max(extent, float(np.abs(estimates).max()))
        self.estimates.visible = self.has_estimates
        self.camera.center = (0., 0., 0.)
        self.camera.elevation, self.camera.azimuth = 27, 38
        self.camera.set_range(x=(-extent, extent), y=(-extent, extent), z=(-extent, extent))
        self.camera.set_default_state()

    def set_epoch(self, t_s: float | None) -> str:
        if t_s is None or not self.times:
            self.cursor.visible = False
            return ""
        i = bisect.bisect_left(self.times, t_s)
        candidates = (n for n in (i - 1, i) if 0 <= n < len(self.times))
        index = min(candidates, key=lambda n: abs(self.times[n] - t_s))
        self.cursor.set_data(self.positions[index:index + 1], face_color=C.NAV_ACTIVE,
                             edge_color=C.BG_PLOT, size=11)
        self.cursor.visible = True
        label = f"Durum epoku {elapsed(self.times[index])}"
        return label + (" (en yakın kayıt)" if self.times[index] != t_s else "")


class RecordedOrbitView(QWidget):
    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.result: TrackingResults | None = None
        self.selected_t: float | None = None
        self._scene: _OrbitScene | None = None
        self._scene_result: TrackingResults | None = None
        self._projection = StoredOrbit()
        self._projection.setMinimumHeight(120)
        self._stack = QStackedWidget()
        self._stack.addWidget(self._projection)
        self.use_3d = QPushButton("3B · VisPy")
        self.use_3d.setCheckable(True)
        self.use_3d.setEnabled(False)
        self.use_3d.setToolTip("OpenGL ile kayıtlı Ay merkezli durumları döndür ve yakınlaştır")
        self.use_3d.toggled.connect(self._switch_view)
        self.path_layer = QCheckBox("İz")
        self.path_layer.setChecked(True)
        self.points_layer = QCheckBox("Örnekler")
        self.reset_button = QPushButton("Kamerayı sıfırla")
        self.reset_button.setEnabled(False)
        self.reset_button.clicked.connect(self.reset)
        for option in (self.path_layer, self.points_layer):
            option.toggled.connect(self._set_layers)
            option.hide()
        controls = QHBoxLayout()
        controls.addWidget(self.use_3d)
        controls.addWidget(self.path_layer)
        controls.addWidget(self.points_layer)
        controls.addStretch()
        controls.addWidget(self.reset_button)
        self.caption = QLabel()
        self.caption.setTextFormat(Qt.PlainText)
        self.caption.setWordWrap(True)
        self.caption.setTextInteractionFlags(Qt.TextSelectableByMouse)
        self.caption.setProperty("role", "caption")
        self.caption.hide()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(4)
        layout.addLayout(controls)
        layout.addWidget(self.caption)
        layout.addWidget(self._stack, 1)
        self.setMinimumWidth(350)

    def set_result(self, result: TrackingResults) -> None:
        self.result, self.selected_t = result, None
        self._projection.selected_t = None
        self._projection.set_result(result)
        self.use_3d.setEnabled(bool(result.states))
        self.reset_button.setEnabled(bool(result.states))
        if result.states and self.use_3d.isChecked():
            self._switch_view(True)
        elif not result.states:
            self.use_3d.setChecked(False)
            self.caption.hide()

    def set_selected_time(self, t_s: float | None) -> None:
        self.selected_t = self._projection.selected_t = t_s
        if self._scene and self.use_3d.isChecked():
            state = self._scene.set_epoch(t_s)
            assert self.result is not None
            metadata = self.result.metadata
            label = "Referans iz (truth)" if metadata.get("state_role") == "truth" else "Kayıtlı durum izi"
            if self._scene.has_estimates:
                label += " · ○ kayıtlı yay tahmini"
            self.caption.setText(" · ".join(filter(None, (label, metadata["frame"], "km", state))))
        else:
            self._projection.update()

    def _switch_view(self, enabled: bool) -> None:
        if not enabled:
            self._stack.setCurrentWidget(self._projection)
            self._projection.update()
            self.caption.hide()
            self.path_layer.hide()
            self.points_layer.hide()
            return
        if not self.result or not self.result.states:
            return
        try:
            if self._scene is None:
                if not _has_opengl():
                    raise RuntimeError("OpenGL bağlamı oluşturulamadı.")
                scene = _OrbitScene(self._stack)
                scene.canvas.native.setAccessibleName("Kayıtlı 3B yörünge. Sürükle: döndür, tekerlek: yakınlaştır.")
                self._stack.addWidget(scene.canvas.native)
                self._scene = scene
            if self._scene_result is not self.result:
                self._scene.set_result(self.result)
                self._scene_result = self.result
            self._stack.setCurrentWidget(self._scene.canvas.native)
            self.path_layer.show()
            self.points_layer.show()
            self.caption.show()
            self._set_layers()
            self.set_selected_time(self.selected_t)
            QTimer.singleShot(0, self._verify_canvas)
        except Exception as exc:
            self._fallback(exc)

    def _verify_canvas(self) -> None:
        if self._scene and self.use_3d.isChecked() and self.isVisible():
            try:
                if not self._scene.canvas.native.isValid():
                    raise RuntimeError("Qt, 3B çizim yüzeyini başlatamadı.")
                self._scene.canvas.render(size=(32, 32))
            except Exception as exc:
                self._fallback(exc)

    def _fallback(self, error: Exception) -> None:
        _LOG.warning("VisPy view unavailable: %s", error)
        self.use_3d.setChecked(False)
        if self._scene:
            canvas = self._scene.canvas
            native = canvas.native
            self._stack.removeWidget(native)
            canvas.close()
            native.deleteLater()
            self._scene = None
            self._scene_result = None
        hint = "VisPy kurulumu gerekli: python -m pip install vispy" if isinstance(error, ImportError) else "OpenGL başlatılamadı."
        self.caption.setText(f"{hint} Qt yörünge görünümü etkin.")
        self.caption.show()

    def _set_layers(self) -> None:
        if self._scene:
            self._scene.path.visible = self.path_layer.isChecked()
            self._scene.points.visible = self.points_layer.isChecked()

    def reset(self) -> None:
        if self._scene and self.use_3d.isChecked():
            self._scene.camera.reset()
        else:
            self._projection.reset()
