"""Empty states of the two Görünürlük tabs (desktop design brief §9.5).

The contact plan waits with the station map, the surface track with the lunar map. Both
maps are dimmed by ``EmptyState`` and carry no result: the station map marks the stations
that are selected for the next computation, the lunar map shows only its grid.
"""
from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping

from PyQt5.QtCore import QPointF, QRectF, Qt
from PyQt5.QtGui import QColor, QFont, QPainter, QPaintEvent, QPen
from PyQt5.QtWidgets import QWidget

from styles.theme import C
from widgets.mission_plots import StationWorldMap
from widgets.states import EmptyState

__all__ = ["LunarMapPreview", "contact_plan_empty", "surface_track_empty"]

#: Preview size in px: a 2:1 equirectangular map that fits the chart area of a 900 px wide page.
_PREVIEW_SIZE_PX = (480, 280)


class LunarMapPreview(QWidget):
    """Equirectangular lunar grid (30° steps) with the near side shaded; degrees east and north."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setAccessibleName("Boş Ay haritası: 30° boylam ve enlem ağı, yakın yüz gölgeli")

    def _point(self, rect: QRectF, lon_deg: float, lat_deg: float) -> QPointF:
        return QPointF(rect.left() + (lon_deg + 180) / 360 * rect.width(),
                       rect.top() + (90 - lat_deg) / 180 * rect.height())

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.fillRect(self.rect(), QColor(C.BG_DEEP))
        width = min(self.width() - 40, 2 * (self.height() - 52))
        rect = QRectF((self.width() - width) / 2, 20, width, width / 2)
        near_side = QRectF(self._point(rect, -90, 90), self._point(rect, 90, -90))
        painter.fillRect(near_side, QColor(C.LAND))
        for lon in range(-180, 181, 30):
            painter.setPen(QPen(QColor(C.BORDER_MID), 1.2 if lon == 0 else 0.6))
            painter.drawLine(self._point(rect, lon, -90), self._point(rect, lon, 90))
        for lat in range(-90, 91, 30):
            painter.setPen(QPen(QColor(C.BORDER_MID), 1.2 if lat == 0 else 0.6))
            painter.drawLine(self._point(rect, -180, lat), self._point(rect, 180, lat))
        painter.setFont(QFont("Segoe UI", 8))
        painter.setPen(QColor(C.TEXT_PRIMARY))
        centre = self._point(rect, 0, 0)
        painter.drawText(centre + QPointF(6, -6), "0° · Dünya altı")
        for lon in (-135, 135):
            spot = self._point(rect, lon, 0)
            painter.drawText(QRectF(spot.x() - 40, spot.y() - 20, 80, 16), Qt.AlignCenter, "uzak yüz")
        painter.setPen(QColor(C.TEXT_MUTED))
        painter.drawText(QPointF(20, self.height() - 7), "Boylam / enlem · 30° ağ")
        painter.end()


def contact_plan_empty(stations: Iterable[Mapping], on_compute: Callable[[], None]) -> EmptyState:
    """Temas planı before its first result; ``preview.active`` holds the selected station names."""
    preview = StationWorldMap(stations)
    preview.setFixedSize(*_PREVIEW_SIZE_PX)
    return EmptyState("Temas planı henüz yok",
                      "Dolu işaretler seçili istasyonlardır. Hesap, örnek yörünge için her istasyonun temas "
                      "aralıklarını çizer. SPICE dosyaları: Ayarlar → Hesaplama ortamı.",
                      "Görünürlüğü hesapla", on_compute, preview)


def surface_track_empty(on_compute: Callable[[], None]) -> EmptyState:
    """Ay yüzey izi before its first result."""
    preview = LunarMapPreview()
    preview.setFixedSize(*_PREVIEW_SIZE_PX)
    return EmptyState("Ay yüzey izi henüz yok",
                      "Hesap, örnek yörüngenin Ay üzerindeki izini ve istasyonların gördüğü bölümleri çizer.",
                      "SPICE örneğini hesapla", on_compute, preview)
