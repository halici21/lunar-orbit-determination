"""Design tokens of the desktop workspace: status, type scale, spacing, contrast.

The tokens implement section 6 of ``docs/development/desktop-design-brief.md``.
Colours of the two palettes stay in :mod:`styles.appearance`; this module adds the
status colours, which are kept apart from the station-network colours, and the
contrast check that every status colour must pass on its palette's grounds.

Contrast follows the WCAG 2.2 definitions of *relative luminance* and *contrast
ratio* [w3c2023wcag22]: sRGB channels are linearised, weighted 0.2126 / 0.7152 /
0.0722, and the ratio is (L1 + 0.05) / (L2 + 0.05) with L1 the lighter colour.
Text needs at least 4.5:1 (success criterion 1.4.3); graphics at least 3:1 (1.4.11).
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum

__all__ = [
    "Status", "StatusSpec", "STATUS_SPECS", "STATUS_COLORS", "TYPE_SCALE_PX", "SPACING_PX",
    "CONTROL_HEIGHT_PX", "TEXT_CONTRAST_MIN", "GRAPHIC_CONTRAST_MIN", "contrast_ratio",
    "relative_luminance", "status_color",
]

#: WCAG 2.2 success criterion 1.4.3 (text) and 1.4.11 (non-text graphics) minimums.
TEXT_CONTRAST_MIN = 4.5
GRAPHIC_CONTRAST_MIN = 3.0

# WCAG 2.2 "relative luminance": sRGB transfer threshold, linear slope and channel weights.
_SRGB_LINEAR_THRESHOLD = 0.04045
_SRGB_LINEAR_SLOPE = 12.92
_LUMINANCE_WEIGHTS = (0.2126, 0.7152, 0.0722)
_CONTRAST_FLARE = 0.05


class Status(str, Enum):
    """The six states a check, gate or job can show (brief §6.1)."""
    PASS = "pass"
    WARN = "warn"
    FAIL = "fail"
    RUNNING = "running"
    UNKNOWN = "unknown"
    STALE = "stale"


@dataclass(frozen=True)
class StatusSpec:
    """Glyph and word of a status: status is never shown by colour alone (brief §4.5)."""
    glyph: str
    word: str

    def __post_init__(self) -> None:
        if not self.glyph.strip() or not self.word.strip():
            raise ValueError("a status needs both a glyph and a word")


STATUS_SPECS: dict[Status, StatusSpec] = {
    Status.PASS: StatusSpec("✓", "Geçti"),
    Status.WARN: StatusSpec("!", "Uyarı"),
    Status.FAIL: StatusSpec("✕", "Kaldı"),
    Status.RUNNING: StatusSpec("●", "Çalışıyor"),
    Status.UNKNOWN: StatusSpec("–", "Kayıt yok"),
    Status.STALE: StatusSpec("↺", "Eski"),
}

#: Status colours per palette family. Running and unknown reuse the palette's accent and
#: muted text so they never read as pass or fail. Every value is checked against the
#: palette grounds by ``tests/test_desktop_design_tokens.py``.
STATUS_COLORS: dict[str, dict[Status, str]] = {
    "dark": {
        Status.PASS: "#7CCB98", Status.WARN: "#E2C17E", Status.FAIL: "#F08A80",
        Status.RUNNING: "#BBCEFF", Status.UNKNOWN: "#ADB9CA", Status.STALE: "#C8B4F2",
    },
    "light": {
        Status.PASS: "#2C6A3A", Status.WARN: "#7A5600", Status.FAIL: "#A32622",
        Status.RUNNING: "#2854AC", Status.UNKNOWN: "#506077", Status.STALE: "#6A4A9A",
    },
}

#: Type scale in pixels (brief §6.2). 12 px is the smallest text size.
TYPE_SCALE_PX: dict[str, int] = {
    "hero": 32, "title": 26, "section": 15, "body": 13, "numeric": 13, "caption": 12,
}
#: Spacing steps on a 4 px grid and the control height (brief §6.3).
SPACING_PX: tuple[int, ...] = (4, 8, 12, 16, 24, 32)
CONTROL_HEIGHT_PX = 32


def _channels(hex_color: str) -> tuple[float, float, float]:
    text = hex_color.strip().lstrip("#")
    if len(text) != 6 or any(c not in "0123456789abcdefABCDEF" for c in text):
        raise ValueError(f"expected a #RRGGBB colour, got {hex_color!r}")
    r, g, b = (int(text[i:i + 2], 16) / 255.0 for i in (0, 2, 4))
    return r, g, b


def relative_luminance(hex_color: str) -> float:
    """WCAG 2.2 relative luminance of an sRGB ``#RRGGBB`` colour, in [0, 1] [w3c2023wcag22]."""
    linear = [
        c / _SRGB_LINEAR_SLOPE if c <= _SRGB_LINEAR_THRESHOLD else ((c + 0.055) / 1.055) ** 2.4
        for c in _channels(hex_color)
    ]
    return sum(w * c for w, c in zip(_LUMINANCE_WEIGHTS, linear))


def contrast_ratio(foreground: str, background: str) -> float:
    """WCAG 2.2 contrast ratio of two colours, from 1 (same) to 21 (black on white) [w3c2023wcag22]."""
    lighter, darker = sorted((relative_luminance(foreground), relative_luminance(background)), reverse=True)
    return (lighter + _CONTRAST_FLARE) / (darker + _CONTRAST_FLARE)


def status_color(status: Status, dark: bool) -> str:
    """The colour of ``status`` on the dark or the light palette."""
    return STATUS_COLORS["dark" if dark else "light"][Status(status)]
