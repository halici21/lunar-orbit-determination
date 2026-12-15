"""Motion tokens and the reduced-motion decision for the desktop workspace.

Motion only explains a change of state (a panel opens, the selection moves, a job runs);
it never carries information that is not also shown without it. Durations stay inside
the 150-200 ms that the Material motion guidance gives for desktop animations, and
entering surfaces use its deceleration curve cubic-bezier(0, 0, 0.2, 1)
[google2014materialmotion]. The RUNNING pulse is 0.7 Hz, far under the three flashes per
second of WCAG 2.1 success criterion 2.3.1, and every animation can be switched off
(success criterion 2.3.3, Animation from Interactions) [w3c2018wcag21].

Motion is off when any of these says so, checked in this order:

1. ``LUNAR_OD_MOTION`` = ``0`` (off) or ``1`` (on); any other value is an error. The test
   suite sets ``0`` so that no test depends on animation timing.
2. The saved Ayarlar choice (``MOTION_KEY``: ``on``, ``off`` or ``system``).
3. ``system``: Windows "Animation effects" (``SPI_GETCLIENTAREAANIMATION``). If the query
   fails, or the platform is not Windows, motion is off (fail closed).
"""
from __future__ import annotations

import os
import sys
from collections.abc import Callable
from typing import Any

from PyQt5.QtCore import (QAbstractAnimation, QEasingCurve, QObject, QPointF, QPropertyAnimation,
                          QVariantAnimation)
from PyQt5.QtWidgets import QGraphicsOpacityEffect, QWidget

__all__ = ["FAST_MS", "BASE_MS", "SLOW_MS", "PULSE_MS", "PULSE_LOW", "FADE_FROM", "MOTION_KEY",
           "MOTION_CHOICES", "MOTION_ENV", "deceleration_curve", "system_prefers_motion", "motion_enabled",
           "configure_motion", "motion_on", "animate_value", "start_pulse", "stop_pulse", "fade_in"]

# Desktop range 150-200 ms [google2014materialmotion]; larger surfaces take the longer end.
FAST_MS = 150   #: context bar fade
BASE_MS = 180   #: sidebar selection indicator
SLOW_MS = 200   #: drawer open/close, the largest moving surface
PULSE_MS = 1400  #: one RUNNING pulse cycle, 0.7 Hz (WCAG 2.1 SC 2.3.1 limit: 3 Hz)
#: Lowest pulse opacity. The pill keeps its glyph and word, so the state never depends on it.
PULSE_LOW = 0.6
FADE_FROM = 0.35  #: start opacity of a fade-in: the old content does not blink to empty
_STATE = {"enabled": False}


def deceleration_curve() -> QEasingCurve:
    """Material deceleration ("ease out") curve, cubic-bezier(0, 0, 0.2, 1)."""
    curve = QEasingCurve(QEasingCurve.BezierSpline)
    curve.addCubicBezierSegment(QPointF(0.0, 0.0), QPointF(0.2, 1.0), QPointF(1.0, 1.0))
    return curve


MOTION_KEY = "app_settings/motion"
MOTION_CHOICES = {"system": "Sistem ayarını izle", "on": "Açık", "off": "Kapalı (hareketi azalt)"}
MOTION_ENV = "LUNAR_OD_MOTION"
_SPI_GETCLIENTAREAANIMATION = 0x1042  # winuser.h; Windows 8+


def system_prefers_motion() -> bool:
    """Windows "Animation effects"; False when it cannot be read (fail closed)."""
    if sys.platform != "win32":
        return False
    try:
        import ctypes
        enabled = ctypes.c_int(0)
        ok = ctypes.windll.user32.SystemParametersInfoW(_SPI_GETCLIENTAREAANIMATION, 0,
                                                       ctypes.byref(enabled), 0)
    except (OSError, AttributeError):
        return False
    return bool(ok) and bool(enabled.value)


def motion_enabled(settings=None) -> bool:
    """Whether the workspace animates; see the module docstring for the order."""
    forced = os.environ.get(MOTION_ENV)
    if forced is not None:
        if forced not in ("0", "1"):
            raise ValueError(f"{MOTION_ENV} must be 0 or 1, not {forced!r}")
        return forced == "1"
    choice = "system" if settings is None else str(settings.value(MOTION_KEY, "system"))
    if choice not in MOTION_CHOICES:
        raise ValueError(f"unknown motion choice {choice!r}; known: {', '.join(MOTION_CHOICES)}")
    return system_prefers_motion() if choice == "system" else choice == "on"


def configure_motion(enabled: bool) -> None:
    """Switch workspace motion on or off for this process (MainWindow calls it at startup)."""
    if not isinstance(enabled, bool):
        raise TypeError("enabled must be a bool")
    _STATE["enabled"] = enabled


def motion_on() -> bool:
    """Whether animations run now; off until :func:`configure_motion` switches them on."""
    return _STATE["enabled"]


def animate_value(owner: QObject, start: Any, end: Any, duration_ms: int,
                  apply: Callable[[Any], None]) -> QVariantAnimation | None:
    """Drive ``apply`` from ``start`` to ``end``; with motion off, apply ``end`` at once.

    The animation is parented to ``owner`` and deletes itself when it stops, so a caller
    that keeps it must drop its reference on ``finished``.
    """
    if duration_ms <= 0:
        raise ValueError("duration_ms must be positive")
    if not motion_on():
        apply(end)
        return None
    animation = QVariantAnimation(owner)
    animation.setDuration(duration_ms)
    animation.setEasingCurve(deceleration_curve())
    animation.setStartValue(start)
    animation.setEndValue(end)
    animation.valueChanged.connect(apply)
    animation.start(QAbstractAnimation.DeleteWhenStopped)
    return animation


def start_pulse(widget: QWidget) -> None:
    """Let ``widget`` breathe (opacity 1 → PULSE_LOW → 1) until :func:`stop_pulse`."""
    if not motion_on() or getattr(widget, "_motion_pulse", None) is not None:
        return
    effect = QGraphicsOpacityEffect(widget)
    widget.setGraphicsEffect(effect)
    animation = QPropertyAnimation(effect, b"opacity", widget)
    animation.setDuration(PULSE_MS)
    animation.setKeyValueAt(0.0, 1.0)
    animation.setKeyValueAt(0.5, PULSE_LOW)
    animation.setKeyValueAt(1.0, 1.0)
    animation.setEasingCurve(QEasingCurve.InOutSine)
    animation.setLoopCount(-1)
    animation.start()
    widget._motion_pulse = animation


def stop_pulse(widget: QWidget) -> None:
    """End a pulse started by :func:`start_pulse`; no-op without one."""
    animation = getattr(widget, "_motion_pulse", None)
    if animation is None:
        return
    animation.stop()
    animation.deleteLater()
    widget._motion_pulse = None
    widget.setGraphicsEffect(None)


def fade_in(widget: QWidget, duration_ms: int = FAST_MS) -> QPropertyAnimation | None:
    """Fade a visible widget in from FADE_FROM; skipped when motion is off or an effect is set."""
    if not motion_on() or not widget.isVisible() or widget.graphicsEffect() is not None:
        return None
    effect = QGraphicsOpacityEffect(widget)
    effect.setOpacity(FADE_FROM)
    widget.setGraphicsEffect(effect)
    animation = QPropertyAnimation(effect, b"opacity", widget)
    animation.setDuration(duration_ms)
    animation.setEasingCurve(deceleration_curve())
    animation.setStartValue(FADE_FROM)
    animation.setEndValue(1.0)

    def _clear() -> None:
        # Remove the effect afterwards so the widget renders without an offscreen pass.
        if widget.graphicsEffect() is effect:
            widget.setGraphicsEffect(None)

    animation.finished.connect(_clear)
    animation.start(QAbstractAnimation.DeleteWhenStopped)
    return animation
