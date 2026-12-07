"""WP7.3 (REQ-SW-004, TST-05): save and restore the external campaign module's globals.

The campaign module ``od_gravity_covariance_campaign`` is imported once per session
(tests/conftest.py) and shared by every test. Study code changes its globals in
place: ``phase17_r1od2_core.install_legacy_earth_guard()`` (called by the campaign
worker ``_init()`` functions some tests run in-process) replaces ``get_earth_pos``
and ``get_earth_vel`` with functions that raise. Without a restore, every later
test that reads the legacy Earth table fails, so the suite passed only in one order.

* :func:`snapshot` copies the module's global name bindings (a shallow copy: the
  objects are shared, the bindings are not);
* :func:`restore` rebinds changed names, removes added names and puts back removed
  names; it returns True when it had to change something.

``tests/conftest.py`` restores the module after every test.

Limitation: an in-place change to a mutable global (``C.STATIONS.append(...)``) is
not undone; only rebinding a name is.
"""
from __future__ import annotations

from types import ModuleType
from typing import Any

__all__ = ["snapshot", "restore"]


def snapshot(module: ModuleType) -> dict[str, Any]:
    """The module's global name bindings, as a new dict."""
    return dict(vars(module))


def restore(module: ModuleType, saved: dict[str, Any]) -> bool:
    """Make the module's global name bindings equal to ``saved`` again."""
    namespace = vars(module)
    changed = False
    for name in [n for n in namespace if n not in saved]:
        del namespace[name]
        changed = True
    for name, value in saved.items():
        if name not in namespace or namespace[name] is not value:
            namespace[name] = value
            changed = True
    return changed
