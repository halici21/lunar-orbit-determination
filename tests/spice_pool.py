"""WP7.3 (REQ-SW-004, TST-05): save and restore the shared SPICE kernel pool.

The CSPICE kernel pool is process-global. A test that clears it or furnishes a
selective set changes what every later test sees, so the suite passed only in
one order. Tests never call ``kclear()`` themselves; they use this module:

* :func:`snapshot` lists the kernels furnished at top level (files a meta-kernel
  furnishes are left out: re-furnishing the meta-kernel loads them again);
* :func:`restore` makes the pool equal to a snapshot again (no-op when it is);
* :func:`furnish_only` gives a selective pool for the duration of a ``with`` block.

``tests/conftest.py`` restores the pool after every test and every module that
leaves it changed, so one test's pool cannot leak into another.

Limitation: pool variables written with ``pdpool``/``pcpool``/``pipool`` are not
part of a snapshot; a test that writes one restores it itself.
"""
from __future__ import annotations

from collections.abc import Iterable, Iterator
from contextlib import contextmanager
from pathlib import Path

__all__ = ["snapshot", "restore", "furnish_only"]


def _spice():
    import spiceypy

    return spiceypy


def snapshot() -> tuple[str, ...]:
    """The kernel files furnished at top level, in furnish order."""
    spice = _spice()
    files = []
    for index in range(spice.ktotal("ALL")):
        file, _kind, source, _handle = spice.kdata(index, "ALL")
        if not source:
            files.append(file)
    return tuple(files)


def restore(saved: tuple[str, ...]) -> bool:
    """Make the pool equal to ``saved``; return True when it had to be changed."""
    if snapshot() == tuple(saved):
        return False
    spice = _spice()
    spice.kclear()
    for file in saved:
        spice.furnsh(file)
    return True


@contextmanager
def furnish_only(kernel_dir: Path | str, names: Iterable[str]) -> Iterator[None]:
    """Run the block with exactly ``names`` (relative to ``kernel_dir``) furnished."""
    saved = snapshot()
    spice = _spice()
    try:
        spice.kclear()
        for name in names:
            spice.furnsh(str(Path(kernel_dir) / name))
        yield
    finally:
        restore(saved)
