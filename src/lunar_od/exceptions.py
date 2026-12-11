"""Base class of the error types that new ``lunar_od`` code raises (engineering rules, "Code quality").

Common layer: this module imports nothing from ``lunar_od``. Existing modules keep their own
error types; new error types derive from :class:`LunarODError`.
"""
from __future__ import annotations

__all__ = ["LunarODError", "TrackingFileFormatError"]


class LunarODError(Exception):
    """Base class of the error types defined by new ``lunar_od`` modules."""


class TrackingFileFormatError(LunarODError, ValueError):
    """A tracking-data file breaks its format specification; the reader stops instead of guessing."""
