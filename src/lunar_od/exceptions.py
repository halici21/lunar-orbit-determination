"""Base exception classes of lunar_od.

The engineering rules (``.claude/rules/engineering-rules.md``, "Code quality") ask every new error type to
derive from one base class defined here. Existing error types elsewhere in the package keep their bases
(ratchet rule); new ones start here.
"""
from __future__ import annotations

__all__ = ["LunarOdError", "TrackingFileFormatError"]


class LunarOdError(Exception):
    """Base class of every new lunar_od error type."""


class TrackingFileFormatError(LunarOdError, ValueError):
    """A tracking-data file breaks its format specification; the reader stops instead of guessing."""
