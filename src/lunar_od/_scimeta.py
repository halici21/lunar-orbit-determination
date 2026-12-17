# Adapted from YKN, https://github.com/ayberkdt/YKN, file src/ykn/citations/scimeta.py at commit
# 85d2929b82451bea52e33f2a277083c8a0fdc247 (2026-12-14). Copyright (c) 2026 ayberkdt, BSD 3-Clause
# licence, text in LICENSES/YKN.txt.
# Changed for Lunar OD: ``typing.get_overloads`` is optional, so that the file works on Python 3.10.
# Paths in the text below (decisions/, provenance/, architecture/, tests/unit/) are paths in the YKN repository.
# How Lunar OD uses the decorators: docs/development/source-metadata.md.
"""Metadata-only decorators: ``source``, ``scientific_method``, ``infrastructure``.

This module is the decorator half of the citation layer and, at the same time,
the vendorable shim of integration mode M1 (decisions/ADR-0002): it imports
nothing but the standard library and nothing from ``ykn``, so a project may
copy this single file into its own package as ``_scimeta.py`` and annotate
methods without a runtime dependency. ``tests/unit/test_scimeta.py`` keeps it
self-contained.

Contract (provenance/01_citations.md, decorator contract):

* a decorator returns the *same* object it was given; nothing is wrapped, so
  the signature, ``inspect`` predicates (coroutine, generator), identity and
  hot-path cost of the callable are unchanged;
* it computes nothing, validates nothing beyond its own arguments, reads or
  writes no file and opens no connection;
* metadata is frozen when attached (mappings become read-only proxies, lists
  become tuples) and :func:`metadata_of` returns an independent, mutable copy.

Support matrix (each row is tested in ``tests/unit/test_scimeta.py``):

=====================================  =====================================
Target                                  Behaviour
=====================================  =====================================
function, method, async function,       metadata on the object itself
generator, async generator
``staticmethod``/``classmethod``        metadata on the underlying ``__func__``;
(decorator above or below)              the descriptor itself is returned
``property`` (decorator above)          metadata on ``fget``; the property is
                                        returned; a property without a getter
                                        is a ``TypeError``
class                                   metadata in the class's own namespace;
                                        subclasses do not inherit it
callable instance, ``functools.partial`` metadata on that object, never on the
                                        callable it wraps
object without attribute storage        ``TypeError`` suggesting a sidecar
(``len``, ``__slots__`` instances)      manifest (mode M0)
an ``@overload`` stub (decorator        ``TypeError``: decorate the
above ``@overload``)                    implementation; a decorator *below*
                                        ``@overload`` cannot be detected at run
                                        time and is left to the static scanner
module reload, concurrent imports       no global state: a reloaded module gets
                                        fresh metadata, threads do not interact
=====================================  =====================================

Errors carry the diagnostic code of architecture/03_data_model.md in their
message where one exists (``SE2002`` for conflicting links); they are plain
``ValueError``/``TypeError`` so that the shim stays a single file.

Trust boundary: the ``_scimeta`` attribute is ordinary Python state and any
code in the process can replace it. Runtime metadata is a convenience for
introspection, never evidence; the authoritative record is the static catalog
built from source text, and no policy decision rests on this module.
"""

from __future__ import annotations

import re
import typing
from collections.abc import Callable, Mapping
from types import FunctionType, MappingProxyType
from typing import Any, TypeVar

__all__ = [
    "ATTR",
    "PROTOCOL_VERSION",
    "RELATIONS",
    "REVIEW_STATUSES",
    "infrastructure",
    "metadata_of",
    "scientific_method",
    "source",
]

T = TypeVar("T")

#: ``typing.get_overloads`` exists from Python 3.11; on 3.10 an ``@overload`` stub is not detected.
_get_overloads = getattr(typing, "get_overloads", lambda _: ())

#: Name of the single attribute that holds the metadata (extension protocol).
ATTR = "_scimeta"
#: Version of the metadata layout; compared by the M1 copy check.
PROTOCOL_VERSION = "1"

REVIEW_STATUSES = frozenset(
    {"pending", "locator_checked", "equation_read", "mapping_reviewed", "disputed"}
)
RELATIONS = frozenset({"implements", "approximates", "adapts", "uses_constants", "background"})

#: Identifier patterns, verbatim from architecture/03_data_model.md. They are
#: written out here (not imported from ``ykn._core.identifiers``) so that this
#: file can be copied alone; ``tests/unit/test_scimeta.py`` checks that they
#: stay equal to ``ykn._core.identifiers.PATTERNS``.
METHOD_ID_PATTERN = r"^[a-z][a-z0-9_]*(\.[a-z][a-z0-9_]*){1,5}$"
OPERATION_PATTERN = METHOD_ID_PATTERN
REFERENCE_ID_PATTERN = r"^REF-[A-Z0-9]+(-[A-Z0-9]+)*$"

_METHOD_ID_RE = re.compile(METHOD_ID_PATTERN)
_OPERATION_RE = re.compile(OPERATION_PATTERN)
_REFERENCE_ID_RE = re.compile(REFERENCE_ID_PATTERN)

_EMPTY: Mapping[str, Any] = MappingProxyType(
    {"protocol": PROTOCOL_VERSION, "method": None, "sources": (), "infrastructure": None}
)


def _freeze(value: Any, path: str) -> Any:
    """Return a read-only copy of a JSON-like value; reject anything else.

    Floats are refused because hashed records carry decimals as strings
    (decisions/ADR-0004, profile SE-CJ1).
    """
    if value is None or isinstance(value, bool | int | str):
        return value
    if isinstance(value, float):
        raise TypeError(f"{path}: write decimal values as strings (SE-CJ1), not floats")
    if isinstance(value, list | tuple):
        return tuple(_freeze(item, f"{path}[{i}]") for i, item in enumerate(value))
    if isinstance(value, Mapping):
        out: dict[str, Any] = {}
        for key, item in value.items():
            if not isinstance(key, str):
                raise TypeError(f"{path}: keys must be strings")
            out[key] = _freeze(item, f"{path}.{key}")
        return MappingProxyType(out)
    raise TypeError(f"{path}: unsupported metadata value of type {type(value).__name__}")


def _thaw(value: Any) -> Any:
    if isinstance(value, Mapping):
        return {key: _thaw(item) for key, item in value.items()}
    if isinstance(value, tuple):
        return [_thaw(item) for item in value]
    return value


def _holder(obj: Any) -> Any:
    """The object that carries the metadata of ``obj`` (see the support matrix)."""
    if isinstance(obj, staticmethod | classmethod):
        return obj.__func__
    if isinstance(obj, property):
        if obj.fget is None:
            raise TypeError("a property without a getter cannot carry metadata")
        return obj.fget
    return obj


def _current(holder: Any) -> Mapping[str, Any]:
    # Every holder is read from its own namespace (``__dict__``) only: a
    # subclass never sees the metadata of its base class, and an instance of a
    # marked class never inherits the class's metadata through attribute
    # lookup. An object without ``__dict__`` carries no metadata.
    namespace = getattr(holder, "__dict__", None)
    found = namespace.get(ATTR) if isinstance(namespace, Mapping) else None
    return found if isinstance(found, Mapping) else _EMPTY


def _attach(obj: T, change: Callable[[Mapping[str, Any]], Mapping[str, Any]]) -> T:
    holder = _holder(obj)
    if isinstance(holder, FunctionType) and holder in _get_overloads(holder):
        raise TypeError("decorate the implementation, not an @overload stub")
    meta = dict(_current(holder))
    meta.update(change(meta))
    try:
        setattr(holder, ATTR, MappingProxyType(meta))
    except (AttributeError, TypeError) as exc:
        raise TypeError(
            f"cannot attach metadata to {obj!r}; declare it in a sidecar manifest (mode M0)"
        ) from exc
    return obj


def _identifier(name: str, value: object, pattern: re.Pattern[str]) -> str:
    """Return ``value`` unchanged if the whole string matches ``pattern``.

    The value is not stripped: an identifier with surrounding whitespace or a
    trailing newline is invalid (``SE1001``), exactly as in the data model.
    """
    if not isinstance(value, str) or pattern.fullmatch(value) is None:
        raise ValueError(f"SE1001: invalid {name}: {value!r}")
    return value


def _nonempty(name: str, value: object) -> str:
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value.strip()


_LINK_FIELDS = ("reference_id", "where", "review", "relation", "note")


def _link_key(link: Mapping[str, Any]) -> tuple[tuple[bool, str], ...]:
    # ``None`` sorts before every locator, so the order is total and stable.
    return tuple((link[k] is not None, link[k] or "") for k in _LINK_FIELDS)


def source(
    reference_id: str,
    *,
    where: str | None,
    review: str = "pending",
    relation: str = "implements",
    note: str = "",
) -> Callable[[T], T]:
    """Link a callable to a reference. Repeatable and order-independent.

    ``where`` is the locator in the source (``"eq. 3.12"``), or ``None`` while
    it has not been read; a link without a locator can only be ``pending``.
    An identical link is idempotent; the same reference and locator with any
    other difference is a conflict (``SE2002``).
    """
    reference_id = _identifier("reference_id", reference_id, _REFERENCE_ID_RE)
    if where is not None:
        where = _nonempty("where", where)
    if review not in REVIEW_STATUSES:
        raise ValueError(f"invalid review status: {review!r}")
    if relation not in RELATIONS:
        raise ValueError(f"invalid relation: {relation!r}")
    if where is None and review != "pending":
        raise ValueError("a link without a locator can only be 'pending'")
    if not isinstance(note, str):
        raise TypeError("note must be a string")
    link = MappingProxyType(
        {
            "reference_id": reference_id,
            "where": where,
            "review": review,
            "relation": relation,
            "note": note,
        }
    )

    def change(meta: Mapping[str, Any]) -> Mapping[str, Any]:
        if meta["infrastructure"] is not None:
            raise ValueError("an infrastructure exemption cannot carry sources")
        links: tuple[Mapping[str, Any], ...] = meta["sources"]
        for other in links:
            if other == link:
                return {}  # an exact duplicate is idempotent
            if (other["reference_id"], other["where"]) == (reference_id, where):
                raise ValueError(f"SE2002: conflicting links for {reference_id!r} at {where!r}")
        return {"sources": tuple(sorted((*links, link), key=_link_key))}

    def decorate(obj: T) -> T:
        return _attach(obj, change)

    return decorate


def scientific_method(method_id: str, *, operation: str, **spec: Any) -> Callable[[T], T]:
    """Declare the method identity. Exactly one per callable.

    ``spec`` holds further constant metadata (JSON-like values; decimals as
    strings). It is copied and frozen, so later changes to the caller's
    objects do not reach the metadata.
    """
    method_id = _identifier("method_id", method_id, _METHOD_ID_RE)
    operation = _identifier("operation", operation, _OPERATION_RE)
    frozen = _freeze({"method_id": method_id, "operation": operation, **spec}, "method")

    def change(meta: Mapping[str, Any]) -> Mapping[str, Any]:
        if meta["method"] is not None:
            raise ValueError("a callable declares exactly one method_id")
        if meta["infrastructure"] is not None:
            raise ValueError("an infrastructure exemption cannot be a scientific method")
        return {"method": frozen}

    def decorate(obj: T) -> T:
        return _attach(obj, change)

    return decorate


def infrastructure(reason: str) -> Callable[[T], T]:
    """Exempt a public symbol that performs no scientific computation."""
    reason = _nonempty("reason", reason)

    def change(meta: Mapping[str, Any]) -> Mapping[str, Any]:
        if meta["method"] is not None or meta["sources"]:
            raise ValueError("a scientific method cannot be exempted as infrastructure")
        if meta["infrastructure"] not in (None, reason):
            raise ValueError("a symbol carries exactly one infrastructure reason")
        return {"infrastructure": reason}

    def decorate(obj: T) -> T:
        return _attach(obj, change)

    return decorate


def metadata_of(obj: object) -> dict[str, Any] | None:
    """Return an independent, mutable copy of the attached metadata, or ``None``.

    Descriptors are looked through exactly as the decorators attach:
    ``staticmethod``/``classmethod`` to ``__func__``, ``property`` to ``fget``.
    Links are returned as a list of mappings in a canonical order.
    """
    try:
        holder = _holder(obj)
    except TypeError:
        return None
    current = _current(holder)
    return None if current is _EMPTY else _thaw(current)
