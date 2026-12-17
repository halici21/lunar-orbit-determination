"""Write ``docs/references.bib`` as a YKN reference store (JSON).

``docs/references.bib`` is the only bibliography of this repository. The decorators of
``lunar_od._scimeta`` and the checks of YKN (https://github.com/ayberkdt/YKN) need a
``REF-...`` identifier for each source; this tool derives it from the BibTeX key and writes the
store that ``[tool.ykn]`` in ``pyproject.toml`` names. The output is generated and not tracked.

Usage::

    python tools/export_references.py                  # .science/references.json
    python tools/export_references.py --output FILE
"""
from __future__ import annotations

import argparse
from collections.abc import Iterator
import json
from pathlib import Path
import re
import unicodedata

__all__ = ["BibliographyError", "build_store", "parse_bibtex", "reference_id"]

ROOT = Path(__file__).resolve().parents[1]
BIBLIOGRAPHY = ROOT / "docs" / "references.bib"
OUTPUT = ROOT / ".science" / "references.json"

_KINDS = {"article": "article", "inproceedings": "article", "book": "book", "techreport": "report",
          "phdthesis": "thesis", "mastersthesis": "thesis"}
_ACCENTS = {"'": "\u0301", "`": "\u0300", '"': "\u0308", "^": "\u0302", "~": "\u0303"}
_ACCENT = re.compile(r"\\(['`\"^~])\s*\{?\s*(\\i(?![A-Za-z])|[A-Za-z])\s*\}?")
_ENTRY = re.compile(r"^@(\w+)\s*\{\s*([^,\s]+)\s*,", re.MULTILINE)
_FIELD = re.compile(r"\s*,?\s*(\w+)\s*=\s*")


class BibliographyError(ValueError):
    """The bibliography cannot be converted."""


def reference_id(key: str) -> str:
    """The YKN identifier of a BibTeX key: ``nist_sp811_2008`` gives ``REF-NIST-SP811-2008``."""
    body = re.sub(r"[^A-Z0-9]+", "-", key.upper()).strip("-")
    if not body:
        raise BibliographyError(f"no identifier can be formed from the key {key!r}")
    return f"REF-{body}"


def _braced(text: str, start: int) -> int:
    """Index after the brace that closes the one at ``start``."""
    depth = 0
    for i in range(start, len(text)):
        escaped = i > 0 and text[i - 1] == "\\"
        if text[i] == "{" and not escaped:
            depth += 1
        elif text[i] == "}" and not escaped:
            depth -= 1
            if depth == 0:
                return i + 1
    raise BibliographyError(f"unbalanced braces after offset {start}")


def _fields(text: str, at: int, end: int) -> Iterator[tuple[str, str]]:
    while (match := _FIELD.match(text, at, end)) is not None:
        at = match.end()
        if text[at] == "{":
            stop = _braced(text, at)
            value = text[at + 1:stop - 1]
        else:
            bare = re.compile(r"\w+").match(text, at, end)
            if bare is None:
                raise BibliographyError(f"field {match[1]!r}: only {{...}} and bare values are read")
            stop, value = bare.end(), bare[0]
        yield match[1].lower(), re.sub(r"\s+", " ", value).strip()
        at = stop
    if text[at:end].strip(" ,\r\n\t}"):
        raise BibliographyError(f"unread text in an entry: {text[at:end].strip()[:60]!r}")


def parse_bibtex(text: str) -> dict[str, dict[str, str]]:
    """The entries of a BibTeX text by key; ``ENTRYTYPE`` holds the type in lower case."""
    entries: dict[str, dict[str, str]] = {}
    for match in _ENTRY.finditer(text):
        kind, key = match[1].lower(), match[2]
        if key in entries:
            raise BibliographyError(f"the key {key!r} appears twice")
        end = _braced(text, text.index("{", match.start()))
        entries[key] = {"ENTRYTYPE": kind, **dict(_fields(text, match.end(), end))}
    if len(entries) != len(re.findall(r"^@", text, re.MULTILINE)):
        raise BibliographyError("an entry was not read")
    return entries


def _plain(text: str) -> str:
    """LaTeX text of the bibliography as Unicode."""
    text = _ACCENT.sub(lambda m: unicodedata.normalize("NFC", m[2].replace("\\i", "i") + _ACCENTS[m[1]]), text)
    text = re.sub(r"\\url\s*", "", text)
    return re.sub(r"\s+", " ", re.sub(r"\\([&_%#$])", r"\1", text).replace("{", "").replace("}", "")).strip()


def _authors(text: str) -> list[str]:
    parts, depth, start = [], 0, 0
    for i, char in enumerate(text):
        depth += (char == "{") - (char == "}")
        if depth == 0 and text.startswith(" and ", i):
            parts.append(text[start:i])
            start = i + 5
    return [_plain(part) for part in (*parts, text[start:]) if _plain(part)]


def build_store(entries: dict[str, dict[str, str]]) -> list[dict[str, object]]:
    """The YKN reference records (schema 1.0), ordered by identifier.

    ``bibliographic_check`` is always ``unchecked``: the notes of the bibliography say what was
    checked, in words, and this tool does not turn words into a verified status.
    """
    store: dict[str, dict[str, object]] = {}
    for key, entry in entries.items():
        name = reference_id(key)
        if name in store:
            raise BibliographyError(f"{key!r} and {store[name]['aliases']} give the same identifier {name}")
        year = entry.get("year", "")
        identifiers = {field: entry[field] for field in ("doi", "isbn") if entry.get(field)}
        if entry.get("url", "").startswith("https://"):
            identifiers["url"] = entry["url"]
        if not entry.get("title"):
            raise BibliographyError(f"{key!r} has no title")
        store[name] = {
            "schema_version": "1.0",
            "reference_id": name,
            "aliases": [key],
            "kind": _KINDS.get(entry["ENTRYTYPE"], "other"),
            "title": _plain(entry["title"]),
            "authors": _authors(entry.get("author", "")),
            "year": int(year) if re.fullmatch(r"\d{4}", year) else None,
            "edition": None,
            "identifiers": identifiers,
            "license": None,
            "bibliographic_check": {"status": "unchecked", "checked_at": None, "source": None},
        }
    return [store[name] for name in sorted(store)]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Write docs/references.bib as a YKN reference store.")
    parser.add_argument("--output", type=Path, default=OUTPUT)
    output: Path = parser.parse_args(argv).output
    store = build_store(parse_bibtex(BIBLIOGRAPHY.read_text(encoding="utf-8")))
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(store, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(f"{len(store)} references written to {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
