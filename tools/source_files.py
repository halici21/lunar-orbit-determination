"""Check local copies of the cited sources, and list the source links by review status.

``docs/source-files.json`` records, for each file that was opened for a ``@source`` link, its
address, size, SHA-256 and the part that was read. The files themselves are not in the repository.
A matching digest says that a copy is the file that was read; it does not say that the code is right.
The idea comes from YKN (https://github.com/ayberkdt/YKN, ``sources/manifest.json``); no code was copied.

Usage::

    python tools/source_files.py check FOLDER    # exit code 1 when a recorded file is not in FOLDER
    python tools/source_files.py links           # links per review status, those without a second reader
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
import hashlib
import json
from pathlib import Path

__all__ = ["links", "missing", "records"]

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "docs" / "source-files.json"


def records() -> list[dict[str, object]]:
    """The recorded files, in the order of the manifest."""
    return json.loads(MANIFEST.read_text(encoding="utf-8"))


def missing(entries: list[dict[str, object]], folder: Path) -> list[dict[str, object]]:
    """The entries of which ``folder`` (searched recursively, any file name) holds no identical copy."""
    found = {hashlib.sha256(path.read_bytes()).hexdigest() for path in folder.rglob("*") if path.is_file()}
    return [entry for entry in entries if entry["sha256"] not in found]


def links() -> list[tuple[str, int, str, str]]:
    """(file, line, reference identifier, review status) of every ``@source`` in the package."""
    result = []
    for path in sorted((ROOT / "src" / "lunar_od").rglob("*.py")):
        for node in ast.walk(ast.parse(path.read_text(encoding="utf-8"))):
            for call in getattr(node, "decorator_list", []):
                if isinstance(call, ast.Call) and getattr(call.func, "id", "") == "source":
                    status = {k.arg: k.value for k in call.keywords}.get("review")
                    result.append((path.name, call.lineno, ast.literal_eval(call.args[0]),
                                   "pending" if status is None else ast.literal_eval(status)))
    return result


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Check the files and the review status of the cited sources.")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("check").add_argument("folder", type=Path)
    commands.add_parser("links")
    args = parser.parse_args(argv)
    if args.command == "links":
        found = links()
        for status, count in sorted(Counter(link[3] for link in found).items()):
            print(f"{status}: {count}")
        for name, line, reference, status in found:
            if status != "mapping_reviewed":
                print(f"  no second reader: {name}:{line} {reference} ({status})")
        return 0
    if not args.folder.is_dir():
        parser.error(f"not a folder: {args.folder}")
    entries = records()
    absent = missing(entries, args.folder)
    for entry in absent:
        print(f"no identical copy: {entry['key']} {entry['url']}")
    print(f"{len(entries) - len(absent)} of {len(entries)} recorded files found")
    return 1 if absent else 0


if __name__ == "__main__":
    raise SystemExit(main())
