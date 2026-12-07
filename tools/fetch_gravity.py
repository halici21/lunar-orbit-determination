"""Place the SHA-256-verified lunar gravity fields the ``gravity`` CI tests need.

    python tools/fetch_gravity.py --dest outputs/gravity
    python tools/fetch_gravity.py --dest <root> --source-dir <dir> [--source-dir <dir> ...]

The files are never committed. Each one is taken, in this order, from: a valid copy
already in ``--dest`` (the CI cache), each ``--source-dir`` (the file at its layout
path ``<dir>/<relative path>``, then flat ``<dir>/<file name>``), and the project's
pre-release asset (:data:`ASSET_BASE_URL` + file name). Every copy must match its
pinned SHA-256 and size; otherwise the tool exits 1 with the reason, so a gravity
tier fails with a clear message and never skips (REQ-SW-003).

A local run fills a gravity root from the owner's copies without a download, e.g.
``--dest <root> --source-dir ../python_port/data/gravity --source-dir ../_archive/data``,
and then points ``LUNAR_OD_GRAVITY_ROOT`` at ``<root>``.

Sources (the assets are byte-identical copies of these public NASA PDS products,
GRAIL Level-2 SHADR archive GRAIL-L-LGRS-5-RDR-V1.0,
https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1.0/grail_1001/shadr/):

* GL1800F: product JGGRX_1800F_SHA, JPL, release 2017-06-28.
* GRGM1200A: product GGGRX_1200A_SHA (ORIGINAL_PRODUCT_ID GRGM1200A), GSFC, created
  2016-03-01, released 2016-04-01.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import hashlib
from pathlib import Path
import shutil
import sys
import urllib.request


@dataclass(frozen=True)
class GravityFile:
    """One pinned gravity-field file below the gravity root."""

    name: str
    #: Path below the gravity root that tests read (lunar_od.project_paths.GRAVITY_FIELD_FILES).
    relative_path: Path
    sha256: str
    size_bytes: int


#: GL1800F SHA-256 as recorded in the local data inventory (data/gravity/gl1800f/SHA256SUMS.txt).
GL1800F = GravityFile(
    "GL1800F", Path("gl1800f") / "jggrx_1800f_sha.tab",
    "d2a552067a78bf1d2755807ae14ee1d6843a8f6a4228e01ce59a665516738fec", 197_969_644,
)
#: GRGM1200A SHA-256 of the owner's PDS copy (_archive/data/gggrx_1200a_sha.tab), published 2026-12-06.
GRGM1200A = GravityFile(
    "GRGM1200A", Path("grgm1200a") / "gggrx_1200a_sha.tab",
    "fa04c3dce9376948ad243f3df74144e2602f12d183ea4d179604ed0a79da7ded", 88_059_844,
)
FILES: tuple[GravityFile, ...] = (GL1800F, GRGM1200A)
ASSET_BASE_URL = "https://github.com/halici21/lunar-orbit-determination/releases/download/ci-gravity-2026-12-04/"


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _valid(path: Path, spec: GravityFile) -> bool:
    return path.is_file() and path.stat().st_size == spec.size_bytes and sha256_of(path) == spec.sha256


def _download(url: str, target: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "lunar-od-gravity-fetch"})
    with urllib.request.urlopen(request, timeout=900) as response, target.open("wb") as handle:  # noqa: S310
        shutil.copyfileobj(response, handle, 1 << 20)


def _local_source(spec: GravityFile, source_dirs: tuple[Path, ...]) -> Path | None:
    for directory in source_dirs:
        for candidate in (directory / spec.relative_path, directory / spec.relative_path.name):
            if _valid(candidate, spec):
                return candidate
    return None


def assemble_file(dest: Path, spec: GravityFile, source_dirs: tuple[Path, ...] = (),
                  base_url: str = ASSET_BASE_URL) -> str | None:
    """Place one verified file under ``dest``; return None, or the reason it is not there."""
    target = dest / spec.relative_path
    if _valid(target, spec):
        print(f"{target}: already verified", flush=True)
        return None
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + ".part")
    local = _local_source(spec, source_dirs)
    if local is not None:
        shutil.copyfile(local, partial)
        origin = str(local)
    else:
        url = base_url + spec.relative_path.name
        try:
            _download(url, partial)
        except OSError as exc:
            partial.unlink(missing_ok=True)
            return f"{spec.relative_path}: download from {url} failed ({exc})"
        origin = url
    if not _valid(partial, spec):
        got = sha256_of(partial) if partial.is_file() else "missing"
        partial.unlink(missing_ok=True)
        return f"{spec.relative_path}: SHA-256 {got} from {origin} is not the pinned {spec.sha256}"
    partial.replace(target)
    print(f"{target}: verified (from {origin})", flush=True)
    return None


def assemble(dest: Path, source_dirs: tuple[Path, ...] = (), base_url: str = ASSET_BASE_URL,
             files: tuple[GravityFile, ...] = FILES) -> list[str]:
    """Place every verified file under ``dest``; return the reasons for the files not there."""
    problems = (assemble_file(dest, spec, source_dirs, base_url) for spec in files)
    return [problem for problem in problems if problem is not None]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dest", type=Path, required=True, help="gravity root to fill (LUNAR_OD_GRAVITY_ROOT)")
    parser.add_argument("--source-dir", type=Path, action="append", default=[],
                        help="local directory to copy from first (repeatable)")
    parser.add_argument("--base-url", default=ASSET_BASE_URL,
                        help="download directory URL ending in '/' (default: the pinned pre-release)")
    args = parser.parse_args(argv)
    problems = assemble(args.dest, tuple(args.source_dir), args.base_url, FILES)
    for problem in problems:
        print("FAIL (REQ-SW-003): " + problem, file=sys.stderr)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
