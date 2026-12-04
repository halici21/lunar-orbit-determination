"""Place the SHA-256-verified GL1800F gravity field the ``gravity`` CI tests need.

    python tools/fetch_gravity.py --dest outputs/gravity
    python tools/fetch_gravity.py --dest outputs/gravity --source-dir <dir holding gl1800f/>

The file is never committed. It is taken, in this order, from: a valid copy already in
``--dest`` (the CI cache), ``--source-dir``, and the project's pre-release asset
(:data:`ASSET_URL`). The copy must match :data:`SHA256`; otherwise the tool exits 1
with the reason, so a gravity tier fails with a clear message and never skips
(REQ-SW-003).

Source: NASA PDS Geosciences Node, GRAIL Level-2 SHADR archive, product
JGGRX_1800F_SHA (GL1800F, release 2017-06-28),
https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-5-rdr-v1.0/grail_1001/shadr/ .
The asset is a byte-identical copy of that public PDS product.
"""
from __future__ import annotations

import argparse
import hashlib
from pathlib import Path
import shutil
import sys
import urllib.request

#: Path below the gravity root that tests read (lunar_od.project_paths.gravity_data_root).
RELATIVE_PATH = Path("gl1800f") / "jggrx_1800f_sha.tab"
#: SHA-256 of the PDS product, as recorded in the local data inventory (data/gravity/gl1800f/SHA256SUMS.txt).
SHA256 = "d2a552067a78bf1d2755807ae14ee1d6843a8f6a4228e01ce59a665516738fec"
SIZE_BYTES = 197_969_644
ASSET_URL = (
    "https://github.com/halici21/lunar-orbit-determination/releases/download/"
    "ci-gravity-2026-12-04/jggrx_1800f_sha.tab"
)


def sha256_of(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def _valid(path: Path) -> bool:
    return path.is_file() and path.stat().st_size == SIZE_BYTES and sha256_of(path) == SHA256


def _download(url: str, target: Path) -> None:
    request = urllib.request.Request(url, headers={"User-Agent": "lunar-od-gravity-fetch"})
    with urllib.request.urlopen(request, timeout=900) as response, target.open("wb") as handle:  # noqa: S310
        shutil.copyfileobj(response, handle, 1 << 20)


def assemble(dest: Path, source_dir: Path | None = None, url: str = ASSET_URL) -> str | None:
    """Place the verified file under ``dest``; return None, or the reason it is not there."""
    target = dest / RELATIVE_PATH
    if _valid(target):
        print(f"{target}: already verified", flush=True)
        return None
    target.parent.mkdir(parents=True, exist_ok=True)
    partial = target.with_name(target.name + ".part")
    if source_dir is not None and _valid(source_dir / RELATIVE_PATH):
        shutil.copyfile(source_dir / RELATIVE_PATH, partial)
        origin = str(source_dir / RELATIVE_PATH)
    else:
        try:
            _download(url, partial)
        except OSError as exc:
            partial.unlink(missing_ok=True)
            return f"{RELATIVE_PATH}: download from {url} failed ({exc})"
        origin = url
    if not _valid(partial):
        got = sha256_of(partial) if partial.is_file() else "missing"
        partial.unlink(missing_ok=True)
        return f"{RELATIVE_PATH}: SHA-256 {got} from {origin} is not the pinned {SHA256}"
    partial.replace(target)
    print(f"{target}: verified (from {origin})", flush=True)
    return None


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--dest", type=Path, required=True, help="gravity root to fill (LUNAR_OD_GRAVITY_ROOT)")
    parser.add_argument("--source-dir", type=Path, help="local gravity root to copy from first")
    parser.add_argument("--url", default=ASSET_URL, help="download URL (default: the pinned pre-release asset)")
    args = parser.parse_args(argv)
    problem = assemble(args.dest, args.source_dir, args.url)
    if problem:
        print("FAIL (REQ-SW-003): " + problem, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
