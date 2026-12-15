"""Plan, record and compare the desktop page captures in ``docs/images/pages`` (no Qt).

``tools/capture_desktop_pages.py`` renders the pages; this module says which captures
exist, which fonts they were drawn with and whether two captures are equal. Every
workspace location of ``services.navigation`` is captured at each size of ``SIZES_PX`` on
each palette, so a new page without a capture is an error, not a gap.

The comparison is exact: text is drawn from the fonts of the machine by Qt's own raster
engine, so on the recorded fonts a changed pixel is a changed page. On other fonts (other
Windows versions, the hosted runners) the pixels say nothing about the application;
``font_problem`` names that case.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import sys

import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "desktop_app") not in sys.path:
    sys.path.insert(0, str(ROOT / "desktop_app"))

from services.navigation import TITLES  # noqa: E402
from styles.appearance import PALETTES  # noqa: E402

__all__ = ["CAPTURE_DIR", "FONT_FILES", "MANIFEST_NAME", "MANIFEST_SCHEMA", "SIZES_PX", "Difference", "PageCapture",
           "compare_captures", "file_sha256", "font_hashes", "font_problem", "fonts_folder", "planned_captures",
           "read_manifest", "write_manifest"]

CAPTURE_DIR = ROOT / "docs" / "images" / "pages"
MANIFEST_NAME = "captures.json"
MANIFEST_SCHEMA = "lunar-od-page-captures-v1"
#: Window sizes of design brief §10, package D7.
SIZES_PX: tuple[tuple[int, int], ...] = ((1440, 900), (1024, 700))
#: Files behind the families that the stylesheet, the painters and the log ask for, and
#: the symbol fonts that Qt falls back to for ◐, ✓ and ↺.
FONT_FILES: tuple[str, ...] = ("segoeui.ttf", "segoeuib.ttf", "seguisb.ttf", "SegUIVar.ttf", "CascadiaMono.ttf",
                               "consola.ttf", "consolab.ttf", "seguisym.ttf", "seguiemj.ttf")


@dataclass(frozen=True)
class PageCapture:
    """One committed picture: a workspace location at one window size on one palette."""

    location: str
    size_px: tuple[int, int]
    palette: str

    def __post_init__(self) -> None:
        if self.location not in TITLES:
            raise ValueError(f"unknown workspace location {self.location!r}")
        if self.size_px not in SIZES_PX:
            raise ValueError(f"{self.size_px} is not a capture size")
        if self.palette not in PALETTES:
            raise ValueError(f"unknown palette {self.palette!r}")

    @property
    def file_name(self) -> str:
        width, height = self.size_px
        return f"{self.location}-{width}x{height}-{self.palette}.png".replace("_", "-")


@dataclass(frozen=True)
class Difference:
    """How one capture differs from the committed one; ``box_px`` is left, top, right, bottom."""

    file_name: str
    reason: str
    changed_px: int = 0
    box_px: tuple[int, int, int, int] | None = None

    def __str__(self) -> str:
        where = f", {self.changed_px} px inside {self.box_px}" if self.box_px else ""
        return f"{self.file_name}: {self.reason}{where}"


def planned_captures(palette: str | None = None) -> tuple[PageCapture, ...]:
    """Every capture that must exist, in render order; only ``palette`` when it is given."""
    palettes = tuple(PALETTES) if palette is None else (palette,)
    return tuple(PageCapture(location, size, name)
                 for name in palettes for size in SIZES_PX for location in TITLES)


def file_sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fonts_folder() -> Path:
    """The Windows font folder that the offscreen Qt platform reads."""
    return Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"


def font_hashes(folder: Path | None = None) -> dict[str, str | None]:
    """SHA-256 of each font file in ``FONT_FILES``; ``None`` for a file that is not installed."""
    folder = folder or fonts_folder()
    return {name: file_sha256(folder / name) if (folder / name).is_file() else None for name in FONT_FILES}


def font_problem(recorded: dict[str, str | None], installed: dict[str, str | None] | None = None) -> str | None:
    """Why this machine cannot judge the pixels, or ``None`` when its fonts are the recorded ones."""
    installed = font_hashes() if installed is None else installed
    changed = sorted(name for name in recorded.keys() | installed.keys()
                     if recorded.get(name) != installed.get(name))
    return "other font files than the recorded ones: " + ", ".join(changed) if changed else None


def _pixels(path: Path) -> np.ndarray:
    with Image.open(path) as image:
        return np.asarray(image.convert("RGB"))


def compare_captures(reference: Path, current: Path, diff_dir: Path | None = None) -> tuple[Difference, ...]:
    """Every planned capture of ``current`` that is not pixel-equal to ``reference``.

    For a changed picture, ``diff_dir`` receives a copy whose unchanged pixels are faded.
    """
    differences = []
    for capture in planned_captures():
        name = capture.file_name
        missing = [str(folder) for folder in (reference, current) if not (folder / name).is_file()]
        if missing:
            differences.append(Difference(name, "missing in " + " and ".join(missing)))
            continue
        before, after = _pixels(reference / name), _pixels(current / name)
        if before.shape != after.shape:
            differences.append(Difference(name, f"size {before.shape[1::-1]} became {after.shape[1::-1]}"))
            continue
        changed = np.any(before != after, axis=2)
        if not changed.any():
            continue
        rows, columns = np.flatnonzero(changed.any(axis=1)), np.flatnonzero(changed.any(axis=0))
        box = (int(columns[0]), int(rows[0]), int(columns[-1]) + 1, int(rows[-1]) + 1)
        differences.append(Difference(name, "pixels changed", int(changed.sum()), box))
        if diff_dir is not None:
            diff_dir.mkdir(parents=True, exist_ok=True)
            faded = np.where(changed[..., None], after, 128 + (after // 8)).astype(np.uint8)
            Image.fromarray(faded).save(diff_dir / name)
    return tuple(differences)


def write_manifest(folder: Path, versions: dict[str, str], horizontal_scroll_px: dict[str, int]) -> Path:
    """Record the fonts, the toolkit versions and each capture's hash and sideways scroll range."""
    names = [capture.file_name for capture in planned_captures()]
    payload = {
        "schema": MANIFEST_SCHEMA,
        "command": "python tools/capture_desktop_pages.py --update",
        "fonts_sha256": font_hashes(),
        "versions": versions,
        "captures": {name: {"sha256": file_sha256(folder / name),
                            "horizontal_scroll_px": horizontal_scroll_px[name]} for name in names},
    }
    path = folder / MANIFEST_NAME
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8", newline="\n")
    return path


def read_manifest(folder: Path = CAPTURE_DIR) -> dict:
    manifest = json.loads((folder / MANIFEST_NAME).read_text(encoding="utf-8"))
    if manifest.get("schema") != MANIFEST_SCHEMA:
        raise ValueError(f"{folder / MANIFEST_NAME}: unsupported schema {manifest.get('schema')!r}")
    return manifest
