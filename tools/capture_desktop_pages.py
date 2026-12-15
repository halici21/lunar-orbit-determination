"""Render every desktop page at 1440 × 900 and 1024 × 700 and compare with the committed captures.

    python tools/capture_desktop_pages.py --check     # compare with docs/images/pages
    python tools/capture_desktop_pages.py --update    # replace docs/images/pages

The real ``MainWindow`` runs offscreen; no SPICE kernel, network or user setting is read.
The content is fixed, so two renders of the same source are the same pixels:

- the recorded tutorial pair and the LRO record (``docs/media/desktop/data``), staged in a
  temporary workspace folder named ``results`` with fixed file times;
- one recorded environment report (``tests/fixtures/desktop_environment_report.json``) in
  place of the startup check, which would show this machine's folders and clock;
- UTC as the local time zone, motion off, and a text cursor that does not blink.

``--check`` exits with 1 when a capture changed and writes the new picture and a faded
difference picture below ``outputs/desktop_pages``. It exits with 2 when the fonts are not
the recorded ones, because then the pixels do not judge the application.
"""
from __future__ import annotations

import argparse
from collections.abc import Callable
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from typing import TYPE_CHECKING

ROOT = Path(__file__).resolve().parents[1]
for _folder in (ROOT, ROOT / "desktop_app", ROOT / "tools"):
    if str(_folder) not in sys.path:
        sys.path.insert(0, str(_folder))

from page_captures import (  # noqa: E402
    CAPTURE_DIR, MANIFEST_NAME, PageCapture, compare_captures, font_problem, fonts_folder, planned_captures,
    read_manifest, write_manifest)

if TYPE_CHECKING:
    from PyQt5.QtGui import QImage
    from PyQt5.QtWidgets import QApplication, QMainWindow, QWidget

__all__ = ["capture_all", "child_environment", "render_palette"]

RECORDS = ROOT / "docs" / "media" / "desktop" / "data"
ENVIRONMENT_REPORT = ROOT / "tests" / "fixtures" / "desktop_environment_report.json"
TUTORIAL, OTHER_TUTORIAL = "tutorial_seed_41000_ukf_updates.csv", "tutorial_seed_41001_ukf_updates.csv"
#: File time of the staged records, 2026-12-12 18:37:29 UTC: the commit that added the LRO record. Arşiv shows
#: it for that record, which has no creation time of its own; the tutorial runs record theirs.
STAGED_MTIME_UTC_S = 1_797_100_649
TIMEOUT_S = 60.0
#: A page is settled when two pictures this far apart are equal.
SETTLE_INTERVAL_S = 0.15
FACTS_NAME = "horizontal_scroll_px-{palette}.json"
OUTPUT_DIR = ROOT / "outputs" / "desktop_pages"


def child_environment(base: dict[str, str]) -> dict[str, str]:
    """Environment of a render process: offscreen, unscaled, UTC, without this machine's data folders."""
    env = {key: value for key, value in base.items()
           if not key.startswith(("LUNAR_OD_", "QT_")) and key != "PYTHONPATH"}
    env.update(QT_QPA_PLATFORM="offscreen", LUNAR_OD_MOTION="0", TZ="UTC0", PYTHONUTF8="1",
               PYTHONPATH=str(ROOT / "src"))
    if os.name == "nt":
        env["QT_QPA_FONTDIR"] = str(fonts_folder())
    return env


def capture_all(output: Path) -> None:
    """Render every planned capture into ``output`` and write its manifest.

    Each palette gets its own process: as in the application, the palette is applied before
    any page module computes its styles.
    """
    from PyQt5.QtCore import PYQT_VERSION_STR, QT_VERSION_STR
    from importlib.metadata import version
    output.mkdir(parents=True, exist_ok=True)
    scroll: dict[str, int] = {}
    for palette in dict.fromkeys(capture.palette for capture in planned_captures()):
        subprocess.run([sys.executable, str(Path(__file__).resolve()), "--palette", palette, "--output", str(output)],
                       check=True, env=child_environment(dict(os.environ)))
        facts = output / FACTS_NAME.format(palette=palette)
        scroll.update(json.loads(facts.read_text(encoding="utf-8")))
        facts.unlink()
    versions = {"Qt": QT_VERSION_STR, "PyQt5": PYQT_VERSION_STR,
                "pyqtgraph": version("pyqtgraph"), "matplotlib": version("matplotlib")}
    write_manifest(output, versions, scroll)


# ----------------------------------------------------------------------
# Render process: one palette
# ----------------------------------------------------------------------
def _wait(app: QApplication, done: Callable[[], bool], what: str) -> None:
    deadline = time.monotonic() + TIMEOUT_S
    while not done():
        if time.monotonic() > deadline:
            raise TimeoutError(f"{what} did not finish in {TIMEOUT_S:g} s")
        app.processEvents()
        time.sleep(0.01)


def _settled_picture(app: QApplication, window: QMainWindow, location: str) -> QImage:
    """Grab the window once two pictures ``SETTLE_INTERVAL_S`` apart are equal."""
    previous: list[QImage] = []

    def stable() -> bool:
        pause = time.monotonic() + SETTLE_INTERVAL_S
        while time.monotonic() < pause:
            app.processEvents()
            time.sleep(0.005)
        picture = window.grab().toImage()
        same = bool(previous) and picture == previous[0]
        previous[:] = [picture]
        return same

    _wait(app, stable, f"{location}: drawing")
    return previous[0]


def _stage_workspace(folder: Path) -> Path:
    """Copy the recorded runs to ``folder/results`` and make that this process's workspace."""
    results = folder / "results"
    shutil.copytree(RECORDS, results)
    for path in results.rglob("*"):
        os.utime(path, (STAGED_MTIME_UTC_S, STAGED_MTIME_UTC_S))
    os.chdir(folder)
    import services.project_paths as project_paths
    project_paths.RESULTS_DIR = Path("results")  # relative: Arşiv and Ayarlar show it
    return results


def _refuse_error_page(_window: QMainWindow, page_id: str, exc: Exception) -> QWidget:
    """Stands in for ``MainWindow._error_page``: a page that cannot open stops the render."""
    raise RuntimeError(f"{page_id}: the page did not open") from exc


def _open_window(size_px: tuple[int, int], settings_file: Path) -> QMainWindow:
    """A new ``MainWindow`` on its own settings file, with the recorded environment report."""
    from PyQt5.QtCore import QSettings
    import app as desktop
    settings = QSettings(str(settings_file), QSettings.IniFormat)
    desktop.QSettings = lambda *_args, **_kwargs: settings
    desktop.MainWindow._error_page = _refuse_error_page
    window = desktop.MainWindow()
    window._startup_timer.stop()
    window.environment.report = json.loads(ENVIRONMENT_REPORT.read_text(encoding="utf-8"))
    window.environment.changed.emit()
    window.resize(*size_px)
    window.show()
    return window


def _fill_page(app: QApplication, window: QMainWindow, location: str, results: Path) -> None:
    """Give the pages that show a result their recorded one; the others keep their first state."""
    from services.navigation import host_page
    page = window._pages[host_page(location)]
    if location == "comparison":
        page.variable.setCurrentIndex(page.variable.findData("measurement_seed"))
        page.set_files(results / TUTORIAL, results / OTHER_TUTORIAL)
        _wait(app, lambda: page.comparison is not None, "the recorded comparison")
    elif location == "archive":
        _wait(app, lambda: page.model.rowCount() > 0 and not page._jobs, "the archive scan")
        page.table.selectRow(0)


def _horizontal_scroll_px(window: QMainWindow) -> int:
    return int(window.pageScroll.horizontalScrollBar().maximum())


def _render_size(app: QApplication, captures: tuple[PageCapture, ...], output: Path, folder: Path,
                 results: Path) -> dict[str, int]:
    """Render the captures of one window size; return each one's sideways scroll range."""
    window = _open_window(captures[0].size_px, folder / f"{captures[0].size_px[0]}.ini")
    window.open_recorded_tutorial(results / TUTORIAL)
    _wait(app, lambda: window._pages["console"].result is not None, "the recorded tutorial")
    scroll = {}
    for capture in captures:
        window.navigate(capture.location)
        _fill_page(app, window, capture.location, results)
        picture = _settled_picture(app, window, capture.location)
        if not picture.save(str(output / capture.file_name)):
            raise OSError(f"could not write {output / capture.file_name}")
        scroll[capture.file_name] = _horizontal_scroll_px(window)
    window.close()
    app.processEvents()
    return scroll


def render_palette(palette: str, output: Path) -> None:
    """Render one palette in this process; ``capture_all`` starts it with ``child_environment``."""
    from PyQt5.QtGui import QFont
    from PyQt5.QtWidgets import QApplication
    from styles.appearance import apply_palette
    from styles.workspace_light import workspace_stylesheet
    apply_palette(palette)
    app = QApplication([])
    app.setFont(QFont("Segoe UI", 10))
    app.setStyle("Fusion")
    app.setStyleSheet(workspace_stylesheet())
    app.setCursorFlashTime(0)
    captures = planned_captures(palette)
    scroll: dict[str, int] = {}
    start = Path.cwd()
    with tempfile.TemporaryDirectory() as name:
        folder = Path(name).resolve()
        results = _stage_workspace(folder)
        try:
            for size in dict.fromkeys(capture.size_px for capture in captures):
                of_size = tuple(capture for capture in captures if capture.size_px == size)
                scroll.update(_render_size(app, of_size, output, folder, results))
        finally:
            os.chdir(start)  # Windows cannot delete the folder a process stands in
    (output / FACTS_NAME.format(palette=palette)).write_text(json.dumps(scroll), encoding="utf-8")


# ----------------------------------------------------------------------
def _update() -> int:
    with tempfile.TemporaryDirectory() as name:
        capture_all(Path(name))
        CAPTURE_DIR.mkdir(parents=True, exist_ok=True)
        for path in CAPTURE_DIR.glob("*.png"):
            path.unlink()
        for path in Path(name).iterdir():
            shutil.copy2(path, CAPTURE_DIR / path.name)
    print(f"{len(planned_captures())} captures and {MANIFEST_NAME} written to {CAPTURE_DIR.relative_to(ROOT)}")
    return 0


def _check() -> int:
    problem = font_problem(read_manifest()["fonts_sha256"])
    if problem:
        print(f"not comparable: {problem}")
        return 2
    shutil.rmtree(OUTPUT_DIR, ignore_errors=True)
    capture_all(OUTPUT_DIR / "current")
    differences = compare_captures(CAPTURE_DIR, OUTPUT_DIR / "current", OUTPUT_DIR / "difference")
    for difference in differences:
        print(difference)
    print(f"{len(planned_captures()) - len(differences)} of {len(planned_captures())} captures are unchanged")
    return 1 if differences else 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true", help="compare a new render with docs/images/pages")
    action.add_argument("--update", action="store_true", help="replace docs/images/pages with a new render")
    action.add_argument("--palette", help="render one palette (used by the per-palette child process)")
    parser.add_argument("--output", type=Path, help="folder of the --palette render")
    args = parser.parse_args()
    if args.palette:
        if args.output is None:
            parser.error("--palette needs --output")
        render_palette(args.palette, args.output.resolve())
        return 0
    return _update() if args.update else _check()


if __name__ == "__main__":
    raise SystemExit(main())
