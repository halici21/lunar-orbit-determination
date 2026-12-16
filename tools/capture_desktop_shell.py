"""Capture the D2 workspace shell on both palettes (real MainWindow, offscreen).

Usage: ``python tools/capture_desktop_shell.py OUTPUT_DIR``. Opens the recorded
synthetic tutorial run (``docs/media/desktop/data``) on the Çözüm page, so the context
bar shows recorded fields, and expands the bottom drawer on its message history.
Writes ``desktop-d2-shell-<palette>.png`` at 1440 × 900 per palette. ``--view tests``
instead captures Arşiv › Test koşuları with this checkout's recorded test runs
(``results/test_runs``) as ``desktop-test-evidence-<palette>.png``; ``--view trust`` and
``--view lro`` capture the Çözüm trust panel on the tutorial and on the LRO record. ``--view run`` and
``--view run-cancelled`` start a real BLS-LM desktop job of one day and at most five arcs (needs the SPICE kernels) and capture
the Koşu page after its third arc, still running or just cancelled. ``--view scenario``,
``--view scenario-invalid`` and ``--view scenario-spice`` capture the Senaryo page (D5) after
the startup environment check: a valid form with its JSON preview open, an arc longer than
its stride (the field is marked and the start button blocked), or a kernel folder that is
an empty temporary folder (the probe's real error opens the SPICE ErrorPanel). ``--view
scenario-orbit`` sends an orbit designer orbit to the Senaryo page (D5b); ``--view
scenario-geometry`` and ``--view scenario-contacts`` then compute its geometry preview (needs
the SPICE kernels) and show the 3D orbit or the contact plan. ``--view comparison`` compares
the two recorded tutorial runs with their noise seed declared as the variable (D6);
``--view contact-empty`` and ``--view track-empty`` show the two Görünürlük tabs before any
computation. Settings go to a
temporary ini file; the user's own settings are not read or written. Motion is off. Each palette is
captured in its own process: as in the application, the palette is applied before any
page module computes its styles.
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# Captures show end states: with motion off the drawer and the sidebar bar do not stop mid-way.
os.environ["LUNAR_OD_MOTION"] = "0"
if os.name == "nt":
    os.environ.setdefault("QT_QPA_FONTDIR", str(Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"))
ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "desktop_app"), str(ROOT)]

from PyQt5.QtCore import QSettings  # noqa: E402
from PyQt5.QtGui import QFont  # noqa: E402
from PyQt5.QtWidgets import QApplication, QMainWindow  # noqa: E402

SIZE_PX = (1440, 900)
RECORD = ROOT / "docs/media/desktop/data/tutorial_seed_41000_ukf_updates.csv"
OTHER_RECORD = ROOT / "docs/media/desktop/data/tutorial_seed_41001_ukf_updates.csv"
LOAD_TIMEOUT_S = 60.0


def _settle(app: QApplication, until=lambda: True, timeout_s: float = LOAD_TIMEOUT_S) -> None:
    deadline = time.monotonic() + timeout_s
    while not until():
        if time.monotonic() > deadline:
            raise TimeoutError("the recorded tutorial run did not load")
        app.processEvents()
        time.sleep(0.02)
    for _ in range(20):
        app.processEvents()


VIEWS = {"shell": "desktop-d2-shell", "tests": "desktop-test-evidence", "trust": "desktop-d3-trust-tutorial",
         "lro": "desktop-d3-trust-lro", "run": "desktop-d4-run-running", "run-cancelled": "desktop-d4-run-cancelled",
         "scenario": "desktop-d5-scenario", "scenario-invalid": "desktop-d5-scenario-invalid",
         "scenario-spice": "desktop-d5-scenario-spice", "scenario-orbit": "desktop-d5b-scenario-orbit",
         "scenario-geometry": "desktop-d5b-scenario-geometry", "scenario-contacts": "desktop-d5b-scenario-contacts",
         "comparison": "desktop-d6-comparison", "contact-empty": "desktop-d6-contact-empty",
         "track-empty": "desktop-d6-track-empty"}
#: The run captures wait for this many finished arcs of the five-arc job.
RUN_CAPTURE_ARCS = 3
RUN_TIMEOUT_S = 600.0
LRO_RECORD = ROOT / "docs/media/desktop/data/lro_f2p_s1/lro_f2p_s1_arc_solutions.csv"


def _capture_tests(app: QApplication, window, path: Path) -> None:
    window.navigate("archive")
    archive = window._pages["archive"]
    archive.sections.setCurrentWidget(archive.test_runs)
    _settle(app, lambda: archive.test_runs._loaded)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")


def _capture_trust(app: QApplication, window, path: Path, view: str) -> None:
    """Çözüm trust panel: the tutorial on Tutarlılık, or the LRO record on Artıklar."""
    record = RECORD if view == "trust" else LRO_RECORD
    window.open_in_result_console(record)
    console = window._pages["console"]
    _settle(app, lambda: console.result is not None)
    console.view_tabs.setCurrentWidget(console.consistency_view if view == "trust" else console.residuals_view)
    _settle(app)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")


def _capture_comparison(app: QApplication, window: QMainWindow, path: Path) -> None:
    """Karşılaştır (D6): the tutorial pair, whose declared variable is the noise seed."""
    window.navigate("comparison")
    page = window._pages["comparison"]
    page.variable.setCurrentIndex(page.variable.findData("measurement_seed"))
    page.set_files(RECORD, OTHER_RECORD)
    _settle(app, lambda: page.comparison is not None)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")


def _capture_empty_tool(app: QApplication, window: QMainWindow, path: Path, view: str) -> None:
    """Görünürlük (D6) before any computation: the contact plan or the surface track."""
    window.navigate("visibility" if view == "contact-empty" else "ground_track")
    _settle(app)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")


def _capture_scenario(app: QApplication, window: QMainWindow, path: Path, view: str) -> None:
    """Senaryo page after the startup environment check (D5)."""
    window.navigate("scenario")
    page = window._pages["scenario"]
    environment = window.environment
    _settle(app, lambda: not environment.busy and (environment.report is not None or bool(environment.error)))
    if view == "scenario":
        page.preview_toggle.setChecked(True)
    elif view == "scenario-invalid":
        page.arcDurSpin.setValue(page.arcStrideSpin.value() + 1.0)
    else:
        _send_orbit_and_compute(app, window, page, view)
    _settle(app)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")


def _send_orbit_and_compute(app: QApplication, window: QMainWindow, page, view: str) -> None:
    """D5b: an orbit from the designer, and for the geometry views its computed preview."""
    from PyQt5.QtWidgets import QScrollArea
    from services.initial_orbit_form import designer_orbit
    if not window.send_orbit_to_scenario(designer_orbit(100.0, 0.02, 88.0, 30.0, 90.0, 0.0)):
        raise RuntimeError("the Senaryo form refused the orbit")
    if view == "scenario-orbit":
        return
    page.geometry_runner.start()
    _settle(app, lambda: not page.geometry_runner.worker.is_running, RUN_TIMEOUT_S)
    if page.geometry.geometry is None:
        raise RuntimeError(page.geometry.status.text())
    page.geometry.tabs.setCurrentIndex(0 if view == "scenario-geometry" else 1)
    _settle(app)
    page.findChild(QScrollArea, "previewScroll").ensureWidgetVisible(page.geometry.tabs, 0, 0)


def _capture_run(app: QApplication, window, path: Path, view: str, output_dir: Path) -> None:
    """Koşu page on a real job: stage strip and arc chart come from the job's own events."""
    from models.scenario_model import ScenarioModel
    from services.scenario_execution import prepare_desktop_job
    model = ScenarioModel(name="d4_capture", duration_days=1.0, max_arcs=5, estimator_type="bls_lm",
                          output_dir=str(output_dir))
    job, folder, run_id = prepare_desktop_job(model, ROOT)
    window.run_desktop_job(job, folder, run_id)
    page = window._pages["run_monitor"]
    _settle(app, lambda: page._tracker.arcs_done >= RUN_CAPTURE_ARCS or page._last_exit_code is not None,
            RUN_TIMEOUT_S)
    if page._tracker.arcs_done < RUN_CAPTURE_ARCS:
        raise RuntimeError("the capture job ended before its third arc")
    if view == "run-cancelled":
        page._cancel()
        _settle(app, lambda: page._last_exit_code is not None, RUN_TIMEOUT_S)
    saved = window.grab().save(str(path))
    page.shutdown()
    _settle(app, lambda: not page._worker.is_running)
    if not saved:
        raise OSError(f"could not write {path}")


def _capture_one(app: QApplication, settings_dir: Path, path: Path, view: str = "shell") -> None:
    import app as desktop
    settings = QSettings(str(settings_dir / f"{path.stem}.ini"), QSettings.IniFormat)
    if view == "scenario-spice":
        from services.environment_readiness import KERNEL_KEY
        empty = settings_dir / "empty_kernel_folder"
        empty.mkdir()
        settings.setValue(KERNEL_KEY, str(empty))
    desktop.QSettings = lambda *args, **kwargs: settings
    window = desktop.MainWindow()
    window.resize(*SIZE_PX)
    window.show()
    if view != "shell":
        if view.startswith("run"):
            _capture_run(app, window, path, view, settings_dir)
        elif view.startswith("scenario"):
            _capture_scenario(app, window, path, view)
        elif view == "comparison":
            _capture_comparison(app, window, path)
        elif view.endswith("-empty"):
            _capture_empty_tool(app, window, path, view)
        else:
            (_capture_tests(app, window, path) if view == "tests" else _capture_trust(app, window, path, view))
        window.close()
        _settle(app)
        return
    window.open_recorded_tutorial(RECORD)
    console = window._pages["console"]
    _settle(app, lambda: console.result is not None)
    window.set_status("Kayıtlı sentetik eğitim açıldı")
    window.drawer.set_expanded(True)
    window.drawer.show_tab("Mesajlar")
    _settle(app)
    if not window.grab().save(str(path)):
        raise OSError(f"could not write {path}")
    window.close()
    _settle(app)


def capture_palette(output: Path, name: str, view: str = "shell") -> Path:
    """Capture one palette in this process; call it in a fresh process per palette."""
    if not RECORD.is_file():
        raise FileNotFoundError(RECORD)
    from styles.appearance import apply_palette
    from styles.workspace_light import workspace_stylesheet
    apply_palette(name)
    app = QApplication.instance() or QApplication([])
    app.setFont(QFont("Segoe UI", 10))
    app.setStyle("Fusion")
    app.setStyleSheet(workspace_stylesheet())
    output.mkdir(parents=True, exist_ok=True)
    path = output / f"{VIEWS[view]}-{name.replace('_', '-')}.png"
    with tempfile.TemporaryDirectory() as settings_dir:
        _capture_one(app, Path(settings_dir), path, view)
    return path


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--palette", help="capture only this palette (used by the per-palette child process)")
    parser.add_argument("--view", choices=sorted(VIEWS), default="shell")
    args = parser.parse_args()
    if args.palette:
        print(capture_palette(args.output, args.palette, args.view))
        return 0
    from styles.appearance import PALETTES
    for name in PALETTES:
        subprocess.run([sys.executable, __file__, str(args.output), "--palette", name, "--view", args.view],
                       check=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
