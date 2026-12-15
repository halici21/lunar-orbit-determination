"""Run the public Windows checks without private campaign or kernel inputs."""
from __future__ import annotations
import argparse
from collections.abc import Mapping
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
TEST_FILES = (
    "test_config.py", "test_geometry.py", "test_orbit.py", "test_dynamics.py", "test_quickstart.py",
    "test_legacy_layout.py", "test_paired_benchmark.py", "test_desktop_tutorial.py", "test_release_manifest.py",
    "test_scenario_config.py", "test_scenario_config_harmonics.py",
    "test_compact_recovery.py", "test_desktop_workflow.py", "test_large_workspace.py",
    "test_recorded_run_workspace.py", "test_result_summary.py",
    "test_run_workspace_resume.py", "test_tracking_console.py",
    "test_tracking_render_semantics.py", "test_workflow_polish.py",
    "test_workspace_appearance.py", "test_workspace_session.py", "test_station_catalog_filters.py",
    "test_pytest_desktop_app.py", "test_environment_readiness.py", "test_mission_overview.py", "test_visibility_workflow.py", "test_ground_track_models.py", "test_ground_track_lifecycle.py", "test_ground_track_results.py", "test_ground_track_workflow.py", "test_ground_track_layout.py", "test_ground_track_legibility.py", "test_ground_track_density.py", "test_ground_track_keyboard.py", "test_orbit_designer_guidance.py",
    "test_page_captures.py", "test_walkthrough_tools.py", "test_desktop_page_captures.py",
)

def child_environment(base: Mapping[str, str], data_root: Path) -> dict[str, str]:
    """The environment of the pytest child process; ``base`` is not changed.

    PYTHONPATH is set to exactly this checkout's ``src``. An inherited PYTHONPATH can point
    at another checkout, and with no PYTHONPATH at all ``import lunar_od`` resolves to the
    checkout that is pip-installed (editable) in the interpreter's environment. In a linked
    worktree that shares a virtual environment, that is a different checkout. Every
    external-data override points into a new, empty folder under ``data_root``.
    """
    env = dict(base)
    env["PYTHONPATH"] = str(ROOT / "src")
    env["QT_QPA_PLATFORM"] = "offscreen"
    if os.name == "nt":
        fonts = Path(env.get("WINDIR", "C:/Windows")) / "Fonts"
        if fonts.is_dir():
            env["QT_QPA_FONTDIR"] = str(fonts)
    for key, name in (("LUNAR_OD_PROJECT_ROOT", "project"),
                      ("LUNAR_OD_CAMPAIGN_ROOT", "campaign"),
                      ("LUNAR_OD_GRAVITY_ROOT", "gravity"),
                      ("LUNAR_OD_KERNEL_DIR", "kernels")):
        folder = data_root / name
        folder.mkdir()
        env[key] = str(folder)
    return env


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--junitxml", type=Path, help="Save a JUnit report")
    args = parser.parse_args()
    command = [sys.executable, "-m", "pytest", "-p", "tests.desktop_preferences"]
    command.extend(str(ROOT / "tests" / name) for name in TEST_FILES)
    if args.junitxml:
        report = args.junitxml.resolve()
        report.parent.mkdir(parents=True, exist_ok=True)
        command.append("--junitxml=" + str(report))
    command.extend(["-q", "-ra"])
    with tempfile.TemporaryDirectory(prefix="lunar-od-public-") as temporary:
        # Every external-data override points into a known, empty temporary tree.
        # The scientific code and its skip policy are left unchanged.
        env = child_environment(os.environ, Path(temporary))
        print("Public checks: committed fixtures only; external data isolated.", flush=True)
        return subprocess.call(command, cwd=ROOT, env=env)

if __name__ == "__main__":
    raise SystemExit(main())
