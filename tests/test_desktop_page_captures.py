"""D7: every desktop page renders at both capture sizes and equals its committed capture (offscreen Qt)."""
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from capture_desktop_pages import capture_all, child_environment, toolkit_versions  # noqa: E402
from page_captures import (  # noqa: E402
    CAPTURE_DIR, MANIFEST_NAME, WHOLE_SIZE_PX, compare_captures, font_problem, planned_captures, read_manifest,
    version_changes)

#: Pages with wide tables: they keep a 960 px minimum width (MainWindow.navigate).
WIDE_PAGES = {"archive", "comparison"}


@pytest.fixture(scope="module")
def rendered(tmp_path_factory):
    folder = tmp_path_factory.mktemp("pages")
    capture_all(folder)
    return folder


def test_the_render_process_cannot_reach_the_users_settings(tmp_path):
    """The pages create ``QSettings("LunarOD", "DesktopApp")``, some of them on import."""
    code = ("from pathlib import Path; import sys; sys.path.insert(0, 'tools'); import capture_desktop_pages as c;"
            "c._isolate_settings(Path(sys.argv[1])); from controllers.stations_controller import _SETTINGS;"
            "import app; print(_SETTINGS.fileName()); print(app.QSettings('LunarOD', 'DesktopApp').fileName())")
    target = tmp_path / "settings.ini"
    result = subprocess.run([sys.executable, "-c", code, str(target)], cwd=ROOT, capture_output=True, text=True,
                            encoding="utf-8", env=child_environment(dict(os.environ), tmp_path), check=True)
    assert [Path(line) for line in result.stdout.split("\n") if line] == [target, target]


def hidden_px(rendered):
    recorded = json.loads((rendered / MANIFEST_NAME).read_text(encoding="utf-8"))["captures"]
    return {capture: recorded[capture.file_name]["hidden_px"] for capture in planned_captures()}


def test_only_wide_tables_are_wider_than_their_window(rendered):
    """No scroll area hides a part of its content at the side, with or without a scroll bar."""
    wide = {(capture.location, capture.size_px[0]) for capture, (width, _) in hidden_px(rendered).items() if width > 0}
    assert wide == {(location, 1024) for location in WIDE_PAGES}


def test_the_whole_page_captures_hide_nothing(rendered):
    hidden = {capture.file_name: part for capture, part in hidden_px(rendered).items()
              if capture.size_px == WHOLE_SIZE_PX and part != [0, 0]}
    assert hidden == {}


def test_every_page_equals_its_committed_capture(rendered, tmp_path, request):
    manifest = read_manifest()
    problem = font_problem(manifest["fonts_sha256"])
    if problem:
        message = f"pixels are comparable only on the recorded fonts; {problem}"
        if request.config.getoption("--reference-platform"):
            pytest.fail(message, pytrace=False)
        pytest.skip(message)
    differences = compare_captures(CAPTURE_DIR, rendered, tmp_path / "difference")
    packages = version_changes(manifest["versions"], toolkit_versions()) or "the recorded ones"
    assert not differences, (
        "\n".join(map(str, differences)) + f"\nPackages that draw the pages: {packages}\nSee the pictures with: python tools/capture_desktop_pages.py --check"
        "\nWhen the change is intended: python tools/capture_desktop_pages.py --update")
