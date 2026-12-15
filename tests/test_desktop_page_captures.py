"""D7: every desktop page renders at both capture sizes and equals its committed capture (offscreen Qt)."""
import json
from pathlib import Path
import sys

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
from capture_desktop_pages import capture_all  # noqa: E402
from page_captures import (  # noqa: E402
    CAPTURE_DIR, MANIFEST_NAME, compare_captures, font_problem, planned_captures, read_manifest)

#: Pages with wide tables: they keep a 960 px minimum width (MainWindow.navigate).
WIDE_PAGES = {"archive", "comparison"}


@pytest.fixture(scope="module")
def rendered(tmp_path_factory):
    folder = tmp_path_factory.mktemp("pages")
    capture_all(folder)
    return folder


def test_every_page_renders_and_only_wide_tables_scroll_sideways(rendered):
    recorded = json.loads((rendered / MANIFEST_NAME).read_text(encoding="utf-8"))["captures"]
    scrolling = {(c.location, c.size_px[0]) for c in planned_captures()
                 if recorded[c.file_name]["horizontal_scroll_px"] > 0}
    assert scrolling == {(location, 1024) for location in WIDE_PAGES}


def test_every_page_equals_its_committed_capture(rendered, tmp_path):
    problem = font_problem(read_manifest()["fonts_sha256"])
    if problem:
        pytest.skip(f"pixels are comparable only on the recorded fonts; {problem}")
    differences = compare_captures(CAPTURE_DIR, rendered, tmp_path / "difference")
    assert not differences, (
        "\n".join(map(str, differences)) + "\nSee the pictures with: python tools/capture_desktop_pages.py --check"
        "\nWhen the change is intended: python tools/capture_desktop_pages.py --update")
