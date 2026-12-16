"""D7: the committed page captures are complete, and the comparison finds every change (no Qt)."""
from pathlib import Path
import sys

import numpy as np
from PIL import Image
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "tools"))
import capture_desktop_pages as render  # noqa: E402
import page_captures as captures  # noqa: E402
from page_captures import (  # noqa: E402
    CAPTURE_DIR, TABS, WHOLE_PALETTE, WHOLE_SIZE_PX, PageCapture, compare_captures, font_problem, planned_captures)

SMALL = PageCapture("console", (1024, 700), "workspace")


def test_every_location_is_planned_at_both_sizes_on_both_palettes():
    from services.navigation import ENTRIES, SUB_LOCATIONS
    locations = {entry.page_id for entry in ENTRIES} | set(SUB_LOCATIONS)
    planned = planned_captures()
    assert {(c.location, c.size_px, c.palette) for c in planned if c.size_px != WHOLE_SIZE_PX} == {
        (location, size, palette) for location in locations for size in ((1440, 900), (1024, 700))
        for palette in ("workspace", "workspace_light")}
    assert len({c.file_name for c in planned}) == len(planned)
    assert {c.palette for c in planned_captures("workspace_light")} == {"workspace_light"}


def test_every_location_and_every_tab_is_planned_in_full_on_one_palette():
    from services.navigation import TITLES
    whole = [c for c in planned_captures() if c.size_px == WHOLE_SIZE_PX]
    assert {c.palette for c in whole} == {WHOLE_PALETTE}
    assert [(c.location, c.tab) for c in whole] == [
        (location, tab) for location in TITLES for tab in TABS.get(location, (None,))]
    assert PageCapture("console", WHOLE_SIZE_PX, "workspace", "Artıklar").file_name == (
        "console-tab3-1440x1800-workspace.png")


def test_the_repository_holds_exactly_the_planned_captures_and_their_manifest():
    manifest = captures.read_manifest()
    names = {c.file_name for c in planned_captures()}
    assert {path.name for path in CAPTURE_DIR.glob("*.png")} == names == set(manifest["captures"])
    for capture in planned_captures():
        path = CAPTURE_DIR / capture.file_name
        assert captures.file_sha256(path) == manifest["captures"][path.name]["sha256"], path.name
        with Image.open(path) as image:
            assert image.size == capture.size_px, path.name
    assert set(manifest["fonts_sha256"]) == set(captures.FONT_FILES)


@pytest.mark.parametrize("bad", [("mission", (1440, 900), "workspace"), ("console", (800, 600), "workspace"),
                                 ("console", (1440, 900), "gece"), ("stations", (1440, 1800), "workspace", "Artıklar")])
def test_a_capture_outside_the_plan_is_rejected(bad):
    with pytest.raises(ValueError):
        PageCapture(*bad)


@pytest.fixture
def pair(tmp_path, monkeypatch):
    """Two folders with one equal picture each, and a plan of only that picture."""
    monkeypatch.setattr(captures, "planned_captures", lambda: (SMALL,))
    pixels = np.full((700, 1024, 3), 30, np.uint8)
    for side in ("reference", "current"):
        (tmp_path / side).mkdir()
        Image.fromarray(pixels).save(tmp_path / side / SMALL.file_name)
    return tmp_path, pixels


def test_equal_pictures_have_no_difference(pair):
    folder, _ = pair
    assert compare_captures(folder / "reference", folder / "current", folder / "diff") == ()
    assert not (folder / "diff").exists()


def test_one_changed_level_of_one_pixel_is_found_and_located(pair):
    folder, pixels = pair
    changed = pixels.copy()
    changed[41, 7, 2] += 1
    Image.fromarray(changed).save(folder / "current" / SMALL.file_name)
    (difference,) = compare_captures(folder / "reference", folder / "current", folder / "diff")
    assert (difference.changed_px, difference.box_px) == (1, (7, 41, 8, 42))
    assert str(difference) == f"{SMALL.file_name}: pixels changed, 1 px inside (7, 41, 8, 42)"
    with Image.open(folder / "diff" / SMALL.file_name) as image:
        shown = np.asarray(image)
    assert tuple(shown[41, 7]) == (30, 30, 31)  # the changed pixel keeps its new colour
    assert tuple(shown[0, 0]) == (131, 131, 131)  # 128 + 30 // 8: the rest is faded


def test_another_size_and_a_missing_picture_are_differences(pair):
    folder, pixels = pair
    Image.fromarray(pixels[:-1]).save(folder / "current" / SMALL.file_name)
    (resized,) = compare_captures(folder / "reference", folder / "current")
    assert resized.reason == "size (1024, 700) became (1024, 699)"
    (folder / "current" / SMALL.file_name).unlink()
    (missing,) = compare_captures(folder / "reference", folder / "current")
    assert missing.reason == f"missing in {folder / 'current'}"


def test_other_fonts_are_named_instead_of_judged(tmp_path):
    recorded = captures.font_hashes(tmp_path)
    assert set(recorded.values()) == {None}
    assert font_problem(recorded, dict(recorded)) is None
    (tmp_path / "segoeui.ttf").write_bytes(b"another version")
    assert font_problem(recorded, captures.font_hashes(tmp_path)) == (
        "other font files than the recorded ones: segoeui.ttf")


def test_changed_packages_are_named():
    assert captures.version_changes({"Qt": "5.15.2"}, {"Qt": "5.15.2"}) == ""
    assert captures.version_changes({"Qt": "5.15.2", "matplotlib": "3.10.7"}, {"Qt": "5.15.3", "matplotlib": "3.10.7"}
                                    ) == "Qt 5.15.2 became 5.15.3"


def test_a_render_process_inherits_no_data_folder_scale_zone_or_font(tmp_path):
    env = render.child_environment({"LUNAR_OD_KERNEL_DIR": "x", "LUNAR_OD_MOTION": "1", "QT_SCALE_FACTOR": "2",
                                    "TZ": "Asia/Tokyo", "PYTHONPATH": "elsewhere", "PATH": "kept"}, tmp_path)
    assert "LUNAR_OD_KERNEL_DIR" not in env and "QT_SCALE_FACTOR" not in env
    assert (env["LUNAR_OD_MOTION"], env["TZ"], env["PATH"]) == ("0", "UTC0", "kept")
    assert env["PYTHONPATH"] == str(ROOT / "src") and env["QT_QPA_FONTDIR"] == str(tmp_path)


def test_the_recorded_environment_report_names_no_user_folder():
    text = render.ENVIRONMENT_REPORT.read_text(encoding="utf-8")
    assert "Users" not in text and "/home/" not in text
