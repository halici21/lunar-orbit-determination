"""Design tokens and palettes of the desktop workspace (desktop design brief §6, decision K2).

Oracles: the WCAG 2.2 contrast-ratio definition (closed-form end points and the
published 4.5:1 / 3:1 minimums) and the brief's own rules (glyph + word per status,
two palettes, unknown saved palette is reported, not hidden).
"""
from __future__ import annotations

import pytest

from styles import appearance, theme
from styles.tokens import (
    STATUS_COLORS, STATUS_SPECS, TEXT_CONTRAST_MIN, TYPE_SCALE_PX, Status, contrast_ratio,
    relative_luminance, status_color,
)


class _Settings:
    """The two QSettings calls load_saved_theme makes, without a QApplication."""
    def __init__(self, stored):
        self.stored = stored

    def value(self, key, default):
        return default if self.stored is None else self.stored


@pytest.fixture
def restore_palette():
    yield
    appearance.apply_palette(appearance.DEFAULT_THEME)
    appearance.THEME_NOTICE = ""


def test_contrast_ratio_end_points_follow_the_wcag_definition():
    # (1 + 0.05) / (0 + 0.05) = 21 exactly; float64 round-off only.
    assert contrast_ratio("#000000", "#FFFFFF") == pytest.approx(21.0, rel=1e-12)
    assert contrast_ratio("#3C4554", "#3C4554") == pytest.approx(1.0, rel=1e-12)
    assert relative_luminance("#FFFFFF") == pytest.approx(1.0, rel=1e-12)
    assert relative_luminance("#000000") == 0.0


def test_contrast_ratio_is_symmetric_and_rejects_malformed_colours():
    assert contrast_ratio("#7CCB98", "#15171B") == contrast_ratio("#15171B", "#7CCB98")
    for bad in ("#12345", "red", "#GG0000"):
        with pytest.raises(ValueError):
            relative_luminance(bad)


@pytest.mark.parametrize("name", sorted(appearance.PALETTES))
def test_every_status_colour_reads_as_text_on_every_ground_of_its_palette(name):
    palette = appearance.PALETTES[name]
    dark = name in appearance.DARK_THEMES
    grounds = {key: palette[key] for key in ("bg", "paper", "field", "hover", "selection")}
    for status in Status:
        for ground_name, ground in grounds.items():
            ratio = contrast_ratio(status_color(status, dark), ground)
            assert ratio >= TEXT_CONTRAST_MIN, (name, status.value, ground_name, round(ratio, 2))


def test_every_status_has_a_glyph_a_word_and_both_palette_colours():
    assert set(STATUS_SPECS) == set(Status)
    glyphs = [spec.glyph for spec in STATUS_SPECS.values()]
    words = [spec.word for spec in STATUS_SPECS.values()]
    assert len(set(glyphs)) == len(glyphs) and len(set(words)) == len(words)
    for family in ("dark", "light"):
        assert set(STATUS_COLORS[family]) == set(Status)
    # Pass and fail must differ by more than hue alone on both palettes.
    for dark in (True, False):
        assert status_color(Status.PASS, dark) != status_color(Status.FAIL, dark)


def test_type_scale_has_no_text_below_twelve_pixels():
    assert min(TYPE_SCALE_PX.values()) == 12
    assert TYPE_SCALE_PX["hero"] > TYPE_SCALE_PX["title"] > TYPE_SCALE_PX["section"] > TYPE_SCALE_PX["body"]


def test_only_the_two_workspace_palettes_remain():
    assert set(appearance.THEMES) == set(appearance.PALETTES) == {"workspace", "workspace_light"}
    assert appearance.DEFAULT_THEME == "workspace"


def test_apply_palette_refuses_an_unknown_name(restore_palette):
    with pytest.raises(ValueError, match="unknown palette 'gece'"):
        appearance.apply_palette("gece")


@pytest.mark.parametrize("stored", ["gece", "modern", "orchid", "no-such-palette"])
def test_a_saved_retired_palette_loads_the_default_with_a_notice(stored, restore_palette):
    assert appearance.load_saved_theme(_Settings(stored)) == "workspace"
    assert theme.C.BG_DEEP == appearance.WORKSPACE["bg"]
    assert stored in appearance.THEME_NOTICE and "varsayılan" in appearance.THEME_NOTICE


@pytest.mark.parametrize("stored", [None, "workspace", "workspace_light"])
def test_a_saved_known_palette_loads_without_a_notice(stored, restore_palette):
    expected = stored or "workspace"
    assert appearance.load_saved_theme(_Settings(stored)) == expected
    assert appearance.THEME_NOTICE == ""
    assert theme.C.BG_DEEP == appearance.PALETTES[expected]["bg"]
    assert theme.C.DARK is (expected == "workspace")
