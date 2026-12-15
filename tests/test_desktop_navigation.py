"""Sidebar navigation model (design brief §5.1): one way into every location."""
import pytest

import services.navigation as nav
from services.navigation import (ENTRIES, NAVIGATION, SUB_LOCATIONS, TITLES, WORKFLOW_PAGES, NavEntry,
                                 NavGroup, host_page, sidebar_owner, validate_navigation)


def test_sidebar_follows_the_workflow_then_tools_then_settings():
    assert [(g.title, [e.label for e in g.entries]) for g in NAVIGATION] == [
        ("AKIŞ", ["Senaryo", "Koşu", "Çözüm", "Karşılaştır", "Arşiv"]),
        ("ARAÇLAR", ["İstasyonlar", "Görünürlük", "Yörünge tasarımı"]),
        ("", ["Ayarlar"]),
    ]
    assert WORKFLOW_PAGES == {"scenario", "run_monitor", "console", "comparison", "archive"}


def test_alt_shortcuts_follow_sidebar_order_and_settings_has_none():
    assert [(e.page_id, e.shortcut) for e in ENTRIES] == [
        ("scenario", 1), ("run_monitor", 2), ("console", 3), ("comparison", 4), ("archive", 5),
        ("stations", 6), ("visibility", 7), ("orbit_designer", 8), ("settings", None)]


def test_every_location_has_exactly_one_sidebar_owner_and_a_title():
    validate_navigation()
    ids = [e.page_id for e in ENTRIES]
    locations = [*ids, *SUB_LOCATIONS]
    assert len(set(locations)) == len(locations)
    assert all(sidebar_owner(loc) in ids for loc in locations)
    assert all(sidebar_owner(page) == page for page in ids)
    assert sidebar_owner("ground_track") == "visibility"
    assert set(locations) <= set(TITLES)
    # Görünürlük and the orbit designer share one widget but are distinct sidebar locations.
    assert host_page("orbit_designer") == host_page("ground_track") == "visibility"


@pytest.mark.parametrize("entries, message", [
    ((*ENTRIES, NavEntry("scenario", "Kopya", "x")), "duplicate navigation page id"),
    ((*ENTRIES, NavEntry("extra", "Senaryo", "x")), "duplicate navigation label"),
    ((*ENTRIES, NavEntry("extra", "Ek", "x", 1)), "duplicate navigation Alt shortcut"),
])
def test_validation_refuses_a_second_way_in(monkeypatch, entries, message):
    monkeypatch.setattr(nav, "ENTRIES", entries)
    with pytest.raises(ValueError, match=message):
        validate_navigation()


def test_validation_refuses_a_view_that_is_also_an_entry_or_has_no_owner(monkeypatch):
    monkeypatch.setattr(nav, "SUB_LOCATIONS", {"orbit_designer": "visibility"})
    with pytest.raises(ValueError, match="is a sidebar entry and a view"):
        validate_navigation()
    monkeypatch.setattr(nav, "SUB_LOCATIONS", {"ground_track": "missing"})
    with pytest.raises(ValueError, match="has no sidebar entry"):
        validate_navigation()


def test_validation_refuses_a_location_without_a_title(monkeypatch):
    monkeypatch.setattr(nav, "TITLES", {k: v for k, v in TITLES.items() if k != "comparison"})
    with pytest.raises(ValueError, match="without a page title: comparison"):
        validate_navigation()


@pytest.mark.parametrize("kwargs", [
    {"page_id": "", "label": "A", "hint": "h"}, {"page_id": "a", "label": "", "hint": "h"},
    {"page_id": "a", "label": "A", "hint": ""}, {"page_id": "a", "label": "A", "hint": "h", "shortcut": 0},
    {"page_id": "a", "label": "A", "hint": "h", "shortcut": 10},
])
def test_entries_and_groups_are_validated_on_creation(kwargs):
    with pytest.raises(ValueError):
        NavEntry(**kwargs)
    with pytest.raises(ValueError, match="has no entries"):
        NavGroup("BOŞ", ())
