"""Sidebar navigation model of the desktop workspace (design brief §5.1).

The sidebar follows the workflow: Akış (define, run, judge, compare, find), Araçlar
(tools that serve a step) and Ayarlar. Every location is reached from exactly one
sidebar entry; a location that is a view inside a page (the lunar surface track inside
Görünürlük) highlights that page's entry and has no entry of its own. The model is
validated on import, so a duplicate route or shortcut fails before a window opens.
"""
from __future__ import annotations

from dataclasses import dataclass

__all__ = [
    "NavEntry", "NavGroup", "NAVIGATION", "ENTRIES", "SUB_LOCATIONS", "HOST_PAGES",
    "TITLES", "WORKFLOW_PAGES", "sidebar_owner", "host_page", "validate_navigation",
]


@dataclass(frozen=True)
class NavEntry:
    """One sidebar button: route, visible name, tooltip and optional Alt+N key."""

    page_id: str
    label: str
    hint: str
    shortcut: int | None = None

    def __post_init__(self) -> None:
        if not self.page_id or not self.label or not self.hint:
            raise ValueError("a navigation entry needs a page id, a label and a hint")
        if self.shortcut is not None and not 1 <= self.shortcut <= 9:
            raise ValueError(f"{self.page_id}: Alt shortcut must be 1..9, got {self.shortcut}")


@dataclass(frozen=True)
class NavGroup:
    """A titled block of sidebar entries; ``workflow`` pages show the context bar."""

    title: str
    entries: tuple[NavEntry, ...]
    workflow: bool = False

    def __post_init__(self) -> None:
        if not self.entries:
            raise ValueError(f"navigation group {self.title!r} has no entries")


NAVIGATION: tuple[NavGroup, ...] = (
    NavGroup("AKIŞ", (
        NavEntry("scenario", "Senaryo", "Veri, kuvvet modeli ve kestirici", 1),
        NavEntry("run_monitor", "Koşu", "Çalışan koşu ve işlem günlüğü", 2),
        NavEntry("console", "Çözüm", "Bir sonucun güvenilirliği", 3),
        NavEntry("comparison", "Karşılaştır", "İki sonucun ortak epoklarda karşılaştırması", 4),
        NavEntry("archive", "Arşiv", "Koşular, raporlar ve test geçmişi", 5),
    ), workflow=True),
    NavGroup("ARAÇLAR", (
        NavEntry("stations", "İstasyonlar", "Yer istasyonları ve ağ kataloğu", 6),
        NavEntry("visibility", "Görünürlük", "Temas planı ve Ay yüzey izi", 7),
        NavEntry("orbit_designer", "Yörünge tasarımı", "Analitik yörünge önizlemesi", 8),
    )),
    NavGroup("", (
        NavEntry("settings", "Ayarlar", "Python ortamı, SPICE verileri ve görünüm"),
    )),
)

ENTRIES: tuple[NavEntry, ...] = tuple(entry for group in NAVIGATION for entry in group.entries)

#: Locations without a sidebar entry -> the entry that contains them.
SUB_LOCATIONS: dict[str, str] = {"ground_track": "visibility"}

#: Locations whose widget is created by another page factory -> that factory id.
HOST_PAGES: dict[str, str] = {"ground_track": "visibility", "orbit_designer": "visibility"}

WORKFLOW_PAGES: frozenset[str] = frozenset(
    entry.page_id for group in NAVIGATION if group.workflow for entry in group.entries)

#: Location -> (page title, one-line description) shown in the page header.
TITLES: dict[str, tuple[str, str]] = {
    "scenario": ("Senaryo", "Ölçüm, kestirici ve çalışma süresi"),
    "run_monitor": ("Koşu", "Çalışan koşu; günlük alttaki çekmecede"),
    "console": ("Çözüm", "Kayıtlı zaman, yörünge ve kestirim tanılaması"),
    "comparison": ("Karşılaştır", "Ortak epoklar, farklar ve kaynak ayarları"),
    "archive": ("Arşiv", "Koşular, raporlar ve test geçmişi"),
    "stations": ("İstasyonlar", "Yer istasyonları ve ağ kataloğu"),
    "visibility": ("Görünürlük", "İstasyonların temas aralıkları"),
    "ground_track": ("Görünürlük", "Yörüngenin Ay yüzeyindeki izi"),
    "orbit_designer": ("Yörünge tasarımı", "Yörünge geometrisi ve tasarım girdileri"),
    "settings": ("Ayarlar", "Python ortamı, SPICE verileri ve görünüm"),
}


def sidebar_owner(location: str) -> str:
    """The sidebar entry that is highlighted while ``location`` is shown."""
    return SUB_LOCATIONS.get(location, location)


def host_page(location: str) -> str:
    """The page factory id whose widget shows ``location``."""
    return HOST_PAGES.get(location, location)


def validate_navigation() -> None:
    """Raise ``ValueError`` unless every location has exactly one way in."""
    ids = [entry.page_id for entry in ENTRIES]
    labels = [entry.label for entry in ENTRIES]
    keys = [entry.shortcut for entry in ENTRIES if entry.shortcut is not None]
    for name, values in (("page id", ids), ("label", labels), ("Alt shortcut", keys)):
        duplicates = sorted({str(v) for v in values if values.count(v) > 1})
        if duplicates:
            raise ValueError(f"duplicate navigation {name}: {', '.join(duplicates)}")
    for location, owner in SUB_LOCATIONS.items():
        if location in ids:
            raise ValueError(f"{location} is a sidebar entry and a view inside {owner}")
        if owner not in ids:
            raise ValueError(f"{location} belongs to {owner}, which has no sidebar entry")
    missing = sorted((set(ids) | set(SUB_LOCATIONS)) - set(TITLES))
    if missing:
        raise ValueError(f"locations without a page title: {', '.join(missing)}")


validate_navigation()
