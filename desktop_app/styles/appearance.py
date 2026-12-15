"""Desktop workspace palettes selected at application startup.

Two palettes remain (desktop design brief, decision K2): the dark ``workspace`` default
and ``workspace_light``. A saved choice that names no palette here (for example one of
the palettes retired on 2026-12-12) loads the default and leaves a notice that the
Settings page shows, so the change is never silent.
"""
THEMES = {"workspace": "Çalışma alanı · koyu", "workspace_light": "Çalışma alanı · açık"}
THEME_KEY = "app_settings/appearance"
DEFAULT_THEME = "workspace"
CURRENT_THEME = DEFAULT_THEME
#: Set by :func:`load_saved_theme` when the saved choice was not a known palette.
THEME_NOTICE = ""
WORKSPACE = dict(bg="#15171B", paper="#1E222A", plot="#1E222A", field="#1E222A", ink="#EFF3FA",
    secondary="#D5DFEC", muted="#ADB9CA", accent="#BBCEFF", accent_2="#BBCEFF", on_accent="#101727",
    line="#3C4554", faint="#303846", strong_line="#566478", hover="#242A34", selection="#272E39", land="#303B4C")
WORKSPACE_LIGHT = dict(bg="#EFF3F8", paper="#FFFFFF", plot="#FFFFFF", field="#FFFFFF", ink="#17243A",
    secondary="#34455F", muted="#506077", accent="#2854AC", accent_2="#2854AC", on_accent="#FFFFFF",
    line="#C0CAD9", faint="#DAE2EF", strong_line="#99ABC3", hover="#E8EEF7", selection="#E5EBF5", land="#DDE5F2")
PALETTES = {"workspace": WORKSPACE, "workspace_light": WORKSPACE_LIGHT}
DARK_THEMES = frozenset({"workspace"})
# Semantic colours double as station-network colours, so each palette keeps them
# readable on its own ground: deep tones on paper, light tones on the dark ground.
# Status colours are separate (styles.tokens.STATUS_COLORS).
SEMANTIC = {
    "dark": dict(BLUE="#7FA7D9", CYAN="#5EC4C4", GREEN="#6FBF8E", YELLOW="#DCBB7C",
                 RED="#E07A6F", ORANGE="#E0A064", PURPLE="#B49CE0"),
    "light": dict(BLUE="#2C5A7A", CYAN="#046262", GREEN="#38623D", YELLOW="#805C10",
                  RED="#A32622", ORANGE="#92531D", PURPLE="#784C98"),
}


def apply_palette(name=DEFAULT_THEME):
    """Call before constructing pages; plot constants stay fixed for the session."""
    global CURRENT_THEME
    if name not in PALETTES:
        raise ValueError(f"unknown palette {name!r}; known: {', '.join(PALETTES)}")
    from styles import theme
    CURRENT_THEME = name
    p = PALETTES[name]
    mapping = {
        "BG_DEEP": "bg", "BG_SIDEBAR": "paper", "BG_PLOT": "plot", "BG_PANEL": "paper",
        "BG_CARD": "paper", "BG_FIELD": "field", "BG_HOVER": "hover", "BG_ACTIVE": "selection",
        "BORDER_FAINT": "faint", "BORDER_POLAR": "line", "BORDER_MAIN": "line",
        "BORDER_CARD": "line", "BORDER_TROPIC": "line", "BORDER_MID": "strong_line",
        "BORDER_EQUATOR": "strong_line", "NAV_ACTIVE": "accent", "NAV_ACTIVE_FG": "accent_2",
        "ON_ACCENT": "on_accent", "TEXT_MUTED": "muted", "TEXT_TICK": "muted", "LAND": "land",
        "TEXT_SECONDARY": "secondary", "TEXT_PRIMARY": "ink",
    }
    for key, token in mapping.items():
        setattr(theme.C, key, p[token])
    theme.C.DARK = name in DARK_THEMES
    for key, value in SEMANTIC["dark" if theme.C.DARK else "light"].items():
        setattr(theme.C, key, value)
    c = theme.C
    theme.NET_COLORS.update(DSN=c.BLUE, ITU=c.RED, KGS=c.GREEN, ESA=c.YELLOW, RUS=c.PURPLE, ISRO=c.CYAN)
    theme.BAR_COLORS[:] = [c.BLUE, c.GREEN, c.YELLOW, c.RED, c.PURPLE, c.ORANGE, c.CYAN]
    theme.MPL_DARK.update({"figure.facecolor": c.BG_DEEP, "axes.facecolor": c.BG_PLOT,
        "axes.edgecolor": c.BORDER_MAIN, "axes.labelcolor": c.TEXT_MUTED,
        "axes.titlecolor": c.TEXT_SECONDARY, "xtick.color": c.TEXT_TICK,
        "ytick.color": c.TEXT_TICK, "text.color": c.TEXT_SECONDARY,
        "legend.facecolor": c.BG_PANEL, "legend.edgecolor": c.BORDER_MID,
        "legend.labelcolor": c.TEXT_SECONDARY, "grid.color": c.BORDER_MAIN,
        "patch.edgecolor": c.BORDER_MAIN})
    return CURRENT_THEME


def load_saved_theme(settings=None):
    """Apply the saved palette; an unknown saved name loads the default with a notice."""
    global THEME_NOTICE
    if settings is None:
        from PyQt5.QtCore import QSettings
        settings = QSettings("LunarOD", "DesktopApp")
    stored = str(settings.value(THEME_KEY, DEFAULT_THEME))
    THEME_NOTICE = "" if stored in PALETTES else (
        f"Kayıtlı palet “{stored}” artık yok; varsayılan “{THEMES[DEFAULT_THEME]}” kullanılıyor.")
    return apply_palette(stored if stored in PALETTES else DEFAULT_THEME)
