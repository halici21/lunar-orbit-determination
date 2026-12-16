# Desktop design foundation (D1)

- Date: 2026-12-12
- Work package: D1 of the [desktop design brief](../../desktop-design-brief.md) (§10)
- Base: `ui/desktop-design-brief` at `1df00eb` (brief PR #180), itself on `main` at `005fd8c`
- Receipt: [desktop-foundation-d1-receipt_2026-12-12.json](desktop-foundation-d1-receipt_2026-12-12.json)

## What changed

| Area | Change |
|---|---|
| Tokens | `desktop_app/styles/tokens.py`: six statuses (pass, warn, fail, running, unknown, stale), each with a glyph, a word and a colour per palette family; the type scale (12–32 px); the 4 px spacing steps; the WCAG 2.2 contrast ratio. |
| Stylesheet | `styles/workspace_light.py` gains the roles of the new components (`statusPill` with one `[status=…]` selector per status, `heroValue`, `metricValue`, `readout*`, `state*`, `errorPanel`). Colours come only from tokens and the active palette. |
| Components | `widgets/status_pill.py` (`StatusPill`), `widgets/readouts.py` (`Reading`, `HeroValue`, `MetricTile`), `widgets/states.py` (`EmptyState`, `ErrorReport`, `ErrorPanel`), `widgets/time_plot.py` (`TimeSeries`, `TimePlot`, `TimeCursorGroup`). |
| Palettes (K2) | `styles/appearance.py` keeps `workspace` (dark, default) and `workspace_light`. `modern`, `gece` and `orchid` are retired. A saved retired or unknown choice loads the default and the Settings page shows the notice; `apply_palette` raises for an unknown name. |
| Tool | `tools/capture_component_gallery.py` captures the components on both palettes. |

No page uses the components yet. D3 (Çözüm), D4 (Koşu) and D5 (Senaryo) adopt them.

![Components on the dark palette](../../../images/records/desktop-d1-components-workspace.png)

![Components on the light palette](../../../images/records/desktop-d1-components-workspace-light.png)

The values in the captures are a fixed synthetic illustration; no run is loaded.

## Behaviour the tests protect

| Contract (brief section) | Test |
|---|---|
| Every status colour reaches 4.5:1 on `bg`, `paper`, `field`, `hover` and `selection` of its palette (§6.1) | `test_desktop_design_tokens.py` |
| Contrast ratio end points 21:1 and 1:1, symmetry, malformed colours refused (WCAG 2.2 definition) | `test_desktop_design_tokens.py` (L0) |
| Status is glyph + word; six distinct glyphs and words (§4.5) | `test_desktop_design_tokens.py`, `test_desktop_components.py` |
| Missing, NaN or infinite value shows `–` and "Kayıt yok", never a number (§4.6) | `test_desktop_components.py` |
| σ band equals value ± n·σ of the recorded σ; rejected points have their own marker and count (§8.4, §8.6) | `test_desktop_components.py` |
| Time axis is UTC (`utcOffset = 0`, "Zaman (UTC)"); the value axis names the unit (§8.2, §8.5) | `test_desktop_components.py` |
| Plots in one group share one cursor epoch (§8.3) | `test_desktop_components.py` |
| Inputs are validated on creation and copied, never mutated | `test_desktop_components.py` |
| Only two palettes; a retired saved palette loads the default with a visible notice (K2) | `test_desktop_design_tokens.py`, `test_desktop_components.py` |

`test_ground_track_legibility.py` now runs its legibility check on `workspace` and
`workspace_light` instead of the three retired palettes.

## Known limits

- The pyqtgraph date axis writes the day tick in English (`Fri 18`). A Turkish tick
  format is left to D3, where the axis first appears on a page.
- ruff and mypy are not configured in the repository (WP7.5); the new modules are fully
  type-hinted but not type-checked.
