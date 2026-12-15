# Desktop screenshots

## Current pages

[`pages/`](pages/captures.json) holds every page of the desktop application at 1440 × 900
and 1024 × 700 on both palettes. `tests/test_desktop_page_captures.py` renders the pages
again and compares each pixel, so these pictures cannot go out of date unnoticed.

| Page | 1440 × 900 | | 1024 × 700 | |
|---|---|---|---|---|
| Senaryo | [dark](pages/scenario-1440x900-workspace.png) | [light](pages/scenario-1440x900-workspace-light.png) | [dark](pages/scenario-1024x700-workspace.png) | [light](pages/scenario-1024x700-workspace-light.png) |
| Koşu | [dark](pages/run-monitor-1440x900-workspace.png) | [light](pages/run-monitor-1440x900-workspace-light.png) | [dark](pages/run-monitor-1024x700-workspace.png) | [light](pages/run-monitor-1024x700-workspace-light.png) |
| Çözüm | [dark](pages/console-1440x900-workspace.png) | [light](pages/console-1440x900-workspace-light.png) | [dark](pages/console-1024x700-workspace.png) | [light](pages/console-1024x700-workspace-light.png) |
| Karşılaştır | [dark](pages/comparison-1440x900-workspace.png) | [light](pages/comparison-1440x900-workspace-light.png) | [dark](pages/comparison-1024x700-workspace.png) | [light](pages/comparison-1024x700-workspace-light.png) |
| Arşiv | [dark](pages/archive-1440x900-workspace.png) | [light](pages/archive-1440x900-workspace-light.png) | [dark](pages/archive-1024x700-workspace.png) | [light](pages/archive-1024x700-workspace-light.png) |
| İstasyonlar | [dark](pages/stations-1440x900-workspace.png) | [light](pages/stations-1440x900-workspace-light.png) | [dark](pages/stations-1024x700-workspace.png) | [light](pages/stations-1024x700-workspace-light.png) |
| Görünürlük › Temas planı | [dark](pages/visibility-1440x900-workspace.png) | [light](pages/visibility-1440x900-workspace-light.png) | [dark](pages/visibility-1024x700-workspace.png) | [light](pages/visibility-1024x700-workspace-light.png) |
| Görünürlük › Ay yüzey izi | [dark](pages/ground-track-1440x900-workspace.png) | [light](pages/ground-track-1440x900-workspace-light.png) | [dark](pages/ground-track-1024x700-workspace.png) | [light](pages/ground-track-1024x700-workspace-light.png) |
| Yörünge tasarımı | [dark](pages/orbit-designer-1440x900-workspace.png) | [light](pages/orbit-designer-1440x900-workspace-light.png) | [dark](pages/orbit-designer-1024x700-workspace.png) | [light](pages/orbit-designer-1024x700-workspace-light.png) |
| Ayarlar | [dark](pages/settings-1440x900-workspace.png) | [light](pages/settings-1440x900-workspace-light.png) | [dark](pages/settings-1024x700-workspace.png) | [light](pages/settings-1024x700-workspace-light.png) |

![Çözüm with the recorded tutorial run, light palette](pages/console-1440x900-workspace-light.png)

The content is fixed. The runs are the synthetic tutorial pair (seeds 41000 and 41001) and
the LRO record from `docs/media/desktop/data`. The environment report on Ayarlar is one
recorded check with neutral folder names. Koşu and both Görünürlük views show their state
before a calculation, because their results need SPICE kernels.

```text
python tools/capture_desktop_pages.py --check     # compare; pictures go to outputs/desktop_pages
python tools/capture_desktop_pages.py --update    # replace the captures after an intended change
```

Pixels depend on the installed fonts. `pages/captures.json` records the hash of each font
file. With other font files the pixel comparison is skipped with a message, and `--check`
exits with 2. The rendering itself and the sideways scroll are tested everywhere.

## Dated pictures

The `desktop-*.png` files in this folder belong to the dated change records in
[`docs/development`](../development/README.md). They show the application on the day of
their record and are not replaced.
