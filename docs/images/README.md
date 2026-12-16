# Desktop screenshots

## Current pages

[`pages/`](pages/captures.json) holds every page of the desktop application at 1440 × 900
and 1024 × 700 on both palettes. `tests/test_desktop_page_captures.py` renders the pages
again and compares each pixel.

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

A window of these sizes shows the first screen of a page. The `*-1440x1800-workspace.png`
pictures show each whole page, and each tab of Çözüm, Karşılaştır and Arşiv, on the dark
palette: for example [Çözüm › Genel görünüm](pages/console-tab1-1440x1800-workspace.png),
[Çözüm › Tutarlılık](pages/console-tab4-1440x1800-workspace.png) and
[Karşılaştır › Grafikler](pages/comparison-tab1-1440x1800-workspace.png).

The comparison does not see dialogs, folded sections, rows below the visible part of a
table, the right-hand tabs of Çözüm, Arşiv details of other runs, and the light palette
below the first screen.

The content is fixed. The runs are the synthetic tutorial pair (seeds 41000 and 41001) and
the LRO record from `docs/media/desktop/data`. The environment report on Ayarlar is one
recorded check with neutral folder names. Koşu and both Görünürlük views show their state
before a calculation, because their results need SPICE kernels. The workspace is a folder
named `results`; Ayarlar shows the full path of yours.

```text
python tools/capture_desktop_pages.py --check     # compare; pictures go to outputs/desktop_pages
python tools/capture_desktop_pages.py --update    # replace the captures after an intended change
```

Pixels depend on the font files. The render uses only the files that `pages/captures.json`
lists with their hashes. With other versions of them the pixel comparison is skipped with a
message, and `--check` exits with 2. On such a machine, the GitHub runners included, the
test shows only that each page opens and that no part of it is cut off at the side.

## Dated pictures

The files in [`records/`](records/) belong to the dated
[desktop change records](../development/records/README.md#desktop-change-records). They show the
application on the day of their record and are not replaced. In twelve of them a grey bar covers
a user folder name.
