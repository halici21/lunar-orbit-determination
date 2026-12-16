# Desktop workspace shell (D2)

- Date: 2026-12-12
- Work package: D2 of the [desktop design brief](../../desktop-design-brief.md) (§5, §10)
- Base: `ui/d1-design-foundation` at `0994a13` (D1, PR #182), on the brief branch (PR #180)
- Receipt: [desktop-shell-d2-receipt_2026-12-12.json](desktop-shell-d2-receipt_2026-12-12.json)

## What changed

| Area | Change |
|---|---|
| Navigation model | `desktop_app/services/navigation.py`: the sidebar of brief §5.1 as frozen dataclasses (Akış: Senaryo, Koşu, Çözüm, Karşılaştır, Arşiv; Araçlar: İstasyonlar, Görünürlük, Yörünge tasarımı; Ayarlar at the bottom), page titles, the Alt keys and the view → owner map. `validate_navigation()` runs on import and refuses a duplicate route, label or key, a view that is also an entry, and a location without a title. |
| Shortcuts | `Alt+1…8` follow the sidebar order: Senaryo, Koşu, Çözüm, Karşılaştır, Arşiv, İstasyonlar, Görünürlük, Yörünge tasarımı. Ayarlar has none, as before. |
| Görünürlük | Two tabs (Temas planı, Ay yüzey izi). The orbit designer has its own entry; its view hides the tab bar and is never a third tab. After it generates a track, the view moves to Ay yüzey izi and Görünürlük is highlighted. |
| Karşılaştır | Its own sidebar entry; previously reached only through Arşiv. |
| Context bar | `widgets/context_bar.py`: one line under the page title on Akış pages: run, estimator, epoch with time scale, frame, seed, commit with working-tree state. Values come from the loaded result's recorded metadata; an unrecorded value reads "kayıt yok". Selecting the bar opens the run details on Çözüm. |
| Bottom drawer | `widgets/bottom_drawer.py`: "Günlük · Mesajlar · Tanılama" under every page. Günlük hosts the run log (moved out of the Koşu page); Mesajlar keeps every status message with its local time (500 lines); Tanılama lists the environment checks, failures first, as glyph + word. Koşu opens the drawer on its log; leaving Koşu closes it again unless the user chose the state. |
| Renamed pages | Canlı koşu → Koşu, Analiz / Yay analizi → Çözüm, Temas planı + Ay yüzey izi → Görünürlük. Page ids (`run_monitor`, `console`, `visibility`) and saved sessions are unchanged. |
| Tool | `tools/capture_desktop_shell.py` captures the shell with the recorded tutorial run on both palettes. |

![Shell on the dark palette](../../../images/records/desktop-d2-shell-workspace.png)

![Shell on the light palette](../../../images/records/desktop-d2-shell-workspace-light.png)

The captures show the recorded synthetic tutorial run (`docs/media/desktop/data`). Its
manifest records a synthetic epoch and frame, which the context bar shows as recorded.

## Behaviour the tests protect

| Contract (brief section) | Test |
|---|---|
| Sidebar order and groups; Alt keys 1–8 in that order (§5.1, D2 "done when") | `test_desktop_navigation.py` |
| No location is reachable from two sidebar entries; a view without an entry highlights its owner (§5.1) | `test_desktop_navigation.py`, `test_desktop_shell.py`, `test_workflow_polish.py` |
| Every Alt key reaches its entry in the real window | `test_desktop_shell.py` |
| Context bar: recorded fields only, "kayıt yok" otherwise, time scale and working-tree state named, opens run details (§5.2, §4 principles 3, 4, 6) | `test_desktop_shell.py` |
| Drawer: collapsed by default, Koşu opens it on the log, the user's choice survives, messages are timed, diagnostics failures first (§5.3) | `test_desktop_shell.py` |

Changed tests: `test_workflow_polish.py`, `test_pytest_desktop_app.py`,
`test_mission_overview.py` and `test_recorded_run_workspace.py` read the sidebar from
`services.navigation` and expect the new order, the two-tab Görünürlük and the
Karşılaştır entry.

## Known limits

- The Koşu page keeps its old layout with the log moved out; D4 redesigns it.
- The context bar follows the run loaded on Çözüm. The scenario form's unsaved values
  are not shown there; D5 builds the Senaryo preview.
- The drawer's expanded state is not saved between sessions.
