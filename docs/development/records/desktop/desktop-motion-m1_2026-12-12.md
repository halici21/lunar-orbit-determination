# Desktop motion and softer surfaces (M1)

- Date: 2026-12-12
- Request: the owner asked (2026-12-12) for a modern, soft interface with animations
  that suit the project.
- Base: `ui/test-evidence-archive` (T1), stacked on D2 (PR #184), D1 (PR #182) and the
  brief (PR #180)
- Receipt: [desktop-motion-m1-receipt_2026-12-12.json](desktop-motion-m1-receipt_2026-12-12.json)

## Principle

Motion only explains a change of state; no information exists only in motion. Every
animation has a static end state that tests check with motion off, and the user can
switch motion off.

## What changed

| Element | Motion | Duration |
|---|---|---|
| Bottom drawer (Günlük · Mesajlar · Tanılama) | slides open and closed; reversing half-way settles in the last state | 200 ms |
| Sidebar | a 3 px accent bar glides to the highlighted entry; it snaps when the sidebar re-lays out | 180 ms |
| Context bar | fades in from 35 % opacity when the open run changes | 150 ms |
| Running state | the `● Çalışıyor` pill and the Koşu status dot breathe (opacity 1 → 0.6 → 1) | 1.4 s cycle |

Durations stay within the 150–200 ms that the Material motion guidance gives for
desktop, with its deceleration curve cubic-bezier(0, 0, 0.2, 1)
(`google2014materialmotion`). The pulse is 0.7 Hz, under the three flashes per second of
WCAG 2.1 SC 2.3.1, and motion can be switched off (SC 2.3.3) (`w3c2018wcag21`).

Softer surfaces: buttons 10 px radius, sidebar entries 8 px radius with a wider left
padding for the bar, summary cards, menus and tooltips 12/10/8 px radius. Colours and
contrast are unchanged (D1 contrast table still applies).

## Captures

End states with motion off: the accent bar beside the highlighted entry, the softer radii.

![Çözüm with the drawer open, dark palette](../../../images/records/desktop-m1-shell-workspace.png)
![Çözüm with the drawer open, light palette](../../../images/records/desktop-m1-shell-workspace-light.png)
![Arşiv › Test koşuları, dark palette](../../../images/records/desktop-m1-tests-workspace.png)
![Arşiv › Test koşuları, light palette](../../../images/records/desktop-m1-tests-workspace-light.png)

## Reduced motion

`styles.motion.motion_enabled` decides, in this order:

1. `LUNAR_OD_MOTION` = `0` or `1`; any other value is an error.
2. Ayarlar › Görünüm › Hareket: "Sistem ayarını izle" (default), "Açık", "Kapalı".
   A change applies at once.
3. "Sistem ayarını izle": the Windows "Animation effects" setting
   (`SPI_GETCLIENTAREAANIMATION`). If the query fails, or on another platform, motion is
   off.

An unreadable saved choice or environment value turns motion off and writes a message
to Mesajlar. `tests/conftest.py` sets `LUNAR_OD_MOTION=0`, so no test depends on timing;
`tests/test_desktop_motion.py` switches motion on where it checks an animation.
`tools/capture_desktop_shell.py` captures with motion off.

## Tests

| Contract | Test |
|---|---|
| Tokens inside the cited ranges; curve decelerates | `test_tokens_stay_inside_the_cited_ranges` |
| Environment, saved choice, Windows setting, fail-closed query, invalid values | `test_environment_*`, `test_saved_choice_*`, `test_system_query_fails_closed`, `test_unknown_saved_choice_*` |
| Motion off: drawer, pill and fade jump to their end state | `test_with_motion_off_everything_jumps_to_its_end_state` |
| Drawer opens, closes and reverses; pulse starts and stops with RUNNING; fade only on change; sidebar bar ends on the entry and follows a sub-location's owner | `test_drawer_*`, `test_running_pill_*`, `test_context_bar_*`, `test_sidebar_indicator_*` |
| Ayarlar saves and applies the choice | `test_settings_page_saves_*` |

## Known limits

- Qt style sheets cannot animate hover colours; hover stays an instant change.
- The pulse uses a `QGraphicsOpacityEffect` on the pill or dot only, never on a page,
  so effects are never nested.
