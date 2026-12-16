# Initial orbit, orbit designer hand-off and geometry preview (D5b)

- Date: 2026-12-14
- Request: the owner said "Start D5b" (2026-12-14). The question before it named the
  re-freeze of `src/lunar_od/scenario_config.py` and `examples/run_scenario_config.py`
  (REQ-SW-007); "Start D5b" approved it. Scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §9.1 and the D5 record
  ([desktop-scenario-preview-d5_2026-12-14.md](desktop-scenario-preview-d5_2026-12-14.md)).
- Owner decision (2026-12-14, answer "Yes, MOON_PA"): the hand-off gives Keplerian
  elements of the state in the rotating lunar principal-axes frame at the epoch, the
  convention of `fixtures/spice_snapshots.json`.
- Base: `ui/d5-scenario-preview` (D5, PR #199), stacked on D4, D3, M1, T1, D2, D1 and the brief
- Receipt: [desktop-initial-orbit-d5b-receipt_2026-12-14.json](desktop-initial-orbit-d5b-receipt_2026-12-14.json)

## What changed

| Area | Change |
|---|---|
| Scenario config (re-frozen) | `epoch_utc` (UTC, `YYYY-MM-DD HH:MM:SS`, optional fraction) and `initial_orbit_moon_pa` (new `lunar_od.initial_orbit.MoonPaOrbit`: a, e, i, Ω, ω, ν in SI and rad, frame `MOON_PA_DE440` by default or `MOON_PA_DE421`). Both or neither. The orbit fails closed on non-finite values, e outside [0, 1), i outside [0, π], a periapsis inside the Moon, or another frame. |
| Runner (re-frozen) | With both fields, `run_configured_scenario` takes the epoch from the config and the MCI J2000 state from `spice.sxform(frame, "J2000", et0) @ keplerian_state(orbit, truth GM)` (Vallado 2013, Algorithm 10). Without them it reads the fixture as before. The run provenance records `run_options.initial_state_mci_j2000_m_mps` and `initial_state_source`. A new keyword `measurement_callback` (default `None`) sees the truth, the visibility mask and the measurement arcs before the solve. |
| Fixture convention | `fixtures/spice_snapshots.json` holds the elements of its 100 km polar circular orbit and the body-fixed state. Its MCI state equals `sxform(MOON_PA, J2000) @ PA state` (difference 3.6e-15, measured). A rotation alone is 4.8 m/s off, so the elements are in the rotating frame. With `MOON_PA_DE421` at the fixture epoch the new path gives the fixture state (0.0 m, 3.6e-15 m/s); with `MOON_PA_DE440` it is 1.25 m and 1.13e-3 m/s away (both measured). The desktop uses `MOON_PA_DE440`, the project's default lunar orientation. |
| Senaryo form | The "Yörünge ve epok" step has an editable UTC epoch (`QDateTimeEdit`, 2000-01-01 to 2124-12-31, whole seconds), the initial-orbit summary and "Fikstüre dön". Editing the epoch keeps the form's orbit, or takes the fixture elements in `MOON_PA_DE440`. "Fikstüre dön" sets both fields back to the fixture. A form without them submits the same config as before. |
| Orbit designer | "Senaryoya gönder" converts the designer's elements (a − R_Ay in km, angles in degrees, through `units.km_to_m` and `units.deg_to_rad`) and opens Senaryo with them. The Senaryo epoch stays; without one, the fixture epoch is used. A refused orbit (for example a periapsis inside the Moon) and a locked form are named under the button. The designer's own preview stays an analytic view (constant Z rotation, local t = 0). |
| Archive | Desktop forms saved before D5b have no `epoch_utc` or `initial_orbit` and load with both `null` (`FORM_FIELDS_ADDED_AFTER_ARCHIVES`). Every other missing or extra field is still refused. |
| Pre-run check | `environment_probe.py --epoch-utc`: the SPICE samples start at the form's epoch. |
| Geometry preview | "Geometri önizlemesi" under the preview: `desktop_app/geometry_probe.py` runs the form's scenario in its own process to `measurement_callback` and stops there. It shows the truth orbit in 3D (`StoredOrbit`), the station contact plan (the Görünürlük Gantt chart) and the measurement rows and observables per station. It solves nothing. A changed form marks the result as old. The document carries the uniform time grid as step and sample count and the visibility as contact windows. |

## Timing (measured, development PC)

The geometry process, from start to its exit (median of n = 3, 2026-12-14): 3.29 s for
the default form (1 d, range rate, four stations, 11.8 kB document) and 11.02 s for the
same form over 28 d (175.6 kB). The UI thread only parses the document and draws.

## Independent review

A single-agent review of `0b26472` found one important defect and four minor ones. The
first two fixes have a test that fails without them (checked by reverting the fix). The
document-size fix has contract tests only; the other two need no test:

| Finding | Fix |
|---|---|
| Important: a form opened with a malformed `initial_orbit` made the preview raise `KeyError` inside a Qt slot; the page then failed on every edit. | The preview summarizes only an orbit that passed the checks (`test_an_opened_form_with_a_malformed_orbit_is_invalid_and_the_page_stays_usable`). |
| The epoch edit could show another epoch than the model: the config accepts years 0001 to 9999 and leap seconds, the edit 2000 to 2124. | The form refuses an epoch the edit cannot show and names the epoch field (`test_an_epoch_the_edit_cannot_show_is_refused`, four cases). The scenario config itself still accepts them. |
| A comment named the first D5b runner identity. | Corrected. |
| Default runs: `scenario_config_sha256` and `run_options` change bytes (two `null` fields, two new keys). | Recorded in the changelog; the numbers are unchanged. |
| The geometry line held the whole grid and an N × M mask (tens of MB for 365 d at 10 s, estimate), and `ProcessWorker` re-splits its buffer per chunk. | The document holds the grid step and count and the contact windows. |

The captures showed a defect the tests did not: with the geometry block below the
preview rows, `QFormLayout` gave three wrapped rows (initial state, force model, plan)
one line too few (for example 31 px for 55 px, measured at capture time). The rows now
use a `QGridLayout`; every row then gets its height for width.

## Captures

1440 × 900, motion off; the environment check had finished before each capture. The
geometry views ran the real probe with the kernels.

![Senaryo with an orbit from the designer, dark](../../../images/records/desktop-d5b-scenario-orbit-workspace.png)
![Geometry preview, 3D orbit, dark](../../../images/records/desktop-d5b-scenario-geometry-workspace.png)
![Geometry preview, contact plan, light](../../../images/records/desktop-d5b-scenario-contacts-workspace-light.png)

The other palettes:
[orbit, light](../../../images/records/desktop-d5b-scenario-orbit-workspace-light.png),
[3D orbit, light](../../../images/records/desktop-d5b-scenario-geometry-workspace-light.png),
[contact plan, dark](../../../images/records/desktop-d5b-scenario-contacts-workspace.png).

## Tests

- `tests/test_initial_orbit.py` (26): the fixture elements through the fixture's own
  sxform give its MCI state (L2); `keplerian_state` against `spice.conics` on 300 random
  orbits (L2); refused orbits, mapping keys, epochs, both-or-neither, the config round
  trip; the runner (stubbed SPICE): default x0 is the fixture state, an orbit gives
  `sxform @ keplerian_state` bitwise and its provenance, half initial conditions are
  refused before the fixture read; with the kernels, `MOON_PA_DE421` reproduces the
  fixture state and `MOON_PA_DE440` moves it 0.1 to 10 m (L2, `spice`).
- `tests/test_desktop_initial_orbit.py` (19): unit conversion of the designer elements
  (NIST SP 811 Tables 5 and 6); the fixture elements give the fixture's body-fixed state
  (L2); the payload with and without initial conditions; refused pairs name their
  field; old archived forms; the epoch edit, "Fikstüre dön", the locked form; the
  designer button in the real window; the pre-run check samples the form epoch; with the
  kernels a real desktop job starts from the sent orbit: its recorded MCI state, mapped
  back with SPICE, has the elements' position (1e-6 m) and the vis-viva speed (1e-7).
- `tests/test_scenario_geometry.py` (17): contact windows; rows per station from the
  documented column for all three measurement types; thinning; the grid check; refused
  documents; the panel; with the kernels, the preview rows per arc and their stations
  equal `num_observations` and `observed_station_ids` of a full run of the same form
  (range rate and position, L2), and the page runs the real probe process.
- `tests/test_units.py`: `km_to_m`, `deg_to_rad`, `rad_to_deg` (NIST SP 811 Table 6).
- `tests/test_desktop_bridge_provenance.py` expected the bridge identity of the
  2026-11-08 consolidation; the D4 re-freeze had moved it and no tier runs this L6 file.
  It now expects the D5b identity and keeps D4 recorded.

## Tiers and merge

PR #201 was merged to `main` on 2026-12-15 (`3d06f73`), after a combined re-freeze of the
runner with PR #172 (see the changelog). Results per commit are in the receipt:

- Merged tree, GitHub Actions: `commit` tier 1975 passed, `pr` tier 1133 passed, 0 failed.
- The `commit` tier on the record commit `d5d45b2` had one failure: two D5b tests cleared
  the SPICE pool directly. `197942c` fixed it before the merge.
- After the merge, the `desktop` tier ended with 43 errors in an environment made from
  `requirements/windows.txt`: the tests of D1, M1, T1, D2 and D3 use the `qtbot` fixture
  of `pytest-qt`, which the profile called optional. The nightly tier installs the same
  profile. The profile now pins `pytest-qt`; in a new environment made from it the tier
  gives 513 passed, 1 skipped, 0 errors.
- No push or pull-request workflow runs the `qt` tests. The nightly tier is the only one
  in CI that does.

## Not done

- The orbit designer's own 3D preview and ground track keep their analytic convention
  (J2000-like axes with a constant lunar rotation, no epoch); only the hand-off uses the
  MOON_PA convention.
- The contact plan does not mark the planned arc windows; the counts tab lists the rows
  per arc.
- The Gantt legend can cover the coverage percentage of the top station (as on the
  Görünürlük page).
- Editable force-model fields (D5 deviation) are still not on the form.
