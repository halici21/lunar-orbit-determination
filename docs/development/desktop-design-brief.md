# Desktop design brief

- Status: **Accepted**. The owner accepted the recommendations for K1–K4 on 2026-12-12 (§12).
- Date: 2026-12-12
- Base: `main` at `005fd8c` (PR #173)
- Scope: `desktop_app/` (PyQt5). No code changes in this document.

This brief sets the direction for the next desktop iteration. It records what the
current application does well, what it does not, the rules a new screen must follow, and
the order of work. Every later desktop change record links back to it.

## 1. The question the application answers

An orbit determination run is useful only when its user can answer one question:

> **Can I trust this solution, and why?**

The application already stores the evidence for that answer (provenance, seeds,
covariance terms, NIS, residuals, configuration differences). The current screens show
the evidence as text and single curves, so the answer is not visible at a glance. The
redesign organizes every screen around the OD workflow and around this question:

```text
Data → Model → Estimation → Validation → Products
(stations,   (orbit, epoch,   (BLS-LM, SRIF,   (residuals, NIS/NEES,   (OEM/OPM/OCM,
 measurements) forces, frames)  SR-UKF, EKF)      error vs σ, convergence)  reports)
```

## 2. Audit of the current application (`005fd8c`)

Method: all nine pages were captured offscreen at 1440 × 900 with the real `MainWindow`
(the same approach as `tools/record_desktop_walkthrough.py`), and the source was read.
The recorded analysis view is `docs/images/records/desktop-recorded-analysis.png`.

### 2.1 Keep

| Strength | Where |
|---|---|
| Honest provenance text ("Tamamlanma kaydı yok · operasyonel başarı bilinmiyor") | Analiz |
| Environment and SPICE readiness always visible in the title bar | shell |
| Archive search and filters by solver, status and data type | Arşiv |
| Comparison aligns common epochs and lists configuration differences | Karşılaştırma |
| Seed, JSON preview, CCSDS OEM/OPM/OCM export | Senaryo, Analiz |
| `Alt+1…8` page shortcuts, keyboard focus work on the orbit designer and ground track | shell, tools |
| Station map with network colours and a sortable table | İstasyonlar |
| One palette mechanism (`styles/appearance.py`) and role-based styling (`set_role`) | styles |

### 2.2 Fix

| # | Finding | Evidence |
|---|---|---|
| F1 | The scenario page is a single-column form. A four-character value ("1.00") sits in an 800 px field. Orbit, stations and time window are not visible while they are configured. | Senaryo capture |
| F2 | The result has no visual hierarchy. The verdict is four lines of mixed text above one curve. | Analiz |
| F3 | Core OD diagnostics are missing: residual/σ by measurement type and station with ±3σ bands, residual histogram, NIS/NEES with χ² bounds, estimation error inside the ±3σ envelope, BLS iteration history, rejected points. | `widgets/recorded_plot.py`, `tracking_plots.py` |
| F4 | Time axes show only elapsed seconds ("Geçen süre (s)"). The epoch and its time scale (UTC/TDB) are not on the plot, against the engineering rule on time scales. | Analiz |
| F5 | Navigation repeats itself: Temas planı, Ay yüzey izi and Yörünge tasarımı are sidebar entries and also tabs of the same page. | `app.py` `_TOOL_NAV`, `_VISIBILITY_ROUTES` |
| F6 | Tools do not feed the workflow: the orbit designer states that the SPICE computation "bu elemanları devralmaz". | Yörünge tasarımı |
| F7 | Empty states are large blank canvases with one sentence (Canlı koşu, Temas planı, Ay yüzey izi). | captures |
| F8 | Three plot engines: matplotlib (9 files), pyqtgraph (2), hand-written `QPainter` plots (3). Axes, cursors and units behave differently per page. | `grep` over `desktop_app/` |
| F9 | 61 inline `setStyleSheet` calls bypass the role-based styling. | `grep` over `desktop_app/` |
| F10 | Status colours double as station-network colours (green = success and KGS, red = error and ITU). Status is often shown by colour alone. | `styles/appearance.py` `SEMANTIC`, `theme.NET_COLORS` |
| F11 | Five palettes (workspace, workspace_light, modern, gece, orchid) must each be kept legible. The README uses the current capture, but 49 of the 50 `docs/images/desktop-*.png` files were last committed before the 2026-12-04 shell redesign (`8403b6d`) and show earlier layouts (for example `desktop-scenario.png`). | `appearance.THEMES`, `docs/images/` |

## 3. Lessons taken from other tools

| Source | Lesson adopted | Not adopted |
|---|---|---|
| RocketForge (`docs/design/ANALYSIS_EXPERIENCE_R2_*`) | One hero value per screen; status and assumption pills; provenance strip at the bottom; Messages/Diagnostics drawer; an unsolved state drawn as a dimmed schematic, not a blank page; a written design system with archetypes per question type | Rewriting in QML; low-contrast small grey text on near-black |
| Sunumatik (`BerkKilincer-dev/ai-presentation-generator`) | Start from one question with settings behind progressive disclosure; staged progress the user can read; preview and output from one decision source (`pages.py`); plain error text with a technical-details disclosure; a measured evaluation report | Marketing hero, gradients and emoji in an application screen |
| Ansys ODTK | Run validity is judged by residual-ratio graphs with ±3σ rejection, position consistency and histograms; graphs reopen with the scenario | Object-browser-only navigation |
| NASA GMAT | Resources, mission sequence and outputs are distinct concepts | Tree-only UI with script editor as the main input |
| Open MCT, Foxglove | Panels share one time cursor | Free drag-and-drop layouts (too much freedom for a thesis tool) |

## 4. Design principles

1. **Evidence before decoration.** Plots, tables, residual diagnostics and provenance
   come first. No marketing elements inside the application.
2. **One verdict per screen.** Each screen has one hero value or one verdict. Everything
   else is evidence for it and is visibly smaller.
3. **Never make the user guess the source.** Scenario, configuration, seed, estimator,
   commit and artifact path are visible on every result.
4. **Every number has its unit, frame and time scale** where they apply
   (`61.89 m · RIC`, `2026-09-18 04:10:00 TDB`).
5. **Status is never colour alone.** A status pill has a glyph, a word and a colour:
   `✓ Geçti`, `! Uyarı`, `✕ Kaldı`, `● Çalışıyor`, `– Kayıt yok`.
6. **Unknown is a state, not an error.** Missing records are shown as "kayıt yok"; the
   application never fills a gap with a default value.
7. **Preview and run use one source.** The scenario summary, the JSON preview and the
   submitted run are rendered from the same `ScenarioConfig`.
8. **Ratchet, not big bang.** New rules bind new code and the code a change touches
   (engineering rules). Pages migrate one work package at a time.

## 5. Information architecture

### 5.1 Navigation

The sidebar follows the workflow. Tools that serve a step are reached from that step and
also from one "Araçlar" group, never twice.

| Group | Entry | Purpose | Replaces |
|---|---|---|---|
| Akış | Senaryo | Define data, model and estimator | Senaryo |
| | Koşu | Watch the running job | Canlı koşu |
| | Çözüm | Judge one result | Analiz |
| | Karşılaştır | Judge two results side by side | Arşiv → Karşılaştırma |
| | Arşiv | Find and reopen results | Arşiv |
| Araçlar | İstasyonlar | Station catalogue | İstasyonlar |
| | Görünürlük | Contact plan and lunar surface track (one page, two tabs) | Temas planı, Ay yüzey izi |
| | Yörünge tasarımı | Analytical orbit preview that can be sent to Senaryo | Yörünge tasarımı |
| — | Ayarlar | Environment, SPICE kernels, appearance | Ayarlar |

### 5.2 Context bar

A one-line bar under the page title shows the active context on every workflow page:

```text
Senaryo: lro_sep18 · Kestirici: SR-UKF · Epok: 2026-09-18 00:00:00 TDB · Çerçeve: MCI J2000 · Seed: 41000 · Commit: 005fd8c (temiz)
```

A field that is not known shows "kayıt yok". Selecting the bar opens the run details.

### 5.3 Bottom drawer

The run log, messages and diagnostics move to one collapsible bottom drawer
("Günlük · Mesajlar · Tanılama") shared by all pages. The Koşu page shows it expanded.

## 6. Design tokens

The dark `workspace` palette in `styles/appearance.py` stays the default; its colour
values do not change in this iteration. The brief adds tokens; it does not replace them.

### 6.1 Status tokens (new)

Status colours become their own token set, separate from the categorical station-network
colours. Each status token is checked on `bg` and `paper` of every palette: text
contrast ≥ 4.5:1, graphic contrast ≥ 3:1 (WCAG 2.2, criteria 1.4.3 and 1.4.11).

| Token | Glyph | Word | Use |
|---|---|---|---|
| `status.pass` | ✓ | Geçti | gate or check passed |
| `status.warn` | ! | Uyarı | passed with a caveat |
| `status.fail` | ✕ | Kaldı | gate failed, run failed |
| `status.running` | ● | Çalışıyor | job in progress |
| `status.unknown` | – | Kayıt yok | no record; never coloured as pass or fail |
| `status.stale` | ↺ | Eski | the result no longer matches the scenario on screen |

### 6.2 Typography

| Role | Size (px) | Font | Note |
|---|---|---|---|
| Hero value | 32 | `MONO_FONT`, tabular | at most one per screen (two only for a true A/B comparison) |
| Page title | 26 | `DISPLAY_FONT` | unchanged (`FONT.SIZE_H1`) |
| Section | 15 | `UI_FONT`, semibold | sentence case; upper-case section labels are retired |
| Body, table | 13 | `UI_FONT` | |
| Numeric cell | 13 | `MONO_FONT`, tabular | right-aligned, unit in the column header |
| Caption | 12 | `UI_FONT` | minimum size for any text; 11 px is retired |

### 6.3 Spacing and controls

A 4 px grid: 4, 8, 12, 16, 24, 32. Control height 32 px. Form fields have a width that
fits their content (numeric fields 120–160 px), not the page width. Panels are
borderless by default; a border needs a reason that spacing and a divider cannot give.

## 7. Components

| Component | Purpose | Notes |
|---|---|---|
| `StatusPill` | Status per §6.1 | glyph + word + colour; tooltip gives the rule that produced it |
| `HeroValue` | The verdict number of a screen | value, unit, frame, epoch, one-line meaning |
| `MetricTile` | Secondary values under the hero | same anatomy, body size |
| `ContextBar` | §5.2 | one line, ellipsis with full text in the tooltip |
| `ProvenanceStrip` | Bottom of a result: config path, output path, timestamp (UTC), seed, commit, package versions | from `run_provenance` records |
| `BottomDrawer` | §5.3 | remembers its height per session |
| `EmptyState` | Instrument-waiting state | dimmed schematic of what will appear + the one action that fills it |
| `ErrorPanel` | Failure state | what failed, why, what to do next, whether partial results exist, technical details behind a disclosure |
| `StageProgress` | Long jobs | named stages with counts (`Yay 3 / 12`), elapsed time, current stage |
| `TimePlot` | Every time-series plot | §8 |

## 8. Plot grammar

1. **One engine.** New and touched plots use pyqtgraph. Matplotlib stays only for
   exported publication figures; the `QPainter` plots migrate when their page is touched.
2. **Time axis.** Primary ticks in UTC calendar time with the time scale in the axis
   title (`Zaman (UTC)`); elapsed time since epoch is the secondary axis or the cursor
   readout. A TDB result states TDB.
3. **Shared cursor.** All plots on one page share one time cursor (Open MCT/Foxglove
   behaviour). The selection panel shows the values of every plot at the cursor epoch.
4. **Uncertainty is drawn, not described.** Error plots show the ±3σ envelope from the
   recorded covariance; residual plots show residual/σ with ±3σ lines; NIS/NEES plots show
   the two-sided χ² interval used by `diagnostics`.
5. **Units in the axis title**, in SI or the documented display unit (`Konum hatası (m)`).
6. **Rejected and edited points** use a distinct marker shape, not only a colour, and
   their count is in the legend.
7. **Log scale** only for strictly positive data; the axis title says "log".

## 9. Screens

Format from the `lunar-od-interface-designer` skill, shortened. Only the screens that
change materially are listed.

### 9.1 Senaryo

- **Purpose:** define one reproducible run.
- **Layout:** two columns. Left (≈ 480 px): a form in four steps — *Yörünge ve epok*,
  *İstasyonlar ve ölçümler*, *Kuvvet modeli*, *Kestirici*. Each step shows a one-line
  summary when collapsed. Right: a live preview — 3D orbit, a contact Gantt for the
  selected window, estimated measurement count per type and station, validation messages.
- **Primary action:** `Koşuyu başlat`. Secondary: `Kaydet…`, `Aç…`, `JSON önizlemesi`.
- **Required metadata:** epoch and time scale, frame, seed, force-model fingerprint.
- **States:** invalid inputs block the start button and name the field; missing SPICE
  data shows an `ErrorPanel` with the Ayarlar link.
- **Link to tools:** `Yörünge tasarımı → Senaryoya gönder` fills the initial state step.

### 9.2 Koşu

- **Purpose:** show that the job is alive and where it is.
- **Layout:** `StageProgress` at the top (kernel yükleme → ölçüm üretimi → yay i/N →
  rapor). Below: a live chart of the quantity the estimator reports (BLS cost per
  iteration, SR-UKF normalized NIS per update). The log is the expanded bottom drawer.
- **States:** running, cancelled, failed (`ErrorPanel` with partial results listed),
  completed (`Çözümü aç` becomes the primary action).

### 9.3 Çözüm (trust panel)

- **Purpose:** decide whether one result can be trusted.
- **Header row:** `HeroValue` = final 3σ position uncertainty (RSS, m) with the
  estimator and epoch; `MetricTile`s = residual/σ RMS, convergence, NIS/NEES verdict,
  position error versus truth when a reference orbit exists. Each tile carries a
  `StatusPill`; a quantity without a record shows `– Kayıt yok`.
- **Tabs:**

  | Tab | Content |
  |---|---|
  | Artıklar | residual/σ per measurement type and station, ±3σ lines, histogram with N(0,1), rejected points |
  | Tutarlılık | NIS (and NEES with a reference) with χ² bounds and the fraction inside |
  | Hata ve kovaryans | error components in RIC with ±3σ envelopes; σ history |
  | Yakınsama | BLS-LM/SRIF iteration cost and step size; SR-UKF update count per arc |
  | Yörünge | 3D orbit and lunar surface track of the solution |
  | Ürünler | OEM/OPM/OCM export, CSV of the current view, report |

- **Bottom:** `ProvenanceStrip`.

### 9.4 Karşılaştır

Keeps the existing alignment logic. Adds the trust-panel header for A and B side by side
(two heroes are allowed here) and an explicit alignment checklist: same truth, same
measurements, same visibility, same noise seed, same initial error and covariance — each
a `StatusPill`.

### 9.5 Tools

Görünürlük and Ay yüzey izi share one page with two tabs. Their empty state draws the
station map or the lunar map dimmed, with the one action that fills it.

## 10. Work packages

Each package is a separate pull request to `main` with a desktop change record and its
receipt JSON (the existing `docs/development/*_<date>.md` convention).

| WP | Content | Done when |
|---|---|---|
| D1 | Status tokens, typography and spacing tokens; `StatusPill`, `HeroValue`, `MetricTile`, `EmptyState`, `ErrorPanel`; a `TimePlot` base on pyqtgraph with shared cursor and σ bands; retire the `modern`, `gece` and `orchid` palettes (K2) | components have unit tests; token contrast check passes for `workspace` and `workspace_light` |
| D2 | Navigation of §5.1, `ContextBar`, `BottomDrawer` | `Alt+N` shortcuts remapped and tested; no page reachable twice |
| D3 | Çözüm trust panel (§9.3) on recorded runs | the tutorial record and one LRO record render every tab or an explicit "kayıt yok" |
| D4 | Koşu stages and live chart (§9.2) | stage events come from the worker; cancel and failure paths tested |
| D5 | Senaryo two-column layout and live preview (§9.1) | preview and submitted JSON are byte-identical for the same inputs |
| D5b | Initial state and epoch in the scenario config (re-freeze of `scenario_config.py` and `run_scenario_config.py`); `Yörünge tasarımı → Senaryoya gönder`; geometry preview (3D orbit, contact Gantt, measurement counts) | split from D5 by the owner (2026-12-12); the re-freeze and this criterion need the owner's approval |
| D6 | Karşılaştır alignment checklist; Görünürlük merge | the six alignment rows pass only from recorded evidence and a missing record shows `– Kayıt yok`; the declared variable and an undeclared difference have different statuses; both Görünürlük tabs show a dimmed map and one action until a result exists |
| D7 | Screenshot regression with the offscreen harness; README, tutorial and `docs/images` refreshed | captures of every page at 1440 × 900 and 1024 × 700 in the repository; a test renders them again and, with the recorded fonts, fails when a captured part changed |

## 11. Constraints

- `desktop_app/controllers/analysis_controller.py` is byte-preserved in
  `docs/development/path-migration.json`. A package that changes it needs the re-freeze
  procedure (REQ-SW-007) and owner approval; the preferred route is to leave it unchanged
  and build the new views beside it.
- Nineteen test files exercise the desktop application. `MainWindow` tests patch
  `app.QSettings`; new tests follow the same pattern.
- PyQt5 stays (K1 recommendation). No new runtime dependency is needed: pyqtgraph is
  already in the desktop profile.
- Scientific computation stays in `src/lunar_od`; the desktop reads records and never
  recomputes a gate verdict (layering rule).

## 12. Owner decisions

The owner accepted every recommendation on 2026-12-12.

| # | Decision | Options | Accepted |
|---|---|---|---|
| K1 | Toolkit | PyQt5 Widgets / Qt Quick (QML) | PyQt5 Widgets: 14 k lines and 19 test files exist; QML is a rewrite |
| K2 | Default theme | dark only / dark default + light | dark default + `workspace_light`; retire `modern`, `gece`, `orchid` to reduce contrast upkeep (in D1, recorded in `docs/changelog.md`; a saved retired choice falls back to the default with a visible notice) |
| K3 | Primary user | thesis jury and demo / operational analyst | analyst workflow first; the jury sees the same trust panel |
| K4 | Where the work lands | one `ui/*` branch per WP / one long branch | one branch and one PR per WP |

## 13. References

- Ansys, *Assessing validity of orbit determination runs*:
  <https://ansys.com/blog/assessing-validity-of-orbit-determination-runs>
- AGI, *Orbit Determination Using ODTK v6*:
  <https://www.agi.com/getmedia/31da13c3-a6c2-4f29-a773-78b767e7b17c/Orbit-Determination-Using-ODTK-v6.pdf>
- NASA GMAT User Guide, *Tour of GMAT*: <https://documentation.help/GMAT/TourOfGmat.html>
- NASA Open MCT: <https://nasa.github.io/openmct/about-open-mct>
- Foxglove panels: <https://docs.foxglove.dev/docs/visualization/panels>
- W3C, *Web Content Accessibility Guidelines (WCAG) 2.2*, criteria 1.4.3 and 1.4.11:
  <https://www.w3.org/TR/WCAG22/>
- RocketForge design records (owner's repository `halici21/rocketforge`, `docs/design/`).
- Sunumatik: <https://github.com/BerkKilincer-dev/ai-presentation-generator>
