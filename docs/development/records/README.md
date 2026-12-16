# Dated records

What was done, when, and how it was checked. Read these files as history, not as current
instructions; the [current procedures](../README.md) are one level up.

| Folder | Contents |
|---|---|
| `desktop/` | One record for each desktop change, with its receipt |
| `numerical/` | Numerical-consistency work of October 2026 |
| `repository/` | Repository clean-ups, branch consolidation and readiness checks |

Files keep their original names. Receipts (`*.json`) are unchanged, so the paths inside them are
those of their date. The [path manifest](../path-migration.json) gives the present location of
every moved file.

## Desktop change records

Each record explains one UI change and has a machine-readable `*-receipt*.json` beside it
with the commands, screenshots and checks that verified it.

| Date | Area | Record |
|---|---|---|
| 2026-12-15 | Desktop captures | [Screenshot regression of every page (D7)](desktop/desktop-screenshot-regression-d7_2026-12-15.md) |
| 2026-12-15 | Desktop comparison | [Alignment checklist and Görünürlük empty states (D6)](desktop/desktop-comparison-visibility-d6_2026-12-15.md) |
| 2026-12-14 | Desktop initial orbit | [Initial orbit, epoch and geometry preview (D5b)](desktop/desktop-initial-orbit-d5b_2026-12-14.md) |
| 2026-12-14 | Desktop scenario preview | [Senaryo two-column layout and live preview (D5)](desktop/desktop-scenario-preview-d5_2026-12-14.md) |
| 2026-12-12 | Desktop run stages | [Koşu stages and live arc chart (D4)](desktop/desktop-run-stages-d4_2026-12-12.md) |
| 2026-12-12 | Desktop trust panel | [Çözüm trust panel on the tutorial and LRO records (D3)](desktop/desktop-trust-panel-d3_2026-12-12.md) |
| 2026-12-12 | Desktop motion | [Motion, reduced-motion setting and softer surfaces (M1)](desktop/desktop-motion-m1_2026-12-12.md) |
| 2026-12-12 | Test evidence | [Test tiers in the archive, staleness, few-arc records](desktop/desktop-test-evidence_2026-12-12.md) |
| 2026-12-12 | Workspace shell | [Shell D2: workflow navigation, context bar, bottom drawer](desktop/desktop-shell-d2_2026-12-12.md) |
| 2026-12-12 | Design system | [Design foundation D1: tokens, components, two palettes](desktop/desktop-foundation-d1_2026-12-12.md) |
| 2026-10-26 | Orbit preview | [Resume rotation from the inspected view](desktop/orbit-camera-resume_2026-10-26.md) |
| 2026-10-25 | Orbit preview | [Pause the orbit camera for inspection](desktop/orbit-camera-control_2026-10-25.md) |
| 2026-10-23 | Orbit preview | [Skip camera frames outside the viewport](desktop/orbit-preview-visibility_2026-10-23.md) |
| 2026-10-22 | Orbit designer | [Visible keyboard focus on sliders](desktop/orbit-slider-focus_2026-10-22.md) |
| 2026-10-22 | Orbit designer | [Parameter names stay visible with keyboard focus](desktop/orbit-designer-context_2026-10-22.md) |
| 2026-10-21 | Orbit designer | [Complete keyboard focus](desktop/orbit-designer-keyboard_2026-10-21.md) |
| 2026-10-21 | Orbit designer | [Clear analytical inputs](desktop/orbit-designer-guidance_2026-10-21.md) |
| 2026-10-21 | Ground track | [Keyboard access to SPICE surface-track settings](desktop/ground-track-keyboard_2026-10-21.md) |
| 2026-10-20 | Ground track | [First-use guidance and time labels](desktop/ground-track-guidance_2026-10-20.md) |
| 2026-10-20 | Ground track | [Compact controls](desktop/ground-track-density_2026-10-20.md) |
| 2026-10-19 | Ground track | [Plot legibility](desktop/ground-track-legibility_2026-10-19.md) |
| 2026-10-19 | Ground track | [Responsive workspace](desktop/ground-track-responsive_2026-10-19.md) |
| 2026-10-18 | Ground track | [Request context and model ordering](desktop/ground-track-request-context_2026-10-18.md) |
| 2026-10-18 | Ground track | [Result consistency on render failure](desktop/ground-track-result-pair_2026-10-18.md) |
| 2026-10-18 | Ground track | [Animation timer lifecycle](desktop/ground-track-timers_2026-10-18.md) |
| 2026-10-18 | Ground track | [Model and visibility labels](desktop/ground-track-models_2026-10-18.md) |
| 2026-10-17 | Visibility | [Responsive workspace](desktop/visibility-responsive_2026-10-17.md) |
| 2026-10-16 | Visibility | [Result context and consistent exports](desktop/visibility-context_2026-10-16.md) |
| 2026-10-16 | Stations | [Map labels and exact name selection](desktop/station-map-labels_2026-10-16.md) |
| 2026-10-16 | Stations | [Numeric ordering](desktop/station-numeric-sort_2026-10-16.md) |
| 2026-10-16 | Stations | [Row identity](desktop/station-sorting_2026-10-16.md) |
| 2026-10-15 | Stations | [Map key](desktop/station-legend_2026-10-15.md) |
| 2026-10-15 | Stations | [Layout](desktop/station-layout_2026-10-15.md) |
| 2026-10-13 | Stations | [Search and export](desktop/station-filters_2026-10-13.md) |
| 2026-10-12 | Mission view | [Map proportions and labels](desktop/map-layout_2026-10-12.md) |
| 2026-10-12 | Mission view | [Orbit label readability](desktop/orbit-labels_2026-10-12.md) |
| 2026-10-12 | Mission view | [First-run guidance](desktop/mission-onboarding_2026-10-12.md) |
| 2026-10-11 | Mission view | [Status iteration](desktop/mission-status_2026-10-11.md) |
| 2026-10-11 | Mission view | [Usability iteration](desktop/mission-usability_2026-10-11.md) |
| 2026-10-11 | Mission view | [Overview](desktop/mission-overview_2026-10-11.md) |

The 2026-10-23 to 2026-10-25 simplification (six Turkish pages, Modern palette, archive tabs)
is described in the [changelog](../../changelog.md) and the desktop result workflow above.

First design briefs: [desktop app brief](desktop/PYQT5_DESKTOP_APP_README.md) and
[interface design notes (Türkçe)](desktop/UI_README.md).

## Numerical records

| Date | Record |
|---|---|
| 2026-10-26 | [Common propagation profile](numerical/common-propagation-profile-2026-10-26.md) (Türkçe) |
| 2026-10-26 | [MAP objective consistency](numerical/map-objective-consistency-2026-10-26.md) (Türkçe) |
| 2026-10-26 | [Numerical consistency closure](numerical/numerical-consistency-closure-2026-10-26.md) (Türkçe) |

## Repository records

| Date | Record |
|---|---|
| 2026-12-04 | [Engineering rules audit](repository/engineering-rules-audit-2026-12-04.md) |
| 2026-10-25 | [Retired branch-history tags](repository/branch_consolidation_2026-10-10/retired_tags_2026-10-25.json) (every tip is in `main`) |
| 2026-10-15 | [Repository professionalization](repository/repository-professionalization.md) and its [verification record](repository/repository-professionalization-verification.json) |
| 2026-10-15 | [Root layout cleanup](repository/root-layout-cleanup.md): old root commands and their current equivalents |
| 2026-10-10 | [Branch consolidation](repository/branch_consolidation_2026-10-10/README.md), [main workspace readiness](repository/main_workspace_readiness_2026-10-10.md), [public repository readiness](repository/repository-readiness_2026-10-10.md), [desktop environment readiness](repository/environment-readiness_2026-10-10.md) |
| 2026-09-24 | [Local repository hygiene](repository/local_repository_hygiene_status_report.md) with its inventories in `repository_hygiene/` |
| 2026-09-14 | [Git phase P2 canonical integration](repository/git_phase_p2_canonical_integration_report.md) |
| 2026-07-11 | [Project context](repository/PROJECT_CONTEXT.md) (early workspace notes) |
