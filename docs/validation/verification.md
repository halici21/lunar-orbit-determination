# Verification

The [project status](project-status.md) page gives the current results with their run and
commit. This page says what each gate covers and how to run it. The counts of October 2026
are at the end, as history.

## Public checks on each push / PR

The current dependency profile is `requirements/windows.txt`; optional profiles
are indexed in [requirements/README.md](../../requirements/README.md).

[Public checks workflow](../../.github/workflows/public-checks.yml) runs on Windows
with Python 3.13.2 and the validated pinned dependencies. It checks installation,
then calls [run_public_checks.py](../../tools/run_public_checks.py).

The runner selects the documented test modules in its TEST_FILES list. It sets
PYTHONPATH to this checkout's `src` only (an inherited value is discarded), so a
linked worktree tests its own source. It redirects project, campaign, gravity
and kernel overrides to empty temporary directories. Tests use committed fixtures, not developer-local
campaign files or SPICE kernels.

Scope: core configuration, geometry, orbit and baseline dynamics; typed scenario
configuration; desktop process lifecycle; source integrity; archive/derivation;
comparison/export/reopening; rendering, layouts, preferences and sessions;
read-only environment readiness and persistent kernel selection; linked mission
map/Gantt/playback, geometry provenance and compact comparison report reopening;
station catalogue filtering, empty states, keyboard find and CSV scope.

    python tools/run_public_checks.py --junitxml outputs/public-checks.xml

JUnit reports are uploaded even when the test step fails. The job has read-only
repository permission. Official GitHub Actions are pinned to exact commits.

This gate is a bounded public regression set. It is not the full scientific
qualification suite, a long real mission run, or proof of estimator convergence.
It runs 27 of the 43 desktop test files; the other 16 run only in the nightly tier
([test levels and CI](../assurance/test-levels.md)).
The checked-in numerical assertions and tolerances are unchanged.

## Full local research regression

From the repository root with the validated environment and required data:

    python -m pytest -p tests.desktop_preferences tests --durations=15 -q

For headless Windows rendering, set QT_QPA_PLATFORM=offscreen and point
QT_QPA_FONTDIR at the Windows Fonts directory. The preferences plugin isolates
QSettings. Normal desktop launch uses the Windows Qt backend.

| Environment variable | External input |
| --- | --- |
| LUNAR_OD_KERNEL_DIR | SPICE kernels |
| LUNAR_OD_PROJECT_ROOT | Parent project data, including historical ephemeris data |
| LUNAR_OD_CAMPAIGN_ROOT | Read-only od_covariance_campaign tree |
| LUNAR_OD_GRAVITY_ROOT | High-degree gravity coefficient files |

The full suite includes Git-history provenance checks: use a Git clone with
history for those checks. Source ZIP packages do not include Git history.
A clone with no external data cannot reproduce every scientific campaign.
Do not suppress collection errors or widen tolerances to make a data-free run green.

## Long campaigns and release checks

Reduced Monte Carlo, long arcs, high-degree gravity and external comparisons
belong in explicit scientific campaigns with aligned assumptions and saved
configs/seeds. Slow regressions need LUNAR_OD_RUN_SLOW_TESTS; the nightly tier sets
it. They are not run on every commit.

Before a source prerelease, verify the public gate, setup from an extracted clean
source folder, desktop imports and screenshot. Tag the exact tested commit.
Keep kernels, local runs, venvs and logs outside the source archive.

References:
[GitHub Python workflows](https://docs.github.com/en/actions/tutorials/build-and-test-code/python) ·
[Workflow artifacts](https://docs.github.com/en/actions/concepts/workflows-and-actions/workflow-artifacts)

## History: public gate, October 2026

These records keep the wording of their date.

The public gate now includes the seeded OD tutorial, earlier-interface asset and
checkout-path tests, and the relocated desktop reference-profile check: 290 passed
in the [root layout cleanup](../development/records/repository/root-layout-cleanup.md) verification.
Historical records below retain their original counts and commands.

The [earlier desktop map-key gate](../development/records/desktop/station-legend_2026-10-15.md)
passed 291 public cases; the 290-case count above describes the earlier cleanup.
The [earlier station row-identity gate](../development/records/desktop/station-sorting_2026-10-16.md)
passed 301 public cases on the current repository/portable layout.
The [earlier numeric-sort gate](../development/records/desktop/station-numeric-sort_2026-10-16.md)
passed 306 public cases, including all 18 station catalogue cases.
The [earlier catalogue label gate](../development/records/desktop/station-map-labels_2026-10-16.md)
passed 310 public cases, including all 22 station catalogue cases.
The [earlier visibility-context gate](../development/records/desktop/visibility-context_2026-10-16.md)
passed 320 public cases, adding ten visibility request/result identity checks.
The [earlier responsive visibility gate](../development/records/desktop/visibility-responsive_2026-10-17.md)
passed 322 public cases, including both small-window integration checks.
The [earlier ground-track model gate](../development/records/desktop/ground-track-models_2026-10-18.md)
passed 327 public cases, adding five missing-versus-zero/model-label checks.
The [earlier ground-track lifecycle gate](../development/records/desktop/ground-track-timers_2026-10-18.md)
passed 331 public cases, adding four timer/pause/close integration checks.
The [earlier ground-track result gate](../development/records/desktop/ground-track-result-pair_2026-10-18.md)
passed 343 public cases, adding 12 render-failure/retention/retry checks.
The [latest ground-track workflow gate](../development/records/desktop/ground-track-request-context_2026-10-18.md)
passed 356 public cases, adding 13 request/context/model-ordering checks.

## History: full regression, October 2026

From November 2026 the phase gates and the nightly record the full regression: see the
[F1](f1-phase-gate-2026-11-02.md), [F3](f3-phase-gate-2026-12-07.md) and
[F4](f4-phase-gate-2026-12-06.md) gates (Turkish) and the project status.

[Latest visibility-context regression](../development/records/desktop/visibility-context_2026-10-16.md):
1,881 passed checks, 29 skipped (1,764 named cases and
146 subtest checks), zero failures/errors. The 320-case public gate includes
ten visibility, 22 station and 35 mission cases.
[Previous catalogue label regression](../development/records/desktop/station-map-labels_2026-10-16.md):
1,871 passed checks, 29 skipped (1,754 named cases and
146 subtest checks), zero failures/errors. The 310-case public gate includes
all 22 station cases and all 35 mission cases.
[Previous station numeric-order regression](../development/records/desktop/station-numeric-sort_2026-10-16.md):
1,867 passed checks, 29 skipped (1,750 named cases and
146 subtest checks), zero failures/errors. The 306-case public gate includes
all 18 station cases and all 35 mission cases.
[Previous station row-identity regression](../development/records/desktop/station-sorting_2026-10-16.md):
1,862 passed checks, 29 skipped (1,745 named cases and 146 subtest
checks), zero failures/errors. The 301-case public gate includes all 13 station
cases and all 35 mission cases.
[Previous station-key regression](../development/records/desktop/station-legend_2026-10-15.md):
1,852 passed checks, 29 skipped (1,735 named cases and 146 subtest
checks), zero failures/errors. The 291-case public gate includes all nine station
cases and all 35 mission cases on the current src/profile layout.
[Previous station-layout regression](../development/records/desktop/station-layout_2026-10-15.md): 1,840 passed
checks, 29 skipped (1,723 named cases and 146 subtest checks), zero failures/errors.
The 279-case public gate includes all eight station-search/layout cases and all
35 mission cases.
[Previous station-search regression](../development/records/desktop/station-filters_2026-10-13.md): 1,803 passed
checks, 29 skipped (1,686 named cases and 146 subtest checks), zero failures/errors.
The 275-case public gate includes all four station-search/export cases and all
35 mission cases.
[Previous map regression](../development/records/desktop/map-layout_2026-10-12.md): 1,799 passed checks, 29 skipped
(1,682 named cases and 146 subtest checks), zero failures/errors. The 271-case
public gate includes all 35 mission cases, including map proportions and labels.
[Previous orbit-label regression](../development/records/desktop/orbit-labels_2026-10-12.md): 1,795 passed checks,
29 skipped (1,678 named cases and 146 subtest checks), zero failures/errors.
The 267-case public gate includes all 31 mission and seven large-workspace cases.
[Previous first-run regression](../development/records/desktop/mission-onboarding_2026-10-12.md): 1,793 passed
checks, 29 skipped (1,676 named cases and 146 subtest checks), zero failures/errors.
The 265-case public gate includes all 31 mission and four result-summary cases.
[Previous status-display regression](../development/records/desktop/mission-status_2026-10-11.md): 1,792 passed
checks, 29 skipped (1,675 named cases and 146 subtest checks), zero failures/errors.
The 264-case public gate includes all 30 mission and four result-summary cases.
[Latest usability regression](../development/records/desktop/mission-usability_2026-10-11.md): 1,787 passed
checks, 29 skipped (1,670 named cases and 146 subtest checks), zero failures/errors;
the final 259-case public gate includes all 26 mission cases and the final
760×420 layout adjustment.
[Latest mission regression](../development/records/desktop/mission-overview_2026-10-11.md): 1,783 passed checks
and 29 skipped (JUnit includes 146 subtest checks); the final 256-case public gate
includes all 23 mission cases. The full gate collected 22 initial mission cases;
the final report-compaction regression was validated in the final public gate.
[Previous readiness regression](../development/records/repository/environment-readiness_2026-10-10.md): 1,759 passed
and 29 skipped; the 233-case public gate includes all 14 readiness cases.
[The prior clean-install record](../development/records/repository/main_workspace_readiness_2026-10-10.md) recorded
1,747 passed and 29 skipped. Full local executions reused existing external data.
