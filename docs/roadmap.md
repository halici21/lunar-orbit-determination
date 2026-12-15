# Roadmap

The current release line is an alpha research/source preview. This roadmap records
acceptance criteria rather than dates or promises. Track work in
[GitHub Issues](https://github.com/halici21/lunar-orbit-determination/issues). The detailed
work packages are in the [V&V programme plan](plans/active/vv-program.md) (Turkish).

## Available now

On `main` on 2026-12-16. The [project status](validation/project-status.md) page gives the
verdicts and limits of each item.

- Installable scientific library, checked on Windows and Linux with Python 3.10–3.13, and a
  native Windows desktop workspace with a [data-free tutorial](tutorials/desktop.md).
- [Data-free, seeded batch-fit tutorial](tutorials/quickstart.md) with traceable plots and CSVs.
- [Predeclared 64-trial BLS-LM/SRIF/SR-UKF experiment](research/paired-benchmark.md), with raw
  inputs and caveats.
- DSN-style observables: barycentric light time, Shapiro delay, station time and clock, station
  coordinates, solid Earth tide and media. DE440 is the production ephemeris.
- Extended, iterated and sigma-point Kalman smoothers, dynamic model compensation and noise
  estimators as library modules.
- Opt-in force terms: GRAIL harmonics, lunar tide, solar and lunar radiation pressure, Earth
  shadow.
- File interfaces: UTDF, DSN TRK-2-34 and CCSDS TDM input; CCSDS TDM, OEM, OPM and OCM output.
- [Comparison with Orekit](validation/external_cross_validation.md) as stored fixtures that the
  test suite checks.
- Orbit fits to real LRO range and Doppler, and to GRAIL Doppler. The LRO fit met its limits;
  the GRAIL fits did not.
- Four [test tiers](assurance/test-levels.md) in CI: commit, pull request, nightly and release.
- Preserved [study records](../studies/README.md) with current, superseded and failed verdicts.

The last [application release](https://github.com/halici21/lunar-orbit-determination/releases)
is older than this list. Use the source setup for the current state.

## Next research milestones

| Work | Acceptance evidence |
|---|---|
| Hold-out evaluation on real LRO data (WP5.4) | One run of a frozen pipeline on the sealed days; primary metric: prediction residuals on unseen tracking data; commit and criteria fixed in the predeclaration |
| Real Doppler below 0.1 mm/s (REQ-DATA-006) | At least two independent real arcs pass the WP5.5 gates; both GRAIL arcs failed |
| Force model of the LRO arc | An explanation for the fitted solar-pressure coefficient (0.0745 m²/kg) and the along-track growth, which WP3.4 left unexplained |
| Covariance handoff between arcs (WP4.10) | Production uses a handoff that passed its gates on a held-out orbit; the qualified candidate is not in production |
| SR-UKF prediction default (WP4.13) | Owner decision on prediction with the state-transition matrix, which passed all six cells |
| Long-arc propagation accuracy (REQ-DYN-006) | A reference solution that passes its own gates on every orbit for 1–28 days |
| Accuracy budget from measurement to orbit (WP8.2) | Model-error terms from the force and measurement studies, with a consider analysis |

## Next delivery milestones

| Work | Acceptance evidence |
|---|---|
| Release `0.2.0` (WP8.4) | Assessment report, closed traceability matrix, current risk register |
| Static checks and coverage (WP7.5) | ruff, mypy and a coverage threshold for critical modules in CI |
| Installed/signed Windows application | Installer/update lifecycle, signing and additional clean Windows editions; the portable alpha is already available |
| Additional library platforms | Explicit passing macOS/Python 3.14+ matrix before expanding support claims |
| [Archived research release DOI](https://github.com/halici21/lunar-orbit-determination/issues/15) | Owner-authorized Zenodo integration, archived release record and verified DOI added to citation metadata |

Passing a software milestone does not close a scientific qualification item. Long campaigns
remain manual until their scope and resource requirements are explicitly agreed.
