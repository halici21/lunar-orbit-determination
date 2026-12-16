# Results gallery

Figures with an explicit source trail: first the main study results, then small examples
that you can run yourself.

## Study results

[`build_readme_figures.py`](../../tools/build_readme_figures.py) draws these four figures from
committed records. It types no number by hand, and
[`sources.json`](../figures/readme/sources.json) keeps the hash of each record.
`python tools/check_repository.py` fails when a record changes and its figure does not.

### LRO orbit from three days of tracking

![Range residual of each LRO tracking pass, and the difference from the LOLA orbit](../figures/readme/lro-three-day-arc.png)

Study F2p: September 2009, days 260–262 fitted and day 263 predicted. Two predicted passes with
one observation each are not drawn.
[Record](../../studies/phase17/results/phase_f2p_lro_three_day_arc_edited.json) ·
[report](../../studies/phase17/reports/phase_f2_lro_od.md).

### Agreement with Orekit

![Largest difference from Orekit in nine comparisons, as a fraction of the limit](../figures/readme/orekit-agreement.png)

Work package WP5.1. The axis is the largest difference over one day divided by its predeclared
limit. [Record](../../studies/phase17/results/wp5_1_orekit_oracle.json) ·
[report](../../studies/phase17/reports/wp5_1_orekit_oracle.md).

### Covariance handoff between arcs

![Largest mean NEES/6 of the former and the current handoff in 14 scenarios](../figures/readme/covariance-handoff.png)

Work package WP4.10-I3, 100 to 800 synthetic trials for each scenario.
[Record](../../studies/phase17/results/wp4_10i3_formal_handoff_confirmation.json) ·
[report](../../studies/phase17/reports/wp4_10i3_formal_handoff.md) (Turkish).

### Filter stress matrix

![Covariance consistency of four estimators in 15 conditions](../figures/readme/filter-stress-matrix.png)

Work package WP4.11. Grey cells show how many of 300 trials failed. The report also has three
estimator variants that ran in some of the conditions.
[Record](../../studies/phase17/results/wp4_11_filter_stress_matrix_confirmation.json) ·
[report](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md) (Turkish).

## Examples you can run

The first two figures share one synthetic OD run; the third is a separate recorded
visibility fixture.

### Paired batch fit

![Position error against known synthetic truth](../figures/quickstart/position-error.png)

BLS-LM and SRIF fit the same 124 observation rows over 30 minutes, with the same
initial guess and noise seed `20261015`. Dotted grey is the propagated initial
guess; solid navy and dashed teal are the fitted trajectories. The near-overlap
is visible agreement for this case, not a statistically supported ranking.

| Quantity | BLS-LM | SRIF |
|---|---:|---:|
| Initial-epoch fitted position error | about 43.17 m | about 43.17 m |
| Arc-end fitted position error | about 49.56 m | about 49.56 m |
| Range residual RMS | about 4.67 m | about 4.67 m |

One independent arc, one independent seed, Level 0 truth. Runtime, iteration count,
rank, native condition diagnostics and exact digits are recorded in the
[reference summary](../figures/quickstart/summary.json). Native condition numbers
refer to different internal matrices and must not be ranked against each other.

### Measurement fit

![Post-fit range and angular residuals](../figures/quickstart/residuals.png)

Observed-minus-computed residuals for the same paired fit. The CSV records angles
in radians; the figure converts them to arcseconds. These are post-fit residuals,
not sequential innovations; NIS/NEES confidence bands are therefore not attached.
The visible scatter alone does not establish whiteness or covariance consistency.

### Recorded station visibility

![Recorded station visibility samples](../figures/quickstart/fixture-visibility.png)

Six recorded epochs from the committed MATLAB/SPICE snapshot fixture. Squares
show recorded visible samples and crosses show recorded not-visible samples.
No continuous pass duration is inferred between the sparse epochs. This is a
different dataset from the idealized quickstart; it does not certify that arc's
station schedule. [Fixture identity and exact data keys](../figures/quickstart/visibility-source.json).

## Reproduce and audit

```powershell
python examples/quickstart_od.py --output outputs/quickstart
# Maintainer step: run only from a clean, committed checkout.
python tools/build_showcase.py --run outputs/quickstart
```

The second command explicitly replaces these curated documentation artifacts;
it verifies the run's hashes and records its source revision. It never regenerates
historical Phase 17 results. Review new numbers before committing them.

Source chain: [driver](../../examples/quickstart_od.py) →
[configuration](../../examples/configs/quickstart.json) →
[observations](../figures/quickstart/observations.csv),
[states](../figures/quickstart/states.csv),
[residuals](../figures/quickstart/residuals.csv) → figures and summary.
The visibility figure comes from [the recorded fixture](../../fixtures/spice_snapshots.json)
through [the gallery builder](../../tools/build_showcase.py).

Science review of the runnable examples: **Accept with caveats** as onboarding material. Robustness or
estimator superiority needs Monte Carlo support; real-world accuracy needs
independent validation. Current research conclusions remain in the
[authoritative study status](../../studies/phase17/reports/phase17_authoritative_status.md).
