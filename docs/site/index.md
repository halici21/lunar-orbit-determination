# Lunar Orbit Determination

Build reproducible lunar tracking experiments, fit orbital states, and inspect
recorded runs in a native desktop workspace.

**Where the project stands:** the [project status](../validation/project-status.md) page gives
the current branch and release, test results, gate verdicts and known limits.

**Start here:** [Run a data-free OD fit](../tutorials/quickstart.md) ·
[Explore the results](../research/results-gallery.md) ·
[Try the desktop tutorial](../tutorials/desktop.md) ·
[Check supported combinations](../validation/support-matrix.md)

![The Çözüm page of the Lunar OD desktop with the recorded tutorial run](../images/pages/console-1440x900-workspace.png)

## Main results

![Range residual of each LRO tracking pass, and the difference from the LOLA orbit](../figures/readme/lro-three-day-arc.png)

*One orbit from three days of real LRO tracking. The post-fit RMS is 1.03 m and 2.04 mm/s.
These are development data, not independent validation.*

![Largest difference from Orekit in nine comparisons, as a fraction of the limit](../figures/readme/orekit-agreement.png)

*Eight of nine comparisons with Orekit are inside their predeclared limits.*

The [results gallery](../research/results-gallery.md) has the other figures and their sources.

## Two ways to use the project

| Python library | Windows desktop |
|---|---|
| Configure and reproduce numerical experiments from scripts | Configure scenarios, monitor execution and compare recorded runs |
| Install with `python -m pip install -e .` | Extract the portable ZIP and open `LunarOD.cmd`, or use the source setup |
| Start with the seeded batch-fit tutorial | Follow the [desktop walkthrough](../tutorials/desktop.md) |

## Evidence you can inspect

The [gallery](../research/results-gallery.md) links every new plot to its data,
configuration, seed and producing source. The [validation guide](validation.md)
explains what CI checks and where research qualification begins. The
[study guide](studies.md) points to current conclusions and superseded records.
The [paired three-estimator experiment](../research/paired-benchmark.md) publishes
64 seeded trials, raw inputs, error distributions and solver-termination limits.

The [external cross-validation](../validation/external_cross_validation.md) compares the
dynamics and the two-way observables with Orekit.

The project is research software. Its main evidence is synthetic. One real LRO arc met its
fit limits and two GRAIL arcs did not. This does not establish flight qualification or
real-mission navigation accuracy.

## Reuse and citation

The source is [MIT licensed](../../LICENSE). Use [CITATION.cff](../../CITATION.cff)
and record the exact revision, study configuration, seed and external inputs.
No DOI has been assigned. [Release and DOI procedure](../development/releases.md).
