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

## Two ways to use the project

| Python library | Windows desktop |
|---|---|
| Configure and reproduce numerical experiments from scripts | Configure scenarios, monitor execution and compare recorded runs |
| Install with `python -m pip install -e .` | Use source setup for the pages shown here. The portable ZIP with `LunarOD.cmd` is an older build |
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
