# Lunar Orbit Determination

[![Public checks](https://github.com/halici21/lunar-orbit-determination/actions/workflows/public-checks.yml/badge.svg?branch=main)](https://github.com/halici21/lunar-orbit-determination/actions/workflows/public-checks.yml)
[![Scientific nightly](https://github.com/halici21/lunar-orbit-determination/actions/workflows/scientific-nightly.yml/badge.svg?branch=main)](https://github.com/halici21/lunar-orbit-determination/actions/workflows/scientific-nightly.yml)
[![Documentation](https://github.com/halici21/lunar-orbit-determination/actions/workflows/documentation.yml/badge.svg?branch=main)](https://halici21.github.io/lunar-orbit-determination/)
[![Release](https://img.shields.io/github/v/release/halici21/lunar-orbit-determination?include_prereleases&filter=v*&label=release)](https://github.com/halici21/lunar-orbit-determination/releases)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**[Results](#results) · [Desktop](#desktop-workspace) · [Quickstart](#quickstart) · [Install](#install) · [Documentation](https://halici21.github.io/lunar-orbit-determination/) · [Status and limits](docs/validation/project-status.md) · [Download](https://github.com/halici21/lunar-orbit-determination/releases)**

Lunar OD finds the orbit of a spacecraft around the Moon from ground-station range and
Doppler. It is a Python library and a native Windows desktop workspace. It simulates
tracking, reads real tracking files, fits orbits with batch and sequential estimators, and
tests whether the stated uncertainty is correct.

| Real data | Independent check | Estimator tests | Test suite |
|:---:|:---:|:---:|:---:|
| **1.03 m · 2.04 mm/s** | **≤ 0.12 mm in one day** | **14 of 14 scenarios** | **4,261 passed, 0 failed** |
| range and Doppler fit of three LRO days | orbit difference from Orekit in five cases | synthetic arcs where the handed-over covariance stays correct | last finished nightly run |

<picture>
  <source media="(prefers-color-scheme: light)" srcset="docs/images/pages/console-1440x900-workspace-light.png">
  <img alt="The Çözüm (solution) page of the Lunar OD desktop: trust summary, error chart and the selected record" src="docs/images/pages/console-1440x900-workspace.png">
</picture>

*The solution page of the desktop with the [recorded synthetic tutorial](docs/tutorials/desktop.md#explore-a-stored-run).
The interface is in Turkish.*

## Highlights

- **Real tracking data.** Reads LRO tracking files (UTDF), DSN TRK-2-34 and CCSDS TDM. Writes
  CCSDS TDM, OEM, OPM and OCM.
- **Precise observables.** Two-way range and counted Doppler with light time, station clocks,
  solid Earth tide and media delays, plus ΔDOR and lunar landmarks in the library.
- **Full dynamics.** DE440 ephemeris, GRAIL gravity, lunar tide, solar and lunar radiation
  pressure, shadow events and state-transition matrices.
- **Batch, filter and smoother.** BLS-LM, SRIF and SR-UKF in scenario runs. Extended and iterated
  Kalman smoothers, sigma-point smoother and dynamic model compensation in the library.
- **Evidence before claims.** The limits of each study are committed before its first number.
  Failed verdicts stay in the record.

## Results

### An LRO orbit from real tracking

![Range residual of each LRO tracking pass, and the difference from the LOLA orbit](docs/figures/readme/lro-three-day-arc.png)

Three days of range and Doppler from September 2009 give one orbit. The post-fit RMS is
1.03 m and 2.04 mm/s; the limits were 2 m and 5 mm/s. The fourth day was predicted, not fitted.
The stated accuracy of the LOLA orbit is about 10 m. The fitted solar-pressure coefficient is
far above its physical prior, so the fit still absorbs a model error. These are development
data, not independent validation. [Report](studies/phase17/reports/phase_f2_lro_od.md)

### Agreement with an independent tool

![Largest difference from Orekit in nine comparisons, as a fraction of the limit](docs/figures/readme/orekit-agreement.png)

Eight of nine comparisons with Orekit are inside their limits. Barycentric counted Doppler is
outside: 3.8 µm/s against 1 µm/s, attributed to round-off in the reference calculation. The
gravity cases use a 20 s step limit; without it the default propagation is up to 1.7 mm from
its own converged solution.
[Report](studies/phase17/reports/wp5_1_orekit_oracle.md) ·
[How the tools are aligned](docs/validation/external_cross_validation.md)

### A covariance that stays correct from arc to arc

![Largest mean NEES/6 of the former and the current handoff in 14 scenarios](docs/figures/readme/covariance-handoff.png)

The former handoff between tracking arcs was too confident, by up to five orders of magnitude
in NEES. The current one stays below the limit of 1.5 in all 14 scenarios, two of them on a
held-out orbit. The scenarios are synthetic and have no force-model error.
[Report](studies/phase17/reports/wp4_10i3_formal_handoff.md) (Turkish) ·
[Design](docs/adr/0002-batch-formal-handoff-map-fit.md)

### Where each estimator can be trusted

![Covariance consistency of four estimators in 15 conditions](docs/figures/readme/filter-stress-matrix.png)

The iterated smoother holds up to a 2 km prior on 4-hour arcs. The SR-UKF needs a 20 m prior
and a 4-hour arc.
Outliers, coloured noise or a wrong force model make all four too confident.
[Report](studies/phase17/reports/wp4_11_filter_stress_matrix.md) (Turkish)

### Three estimators, the same data

![Final position error of BLS-LM, SRIF and SR-UKF at two noise levels](docs/figures/benchmark/position-distribution.png)

On 64 paired synthetic arcs the median final position error is 52.3 m, and 96.9 m at three times
the noise. The medians of the three estimators agree to 3 mm.
[Experiment](docs/research/paired-benchmark.md) ·
[a first fit that you can run yourself](docs/research/results-gallery.md#examples-you-can-run)

**More:** [every study with its outcome](studies/README.md) ·
[support matrix](docs/validation/support-matrix.md) ·
[results gallery](docs/research/results-gallery.md)

## Desktop workspace

| Senaryo: set up a run and preview it | Karşılaştır: compare two runs |
|---|---|
| ![The Senaryo page with the form and its preview](docs/images/pages/scenario-1440x900-workspace.png) | ![The Karşılaştır page with the two tutorial runs](docs/images/pages/comparison-1440x900-workspace.png) |
| **Yörünge tasarımı: design an orbit** | **İstasyonlar: choose ground stations** |
| ![The Yörünge tasarımı page with a polar orbit](docs/images/pages/orbit-designer-1440x900-workspace.png) | ![The İstasyonlar page with the station map](docs/images/pages/stations-1440x900-workspace.png) |

- **Set up and run.** The preview shows the exact configuration. Runs work in a separate process
  with live stages and a cancel button.
- **Judge a solution.** Uncertainty, residuals, convergence and consistency stand above the
  charts. A value without a record is shown as missing.
- **Compare fairly.** An alignment checklist says what else differs between two runs.

[All pages](docs/images/README.md) · [One-minute recording](docs/media/desktop/desktop-walkthrough.mp4) ·
[Tutorial](docs/tutorials/desktop.md)

## Quickstart

You need Python 3.10 or newer. This installs the library and runs the first example:

```powershell
git clone https://github.com/halici21/lunar-orbit-determination.git
cd lunar-orbit-determination
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -e .
.\.venv\Scripts\python.exe examples/quickstart_od.py
```

The example simulates tracking, fits the orbit with two estimators and saves tables, figures,
configuration and seed in `outputs/quickstart/`. It needs no kernels or gravity files.
The [tutorial](docs/tutorials/quickstart.md) shows the expected output.

The import name of the library is `lunar_od`. This propagates a circular orbit around a
point-mass Moon:

```python
import numpy as np
from lunar_od import propagate_state

MU_MOON = 4.9028e12  # m^3/s^2
radius_m = 1_837_400.0  # 100 km above the mean surface
speed_mps = np.sqrt(MU_MOON / radius_m)


def no_body(t_s):  # a zero mu below switches off the Earth and the Sun
    return np.array([1.0e9, 0.0, 0.0])


states = propagate_state(
    np.arange(0.0, 7201.0, 60.0),
    [radius_m, 0.0, 0.0, 0.0, 0.0, speed_mps],
    MU_MOON, 0.0, 0.0, no_body, no_body,
)  # shape (121, 6): position in m and velocity in m/s
```

## Install

| You want | Do this |
|---|---|
| The desktop, without Python | Download `*-windows-x64-portable.zip` from an [application release](https://github.com/halici21/lunar-orbit-determination/releases), extract all of it to a writable folder and open `LunarOD.cmd`. The current build is `v0.1.0-alpha.6` |
| The desktop, from source | Run `setup_windows.cmd`, then `launch_lunar_od.cmd`. See the [Windows guide (Türkçe)](docs/windows-quickstart.md) |
| The library | `python -m pip install -e .` in your virtual environment. Add `-r requirements/dev.txt` for development |

The reference environment is Windows x86_64 with Python 3.13.2. CI also checks library imports,
analytic propagation and the tests without kernels on Windows and Linux with Python 3.10–3.13. That
check does not cover the desktop or results that need kernels.

For the pinned reference environment:

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements/windows.txt
.\.venv\Scripts\python.exe -m pip install -e .
```

The optional 3D view of the desktop needs VisPy: see the
[desktop tutorial](docs/tutorials/desktop.md).

### Scenarios and the desktop

```powershell
python examples/scenario_config_cli.py --schema
python examples/run_scenario_config.py config.json --dry-run
python desktop_app/main.py
```

The desktop can open without SPICE data. Scientific scenarios require the
[kernel setup](docs/windows-quickstart.md#spice-kernels); historical campaigns
may additionally require external data described in [data/README.md](data/README.md).

## Status and limits

Research software, **not flight qualified**. State of `main` on 2026-12-16; the
[project status](docs/validation/project-status.md) page gives every number with its source.

| Question | Answer |
|---|---|
| Which code is current? | `main`, the only permanent branch. The current [application release](https://github.com/halici21/lunar-orbit-determination/releases) is `v0.1.0-alpha.6` |
| Do the tests pass? | Yes. Last finished [nightly run](https://github.com/halici21/lunar-orbit-determination/actions/runs/49776531270) of the whole suite (`083cf82`): 4,261 passed, 0 failed, 108 skipped, 35 expected failures |
| Does real data work? | In part. The three-day LRO fit met its limits. Two GRAIL arcs failed theirs. The sealed LRO hold-out days have not been evaluated |
| Is the V&V programme complete? | No. Phase gates as computed: F1 partial, F2 pass, **F3 fail**, F4 partial. F5–F8 are open |

Most results are synthetic. Passing tests do not establish navigation accuracy, and
comparisons with external tools hold only for their documented assumptions. The production
ephemeris is **DE440**; earlier results used DE421, which stays selectable with
`LUNAR_OD_PLANETARY_EPHEMERIS=DE421`. For superseded results and known defects see the
[Phase 17 status](studies/phase17/reports/phase17_authoritative_status.md) and the
[defect ledger](studies/phase17/reports/phase17_harden_defect_ledger.md).

## Repository layout

| Folder | Contents |
|---|---|
| [`src/lunar_od/`](src/lunar_od) | The importable library |
| [`desktop_app/`](desktop_app) | Windows desktop application |
| [`studies/`](studies/README.md) | Every study: predeclaration, script, result and report |
| [`tests/`](tests/README.md) | Unit, regression, science and contract tests |
| [`examples/`](examples/README.md) | Runnable examples and baseline drivers |
| [`docs/`](docs/README.md) | Theory, validation, tutorials and development guides |
| [`tools/`](tools) | Setup, checks, figures and release tools |
| [`requirements/`](requirements/README.md) | Dependency profiles; the core list is `requirements.txt` |
| [`fixtures/`](fixtures), [`data/`](data/README.md) | Small reference inputs; policy for large external data |
| [`archive/`](archive/README.md), [`legacy/`](legacy/README.md) | Preserved history; earlier Tkinter and HTTP interfaces |
| `.claude/`, `.graphifyignore` | Settings of the AI coding assistant; not used at runtime |

The [repository guide](docs/development/repository-layout.md) says where a new file goes.
Local runs go to the ignored folders `results/` and `outputs/`.

## Validation

```powershell
python -m pip check
python tools/check_repository.py
python tools/run_public_checks.py --junitxml outputs/public-checks.xml
python tools/run_tier.py commit
python -m pytest -p tests.desktop_preferences -ra
```

The first four commands need no external data. The last one runs the whole suite except the
slow tests. It needs the SPICE kernels and two lunar gravity fields: without them, every
comparison with an external reference fails. Tests that need other external study data are
skipped. The scheduled nightly on GitHub runs the whole suite with the slow tests. See
[test levels and CI](docs/assurance/test-levels.md),
[verification scope](docs/validation/verification.md) and [test categories](tests/README.md).

## Citation and license

Use [CITATION.cff](CITATION.cff) and record the exact Git commit, study
configuration, inputs and seeds used. No DOI is currently declared.
Copyright and reuse terms are in the [MIT license](LICENSE). Third-party data
and dependencies retain their own terms.

See the [roadmap](docs/roadmap.md), [contribution guide](.github/CONTRIBUTING.md),
[security policy](.github/SECURITY.md) and [release procedure](docs/development/releases.md).
