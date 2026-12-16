# Lunar Orbit Determination

[![Public checks](https://github.com/halici21/lunar-orbit-determination/actions/workflows/public-checks.yml/badge.svg?branch=main)](https://github.com/halici21/lunar-orbit-determination/actions/workflows/public-checks.yml)
[![Scientific nightly](https://github.com/halici21/lunar-orbit-determination/actions/workflows/scientific-nightly.yml/badge.svg?branch=main)](https://github.com/halici21/lunar-orbit-determination/actions/workflows/scientific-nightly.yml)
[![Documentation](https://github.com/halici21/lunar-orbit-determination/actions/workflows/documentation.yml/badge.svg?branch=main)](https://halici21.github.io/lunar-orbit-determination/)
[![Release](https://img.shields.io/github/v/release/halici21/lunar-orbit-determination?include_prereleases&filter=v*&label=release)](https://github.com/halici21/lunar-orbit-determination/releases/tag/v0.1.0-alpha.5)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**[Quickstart](docs/tutorials/quickstart.md) · [Status](docs/validation/project-status.md) · [Results](#results) · [Desktop](#desktop-workspace) · [Documentation](https://halici21.github.io/lunar-orbit-determination/) · [Download](https://github.com/halici21/lunar-orbit-determination/releases)**

A Python library and a native Windows desktop workspace for orbit determination in low
lunar orbit from ground radiometric tracking. It simulates tracking, fits orbits with batch
and sequential estimators, reads real tracking files, and records the configuration, seed
and source of each result.

![The Çözüm page of the Lunar OD desktop: trust summary, error chart and the selected record](docs/images/pages/console-1440x900-workspace.png)

The picture shows the [recorded synthetic UKF tutorial](docs/tutorials/desktop.md#explore-a-stored-run).
The desktop interface is in Turkish.

## What it contains

| Part | Contents |
|---|---|
| Dynamics | Moon, Earth and Sun gravity with the DE440 ephemeris; state-transition and parameter sensitivities. Scenario options: J2, solar radiation pressure, shadow events. Library options: GRAIL harmonics, lunar tide, lunar radiation pressure, Earth shadow |
| Measurements | Range, azimuth, elevation and range-rate; two-way range and counted Doppler with light time, station time and media. Library models: solid Earth tide, ΔDOR and lunar landmarks |
| Estimators | BLS-LM, SRIF and SR-UKF in scenario runs and the desktop. Library modules: extended and iterated Kalman smoothers, sigma-point smoother, dynamic model compensation, noise estimation |
| Tracking and orbit files | Reads UTDF, DSN TRK-2-34 and CCSDS TDM; writes CCSDS TDM, OEM, OPM and OCM |
| Desktop | Scenario setup, monitored runs, solution review, run comparison, archive, station catalogue, visibility and orbit design |

Each combination of model and estimator has its own limits. The
[support matrix](docs/validation/support-matrix.md) lists them.

## Status

State of `main` on 2026-12-16. The [project status](docs/validation/project-status.md) page
gives every number with its source, and all failed verdicts.

| Question | Answer |
|---|---|
| Which code is current? | `main`, the only permanent branch. The last application release, [`v0.1.0-alpha.5`](https://github.com/halici21/lunar-orbit-determination/releases/tag/v0.1.0-alpha.5), is from 2026-10-25. It does not have the desktop pages shown here |
| Do the tests pass? | Yes. Last finished [nightly run](https://github.com/halici21/lunar-orbit-determination/actions/runs/49639067955) of the whole suite (`51c660e`): 4,086 passed, 0 failed, 107 skipped, 35 expected failures |
| Does it agree with independent tools? | Mostly. Against Orekit, dynamics agree within 0.12 mm over one day and two-way range within 0.14 mm. Barycentric counted Doppler misses its limit: 3.8 µm/s against 1 µm/s |
| Does it work on real tracking data? | In part. A three-day LRO fit met its limits; it differs from the LOLA orbit by 2.0 / 9.9 / 12.3 m RMS (radial / along-track / cross-track). Two GRAIL arcs failed their limits. The sealed LRO hold-out days have not been evaluated |
| Is the V&V programme complete? | No. Phase gates as computed: F1 partial, F2 pass, **F3 fail**, F4 partial. F5–F8 are open |
| Can I use it for a mission? | No. It is research software without flight qualification |

## Results

![Time reveal of the recorded batch-fit error curves](docs/figures/quickstart/fit-preview.gif)

- **[First fit](docs/research/results-gallery.md).** BLS-LM and SRIF fit the same synthetic
  observations. The example needs no external data. It is one seed with a matched model, not a
  ranking of the estimators.
- **[Three-estimator comparison](docs/research/paired-benchmark.md).** 64 paired synthetic arcs
  under a predeclared design. The median final position error is 52.3 m at nominal noise and
  96.9 m at three times the noise. The medians of BLS-LM, SRIF and SR-UKF agree to 3 mm.
- **[Filter stress matrix](studies/phase17/reports/wp4_11_filter_stress_matrix.md)** (Turkish).
  15 conditions, 300 trials each. The SR-UKF states a correct covariance only with a 20 m prior
  on a 4-hour arc; the iterated smoother holds up to a 2 km prior.
- **[LRO orbit from real tracking](studies/phase17/reports/phase_f2_lro_od.md).** Range and
  Doppler of three days in September 2009. Post-fit RMS is 1.03 m and 2.04 mm/s. These are
  development data, not independent validation.

The [research studies guide](studies/README.md) lists every study with its outcome.

## Desktop workspace

- **Workspace navigation.** The sidebar follows the work: Senaryo, Koşu, Çözüm, Karşılaştır, Arşiv. The tools İstasyonlar, Görünürlük (contact plan and lunar ground track) and Yörünge tasarımı follow below.
- **Scenario setup.** Önizleme shows the estimator, measurement, epoch, force model and arc plan beside the form, and the exact JSON that the run will use.
- **Solution trust.** Çözüm puts the formal uncertainty, residuals, convergence, NIS consistency and error against the truth above the charts. A value without a record shows "Kayıt yok".
- **Recorded analysis.** Use the PyQtGraph plot to inspect position error, velocity error or normalized NIS. The plot, timeline, record table and orbit marker share one selection.
- **Orbit inspection.** Play saved epochs and toggle the orbit trace and sample points in the optional VisPy 3D view. The Qt projection is available when OpenGL cannot start.
- **Run comparison.** Carry the selected record and time window into the A/B view. Differences require an exact epoch, arc and station match, and an alignment checklist says what else differs between the two runs.

| Senaryo: form and live preview | Karşılaştır: two runs and their alignment | Yörünge tasarımı: orbit elements |
|---|---|---|
| ![The Senaryo page with the form and its preview](docs/images/pages/scenario-1440x900-workspace.png) | ![The Karşılaştır page with the two tutorial runs](docs/images/pages/comparison-1440x900-workspace.png) | ![The Yörünge tasarımı page with a polar orbit](docs/images/pages/orbit-designer-1440x900-workspace.png) |

[Every page](docs/images/README.md) is captured at two window sizes; a test compares the captures with the application.

From a source checkout, open **Örnek → Kayıtlı sentetik eğitimi aç** to explore the committed UKF example without SPICE kernels. The [desktop tutorial](docs/tutorials/desktop.md#explore-a-stored-run) shows how to compare the two saved seeds.

## Install

For a published Windows portable build, download the `*-windows-x64-portable.zip` asset from an [application release](https://github.com/halici21/lunar-orbit-determination/releases),
extract the full archive to a writable directory, and open `LunarOD.cmd`.
The current build is `v0.1.0-alpha.5`; its desktop is older than the pages shown above.
Use the source setup below for the current desktop and the committed recording.

The reference environment is Windows x86_64 and Python 3.13.2. Core package
metadata permits Python 3.10+, but other versions/platforms are not covered by
the desktop reference qualification.

```powershell
py -3.13 -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r requirements/windows.txt
.\.venv\Scripts\python.exe -m pip install -e .
```

For library-only use, install with `python -m pip install -e .` in your virtual
environment; add `-r requirements/dev.txt` for development. The import name is
`lunar_od`. No `PYTHONPATH` override is needed.

Library-only wheel imports, analytic propagation and kernel-independent
regressions are checked on Windows and Linux with Python 3.10–3.13.
This platform matrix is separate from desktop and kernel-backed qualification.

On Windows, `setup_windows.cmd` installs the pinned environment and editable
package. From the source checkout, use `launch_lunar_od.cmd` to start the desktop app. See the
[Windows guide (Türkçe)](docs/windows-quickstart.md) for external scientific data setup.

For optional VisPy 3D in the source desktop environment, install VisPy and use **3B · VisPy** in the **Yörünge** tab.

```powershell
.\.venv\Scripts\python.exe -m pip install vispy==0.17.0
```

## First orbit determination fit

```powershell
python examples/quickstart_od.py
```

No kernels or gravity downloads are required. The example saves CSVs, PNG/SVG
figures, the config, seed, environment and source hashes under `outputs/quickstart/`.
Follow the [tutorial](docs/tutorials/quickstart.md) for expected output and model limits.

For configured scenarios and the desktop:

```powershell
python examples/scenario_config_cli.py --schema
python examples/run_scenario_config.py config.json --dry-run
python desktop_app/main.py
```

The desktop can open without SPICE data. Scientific scenarios require the
[kernel setup](docs/windows-quickstart.md#spice-kernels); historical campaigns
may additionally require external data described in [data/README.md](data/README.md).

## Repository layout

```text
src/lunar_od/           importable scientific library
tests/                  unit, integration, regression and science checks
examples/               runnable examples and retained compatibility drivers
studies/                research studies with predeclarations, results and reports
docs/                   theory, validation, research and development guidance
desktop_app/            native application (separate from the library)
tools/                  setup, verification and maintenance utilities
fixtures/               small committed reference inputs
data/                   external-data policy (large data are not bundled)
archive/                immutable historical preservation material
requirements/          optional, development, docs and pinned Windows profiles
legacy/                earlier Tkinter and HTTP interfaces
.claude/                AI coding-assistant project instructions and skills (not used at runtime)
```

`.claude/` and `.graphifyignore` configure the AI coding assistant and its dependency graph
used during development; the library, tests and desktop app do not read them.

See the [architecture and artifact policy](docs/development/repository-layout.md)
and [research studies guide](studies/README.md) for reproduction and historical
path resolution. Local generated runs go to ignored `results/` or `outputs/`.

The root `requirements.txt` remains the standard core dependency file.
See [dependency profiles](requirements/README.md) and
[earlier interface commands](legacy/README.md) for the grouped optional tools.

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

## Research status and limitations

Most results are synthetic validation and model self-consistency studies. Passing tests, UI
checks or process completion do not establish navigation accuracy or estimator convergence.
The project claims no flight qualification and no independent real-mission validation.
Comparisons with external tools hold only for their documented assumptions.

The production planetary ephemeris is **DE440** since roadmap phase C4-I. Earlier results used
DE421, which remains selectable with `LUNAR_OD_PLANETARY_EPHEMERIS=DE421` and reproduces them
bit for bit.

For conclusions, superseded results and known defects, start with the
[project status](docs/validation/project-status.md), the
[authoritative Phase 17 status](studies/phase17/reports/phase17_authoritative_status.md)
and the [defect ledger](studies/phase17/reports/phase17_harden_defect_ledger.md).
The [baseline research guide](docs/research/research-guide.md) explains the
models and earlier experiment families.

## Citation and license

Use [CITATION.cff](CITATION.cff) and record the exact Git commit, study
configuration, inputs and seeds used. No DOI is currently declared.
Copyright and reuse terms are in the [MIT license](LICENSE). Third-party data
and dependencies retain their own terms.

See the [roadmap](docs/roadmap.md), [contribution guide](.github/CONTRIBUTING.md),
[security policy](.github/SECURITY.md) and [release procedure](docs/development/releases.md).
