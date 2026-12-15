# Native scenario workflow

## Current page layout (2026-12-15)

The sidebar follows the work (`services/navigation.py`): Senaryo, Koşu, Çözüm,
Karşılaştır, Arşiv (Alt+1 to Alt+5), then İstasyonlar, Görünürlük and Yörünge tasarımı
(Alt+6 to Alt+8), then Ayarlar. [Every page as it looks now](../docs/images/README.md).
Sections below that predate this layout use the old page names; read them through this map:

| Old name | Now |
|---|---|
| Scenario Builder | **Senaryo** (measurement type and station network are in the main form) |
| Run Monitor, Çalıştır, Canlı koşu | **Koşu** — monitors the job started from Senaryo; no script picker |
| Sonuçlar, Analiz, result console | **Çözüm** tabs *Hata ve kovaryans* (was *Grafikler*) and *Kayıtlar* |
| Görev görünümü | **Çözüm › Genel görünüm** (first tab) |
| Koşu arşivi | **Arşiv** |
| Karşılaştırma | **Karşılaştır**; also opened from **Arşiv**, "← Arşive dön" returns |
| Temas planı, Yüzey izi | tabs of **Görünürlük** |
| Yörünge tasarımı | its own sidebar page |
| İstasyonlar | **İstasyonlar** (network presets removed: the executor accepts only single/multi) |

Removed: Genel bakış, Dosya tarayıcı, the legacy CSV summary comparison, and the
Dinamik / Ölçümler / Kestiriciler pages (their saved values reached no run).
Analiz is no longer in the sidebar; `controllers/analysis_controller.py` is kept
byte-identical because the R2 measurement-fidelity gate hash-freezes it.
Widget looks come from `styles/workspace_light.py`; pages pick a shared look with
`set_role(widget, "caption" | "eyebrow" | "placeholder" | "summary" | "log" | "disclosure" | "danger")`.
Two palettes exist since D1: the dark `workspace` (default) and `workspace_light`,
selected in Ayarlar. Use palette tokens (`C.*`), never hex literals, so both keep
working; `C.LAND` colours map land.

A change of any page changes its committed capture. Look at the change with
`python tools/capture_desktop_pages.py --check`, and replace the captures with `--update`
when it is intended.

**Çözüm › CCSDS dışa aktar** (WP6.2) writes the loaded arc solutions as CCSDS
OEM, OPM (selected arc) or OCM via `services/ccsds_export.py`; it needs the
manifest's `epoch_et_s`, so runs saved before it stay view-only. Contract and
tests: `docs/tutorials/ccsds-odm.md`.

Launch `python desktop_app/main.py` with the desktop dependencies installed.
Choose Scenario Builder, configure a scenario, and press Run Scenario.
The form is saved in a unique `desktop_runs/<name>_<id>` folder below the chosen
output directory. Relative output paths resolve against this checkout.

Run Monitor launches `desktop_app/scenario_job.py` via QProcess. The child validates
the form-to-backend translation with the canonical ScenarioConfig loader, then calls
`examples/run_scenario_config.py::run_configured_scenario`. The UI stays responsive.
When the child writes a completion record and exits successfully, the console opens
that exact run. Disable “Tamamlanınca konsolda aç” to stay in Run Monitor.

## Station catalogue

The separate **İstasyonlar** catalogue page filters table rows by name/network
code. Ctrl+F focuses and selects the query; the clear button restores all rows.
The status line reports visible/total and selected counts. CSV export includes
all filtered rows, independent of the selected rows, and is disabled for an
empty result. Its map continues to show the full catalogue, as the search help
states. This catalogue filter does not change a scenario or recorded-run geometry.

Sorted rows retain a stable reference to their filtered source record. Edit,
delete and network-preset actions resolve the displayed row through that
reference; map picks locate the named station in the current visual order.
Filtering/rebuilding clears the earlier selection, preventing a row number from
silently selecting a different station. CSV still exports all filtered records.

Coordinate and uncertainty headers sort full numeric values independently of
display rounding. Numeric cells are right-aligned; hover for their full value
and displayed unit. Undefined values (—) sort last ascending and first
descending, separately from zero. CSV retains source values, units and filtered
source order.

Catalogue-wide actions (search/export/add) and selection actions (network preset,
edit/delete) stack into two rows when they cannot fit side by side. The outer
catalogue page fits the 760×420 minimum window without horizontal scrolling;
vertical scrolling and the table's own horizontal/vertical scrollbars remain.
All seven columns and their units remain available. Resizing preserves the
query, selection and existing Matplotlib canvas. The catalogue map uses equal
degree scales and fits a 2:1 world rectangle; this equirectangular projection
does not preserve distances or areas on the Earth.

The catalogue's network-color key is a wrapping Qt text row below the canvas,
outside geographic coordinates. It describes the full catalogue even while
the table is filtered. A star identifies a custom station; its color still
identifies its network. Unknown network codes use the same fallback color as
their plotted markers. The key refreshes after a successful map rebuild and
hides for an empty catalogue. Its text is escaped before rich-text rendering.

Catalogue names avoid map edges, other text and station markers using the actual
renderer size. Multiword city names are retained; thin leaders attach displaced
text to unchanged geographic points. Click a name or marker to select its full
source record in the table. Leaders themselves are not selection targets. Dense
or oversized custom names may hide; all markers and table records remain.

## Independent visibility planning

**Temas planı** uses the fixed example initial state and existing SPICE worker,
with 600-second geometric-visibility samples. Until the first result, both Görünürlük
tabs show a dimmed map and the action that fills them; the station map fills the
markers of the selected stations. Mission is the recorded-run
measurement timeline. The caption shows epoch and submitted duration/elevation/
gap settings; its tooltip lists the actual stations. Request controls lock while
pending. Later edits mark the displayed/exported prior request; restoring values
clears the warning. Data/figure/context are promoted after plotting succeeds.
Calculation or plot failure retains the known previous pair, or keeps exports
disabled when none exists. CSV/PNG schemas are unchanged; the UI snapshot is not
a persistent manifest. Alt+S/E/B focuses duration/elevation/gap. Small windows
retain existing page scrollbars; all parameter/export controls remain reachable.

## Mission overview

New installations open **Görev görünümü**. Saved safe workspace pages remain
restorable. Stations, visibility planning and lunar ground track are primary
sidebar tools; opening the mission page does not load Matplotlib, propagate an
orbit or run a solver. Its Earth coastline and station coordinates are local
tracked data. Without a run, markers represent the station catalogue.

Before any run is opened, orbit and Gantt placeholders give opening instructions.
Once a run is loaded, missing state history and missing station geometry are
described specifically as missing data in that result. The same text is exposed
in the plots' Qt accessibleDescription; successful loading clears the empty
description. Resetting either widget to no result restores the opening guidance
and invalidates its cached plot. No samples or contacts are generated by these
placeholders.

The archive's **Harita ve yörüngeyi aç** routes through the same background,
hash-verified loader as Result Console. An accepted result snapshot is shared
with the mission page. Failed replacements preserve the previous result and
show the load error; a folder containing multiple runs opens the visible console
picker. The console also has a **Görev görünümü** shortcut.

Mission view shows the loaded run's verified process status alongside its
recorded arc-success fields. Missing success fields remain unknown; completion
and truth states do not infer convergence. The same status formatter is shared
with the console and computes no error statistics. The status is refreshed only
when a result is accepted, not on playback frames. **Koşu ayrıntıları** opens the
same shared result's **Koşu** inspector tab without reopening its source files;
leaving mission view pauses playback. The action is disabled before a result is
loaded. A failed replacement retains the previous loaded result's status.

Orbit playback, measurement Gantt and active station markers share a recorded
sample time. Gantt clicks snap to the nearest stored state; playback selects the
last available sample at its elapsed simulation time. There is no interpolation,
propagation, station ephemeris computation or estimator execution in playback.
The timer uses monotonic wall time and stops on hiding/closing the page.
Map, Gantt and orbit backgrounds are cached independently of the cursor.

The station dropdown, map marker/name and Gantt row label share selection. The
dropdown supports native keyboard navigation; selecting a row label does not
change time. "Tüm istasyonlar" clears the highlight. The status text distinguishes
an epoch with no recorded measurements from a run with missing geometry/state
history. Selection is reset on replacement with a different run. Mission plots
stack vertically below 920 logical pixels of page width; the other pages retain
their existing scrollable width. Splitter panes cannot collapse.

The mission map fits a centered 2:1 equirectangular rectangle at every viewport
size. Land, markers and hit testing share the same projection. Selected station
labels get priority, stay within the map bounds and can be clicked by name;
optional labels may hide where crowded, while all markers and dropdown entries
remain. An explicit selection is retained for marker centers indistinguishable
at integer pointer resolution. The dropdown resolves coincident station pairs.

New native bundles include `*_mission_geometry.json`, referenced by manifest
`mission_file` and `mission_sha256`. It records exact local station identities
and coordinates from PreparedArc.pass_geo and actual obs_data epochs. Station
IDs are translated from the observable's one-based ID column to zero-based IDs;
the station list never comes from a global catalogue index. Adjacent observed
epochs within the configured sample step are grouped, gaps and arc boundaries
are retained, and singleton measurements remain zero-duration events. Scope is
`recorded_measurement_samples`, not continuous visibility or radio contact.
The typed geometry file is limited to 16 MB, 100 stations and 250,000 windows.
It must be in the same folder and match its saved SHA-256. Geometry stays in
the shared result snapshot for rendering; comparison report metadata does not
duplicate its windows, while source hashes still include its file. Legacy bundles remain
readable without this sidecar; no contact windows are inferred from arc bounds.

Display altitude subtracts a fixed 1737.4 km reference Moon radius. Inclination
is relative to the stored frame's XY plane. Semi-major axis, eccentricity and
period are instantaneous two-body descriptors using only the saved truth-force
manifest's lunar GM; without that GM they stay unknown. Unbound states have no
invented bound-orbit period. Expandable help explains these conventions.

## Settings

Days become duration_h; state_step_s becomes sample_step_s; noise_enabled becomes
noise; network_name becomes network. The form seed is passed explicitly as both
measurement_seed and cold_start_seed. Both seeds are persisted, not inferred.
Numerical and UKF tuning fields survive form roundtrips and are passed to the backend.
The backend validates supported estimator/measurement combinations.

Only the canonical single/multi station networks are executable by this runner.
Custom station networks fail with an explicit message.
Visibility mode uses the configured elevation mask and gap threshold.
Prescribed mode requests planned time windows but retains the **actual** station
visibility mask: invisible stations never generate fake observations. Adjacent
closed windows do not duplicate a boundary sample. In this mode the gap threshold
does not determine the planned window boundaries.

Desktop scheduling options are opt-in keyword arguments. Existing calls that omit
desktop_options keep their existing scheduling and numerical defaults. The fixture
is resolved from the producing checkout instead of the process's current directory.

## Output bundle

- job.json: run ID, original form, mapped inputs, scheduling settings and seeds.
- effective_config.json: backend-validated complete config, including defaults.
- `<name>_force_model_manifest.json`: existing canonical force-model provenance.
- `<name>_summary.csv` and comparison PNG: existing report outputs.
- `<name>_arc_solutions.csv`: one recorded estimate per solved arc.
- `<name>_truth_states.csv`: stored reference trajectory from the actual propagation.
- `<name>_result_manifest.json`: units, frame, epoch, producer, seed, source metadata.
- completed.json: explicit completion protocol for this run.

The manifest records HEAD and whether the checkout has local changes. Selected code
file hashes are captured at artifact serialization; this is not a complete runtime
or environment snapshot. The source tab includes hashes of the persisted job,
effective config and force contract.

## Scientific display contract

BLS/SRIF arc state/error belongs to the start epoch. UKF arc final state/error belongs
to the last observation, which may precede the visibility window endpoint. The
console displays the recorded epoch and never re-propagates a state to another time.
Reference trajectory and arc estimates are labeled separately. An arc-mean NIS is
never labeled as an individual update NIS. Backend operational_success=False stays
false, even if the process exits successfully. Full online UKF update history is
not available from this scenario runner; the existing *_ukf_updates.csv format
continues to support such histories.

Cancellation and failed process starts restore the controls. Failed or cancelled
runs cannot trigger automatic result opening. Partial output folders are retained
for diagnosis. A manually opened arc CSV without completed.json is marked as a
possibly partial result. Source files are read-only in the console.

## Real-run archive

Choose **Koşu arşivi** from the sidebar or Result Console. The default root is
this checkout's `results/`; choose another root for outputs written elsewhere.
The recursive index recognizes only `*_arc_solutions.csv` and
`*_ukf_updates.csv`. It indexes CSV structure and metadata in a background task;
numeric values and source hashes are validated when opening/comparing a run.
The index never loads trajectories eagerly. Refresh runs again on page entry.

Search includes run name, UUID, path, network and seed. Filters cover estimator,
record kind and process status; sorting/filtering retains exact source identity.
Names need not be unique: the UUID and path distinguish repeated runs. The details
pane exposes the stored metadata, effective configuration and scheduling options.

Process status means completion protocol present/missing, legacy provenance or
index error. **Completed does not mean operational_success=True.** Missing
completion and invalid/legacy artifacts remain visible. A moved folder is accepted
only when its completion UUID/result basename match; its old path is explicitly
noted. There is no archive delete/edit operation. Cancelling a scan or encountering
an error preserves the previous index; stale worker responses are ignored.

Select one row to open the source in Result Console; Ctrl-select two rows to open
**Karşılaştırma**. The previous CSV summary utility remains reachable through
**Diğer CSV özetleri**. Archive/comparison pages load only when visited.

## Recorded A/B comparison

Choose two distinct result files or send two archive rows. A/B source loading,
hashing, validation and export use background tasks. Failed/cancelled replacement
loads preserve the last accepted comparison. Edited selectors do not relabel the
currently displayed data. Each source can be reopened in Result Console.

Each run shows its trust header (final 3σ, residuals, convergence, NIS, error versus
truth). **Hizalama** lists what a fair comparison holds equal: true trajectory,
measurement model and schedule (with the SPICE kernels of `<run>_run_provenance.json`),
visibility, noise seed, initial error (seed and arc order) and initial covariance.

| Status | Meaning |
|---|---|
| Geçti | both runs recorded the evidence and it is equal |
| Uyarı | the declared variable ("İncelenen değişken") differs and explains the difference: no other recorded setting that can cause it has changed |
| Kaldı | a difference the declared variable does not explain |
| Kayıt yok | one run did not record the evidence |

The line under the summary names other changed settings, different code or package
versions and runs with uncommitted code. The source paths
fold after a load; **Kaynak dosyalar** shows them again.

The screen provides charts, exact matched rows, statistics, settings differences,
source snapshots and interpretation limits. The selected configuration variable
is marked in the difference table; other differences remain visible. Configuration
name/output path are ignored as comparison variables; source/job hashes, seeds,
code hashes, measurement/force settings and schedule differences are retained.

Pairing requires known/equal epoch, time scale, frame, origin and record kind, plus
matching station ID conventions. A pair uses **exact t_s, arc_id and station key**;
different epochs are never interpolated or propagated. Duplicate keys are excluded
as ambiguous. Update history and final arc solutions cannot pair. If station ID
conventions are absent on both histories, that uncertainty is explicitly noted.
Batch station keys use the recorded observed_station_ids field.

Compatible sources share chart axes. Incompatible references use separately
labeled axes and disable record deltas. Unknown/different NIS scopes use separate
panels; absent NIS stays absent. Batch solutions are discrete markers, not a fake
continuous trajectory. Plot decimation keeps pixel extrema and source gaps.
Matched row/chart selection uses original record indices. Small windows scroll
the chart area instead of cropping axes. No scientific plotting library is loaded
for these pages.

Median, p95 (linear order-statistic quantile), max and RMS of recorded error norms
are shown with N for **all records** and **exactly paired records** separately.
CSV delta is B minus A of the recorded scalar error norms, not a Cartesian state
difference. NIS/NEES acceptance or algorithm ranking is not computed. The checklist
needs records: measurement values are not compared, and desktop jobs do not record
their initial covariance, so that row shows Kayıt yok. A single arc/seed cannot establish statistical significance; small N
is explicitly called out.

Export writes `lunar-od-recorded-comparison-v1` JSON with units, snapshots, alignment, metadata,
source SHA-256, notes, differences and statistics, plus a `_paired.csv` only when
N>0. Source overwrite is rejected; zero-pair export rejects an existing stale
paired CSV name. Outputs are staged before replacement; cancelled staging leaves
previous exports intact. Each file is replaced individually (the two files are
not a transactional filesystem bundle). Sources changed during loading, changed
between snapshot/hash reads, or violating a persisted job SHA-256 are rejected.

Targeted verification: `tests/test_recorded_run_workspace.py` plus the console,
desktop workflow and existing config/UI regression modules. These are frontend
and artifact-contract checks; full estimator/scientific acceptance campaigns
remain separate.


## Derive a new scenario from a native run

Select one native archive entry and choose **Koşuyu temel al**. A background
worker verifies result sources, manifest/job hashes, the complete typed native
form and its agreement with the stored job. It also compares the saved effective
configuration against the current canonical configuration. Unsupported fields,
missing values and changed defaults produce an explicit error instead of guessed
settings. Legacy CSVs without a native job cannot supply a complete editable form.

The recovered form opens as a new draft with a copied name and source banner.
**Önceki taslağa dön** restores the draft that was open before recovery. Choosing
a preset or importing another form clears the recovered origin; ordinary edits
retain it. Opening a draft does not run a solver. Starting it creates a new UUID
and output directory, preserving the original source files. The new job records
the parent UUID, verified sources, original form and each changed form field.
The archive detail panel displays the parent and changed fields; searching a
parent UUID also finds its derived runs.

Numeric inputs expand to represent saved ranges and precision. Seeds support
the complete uint32 range. Execution still uses the current code and environment:
recovery is a new run based on verified saved settings, not a historical runtime
snapshot or guarantee of bitwise reproducibility.

## Save and reopen a comparison workspace

The comparison export now includes the active tab, axis mode, paired-only mode,
time range and selected source record IDs. Choose **Kayıtlı karşılaştırma aç** to
reopen its JSON report in a fresh application window. Loading verifies the full
source set, SHA-256 hashes and byte sizes, then recomputes pairs and statistics
from those sources. Persisted metric values are not trusted as calculation input.
A selection absent from the verified pairs is rejected.

Relative source paths accompany original absolute paths. A report and its source
directory tree can move together if their relative layout is retained. Older
reports containing only absolute paths still work. The report is not a
self-contained source archive: its source files and sidecars must remain
available. Missing or changed sources, invalid views and cancellation preserve
the previously accepted comparison. Loading/hashing/export run off the UI thread.

Verification for this stage: `tests/test_run_workspace_resume.py`, the existing
archive/comparison/console/config/UI tests, and a real native run followed by
export and reopening in a fresh MainWindow. These checks establish frontend and
artifact workflow behavior; they do not establish scientific estimator accuracy.


## Unified research workflow

The sidebar presents Senaryo, Çalıştır, Sonuçlar, Arşiv and Karşılaştırma in
workflow order. Alt+1 through Alt+5 select these pages. Advanced tools remain
available in a collapsed section; opening a tool programmatically expands it.
Expanding the section does not construct its pages. A button group keeps one
active route across the two sidebar levels. Settings remains separately available.
Page construction errors have a retry action.

Results includes a readable run inspector beside the existing linked plots:
identity, recorded settings, frame/epoch/units, source lineage and field changes,
source hashes and notes. Technical JSON remains available in a secondary tab.
The archive provides a readable summary and opens the full inspector. Details
are read/verified on the result worker, not during paint or navigation.
Completion status validates the completion UUID/result basename separately; it
does not imply estimator success. Missing provenance is explicitly unknown.
Failed or cancelled replacements retain the accepted charts, inspector and
source path. Compact windows scroll the plot area.

Archive, comparison, scenario, run monitor and result inspector share the
neutral workspace control styles. The log keeps severity text markers. Empty
logs provide a next action; inputs have visible focus and usable text height.

TrackingChart keeps a PyQtGraph series per diagnostic and updates the cursor
independently. Source or filter changes, the time window, scale and title refresh
the plotted data. Dense traces preserve bucket extrema and endpoints. Arc
boundaries and missing values interrupt continuous lines, and batch solutions
remain discrete. The run selection and export use the original rows. See
`tests/test_tracking_render_semantics.py` and `tests/test_workflow_polish.py`.

## Appearance

Stored orbit plots reserve separate wrapped text bands for the legend, drag/zoom
help, frame, kilometre units and selected saved-state epoch. Orbit geometry and
the current-state marker are clipped to the intervening drawing viewport, so
zooming cannot obscure those labels. The complete orbit is smaller at the
minimum plot size; zoom remains available. Playback keeps the cached base image.

Appearance is stored under app_settings/appearance in the existing QSettings.
Save the choice on Settings and reopen the app; changing a preference never
reconstructs an active scenario or interrupts a worker. An unknown or retired choice
loads the default palette and leaves a notice on Ayarlar.
Both main.py and the standalone result_console.py resolve the theme before
importing page or plot modules. The legacy MPL_DARK name is retained for callers,
but its colors follow the selected palette.

The results page separates charts and recorded rows into tabs. Filters and the
inspector are expandable, retaining selection, source rows and filter values.
The filter button shows the visible/total count when rows are excluded.
The scenario form groups arc and measurement fields under Advanced settings.
JSON preview is optional; run/save/import/analysis actions, source provenance
and draft recovery remain independently accessible.

## First-run archive and existing results

Before a workspace has produced its first run, the default results folder may
not exist. The archive shows an empty state with instructions to run a scenario
or choose another folder. Opening this page does not create directories.

A missing folder explicitly selected by the user remains an error, and the
previous indexed rows are preserved. Use the folder selector to open results
from an earlier checkout. The chosen folder is restored after normal shutdown;
source files remain in their original location.

## Session and compact desktop behavior

On normal shutdown, the app stores source identities and view preferences.
The last results/comparison/archive page is reopened. Other saved pages load on
first navigation. Sources pass the normal validation loaders; old filters and
selection are restored only when the source hashes match. Missing files remain
recoverable through the visible error/retry flow. Startup never launches a solver.
This is normal-close persistence, not recovery of an interrupted solver process.

The page viewport scrolls when controls do not fit. Hidden pages do not impose
their height on the current page. Desktop scale factors 1, 1.25 and 1.5 were
checked with a 1366×768 screen scenario. These are offscreen Qt checks; a full
manual desktop acceptance pass with a long real run remains outstanding.

## Result and comparison summaries

Process completion, operational success and recorded stop reasons are displayed
separately. Operational success does not establish convergence. Missing NIS,
reference trajectory or verified runtime information remains explicitly missing.
Comparison uses exact epoch/arc/station matches. Displayed B−A changes are changes
in recorded error-norm medians, not state-vector differences or algorithm rankings.
Zero baseline errors never produce a fabricated percentage.

## Verification

Install requirements/windows.txt for the recorded Windows environment.
From the repo root on
PowerShell, run:

```powershell
$env:QT_QPA_PLATFORM = "offscreen"
$env:QT_QPA_FONTDIR = Join-Path $env:WINDIR "Fonts"
python -m pytest -p tests.desktop_preferences tests/test_compact_recovery.py tests/test_desktop_workflow.py tests/test_large_workspace.py tests/test_recorded_run_workspace.py tests/test_result_summary.py tests/test_run_workspace_resume.py tests/test_tracking_console.py tests/test_tracking_render_semantics.py tests/test_workflow_polish.py tests/test_workspace_appearance.py tests/test_workspace_session.py tests/test_pytest_desktop_app.py -q
```

The opt-in preferences plugin writes only temporary QSettings files. On Windows,
QT_QPA_FONTDIR gives the offscreen Qt backend access to system fonts so layout
and screenshot checks render text. Normal desktop launch uses the Windows backend.
This set passed 142 tests on the clean main-based UI branch. It covers recorded
artifact integrity, process lifecycle, archive/clone/compare/export/reopen,
rendering semantics, session recovery and compact layouts. These tests do not
qualify estimator physics or all legacy scientific pages.

## Environment readiness (2026-10-10)

The status-bar Environment button opens Settings → Hesaplama ortamı. A separate
QProcess imports the runtime packages, compares the validated profile, inventories
all ten canonical REQUIRED_KERNELS, and loads them with the unchanged backend
loader order. Missing, empty, unreadable, or malformed files cannot report ready.
The DE440 atomic pair remains required. The GUI SPICE pool is not touched.

The selected kernel directory persists in app_settings/kernel_directory and is
applied to this desktop process before any page loads. Child jobs inherit the
current override; clearing it restores the environment inherited at desktop launch.
A saved missing directory fails closed in the probe. ProcessWorker reconstructs
its environment on every launch so reused processes cannot retain a stale selection.

Scenario Builder preflight captures the submitted form, checks its duration and
both padded sampling-grid endpoints, and only then persists the UUID/job folder.
Failure opens the report without creating a job; timeout and process failure never
start the solver. Probe shutdown also cancels a pending scenario launch.

SPICE queries sample the fixture epoch and, for a submitted scenario, midpoint/end
of the largest padded grid: Earth/Sun relative to Moon, J2000→ITRF93, and explicit
DE421/DE440 lunar PA frames. This is sampled operational readiness, not continuous
coverage, statistical validation, or convergence. Output permission checks create
no files and cannot guarantee a later write. High-degree gravity/campaign assets
are outside this baseline check. Historical script launches from Run Monitor retain
their own validation; the automatic run gate applies to Scenario Builder.

## Ground-track window sizes

**Yüzey izi** and **Yörünge tasarımı** keep their side-by-side layouts in a wide
window. With less than 900 px of page content width, the controls appear above
the plot. Use the page's vertical scrollbar to reach Compute, Play/Reset,
exports and the displayed-result source/settings, or the designer's Generate
button and 3-D preview. The station list retains its own bounded scroll.
Resizing preserves the current result and parameters. These remain separate
SPICE/analytical examples; the saved run's linked orbit and measurement-sample
Gantt belong to **Görev görünümü**.
