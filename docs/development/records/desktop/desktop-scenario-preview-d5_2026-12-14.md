# Senaryo two-column layout and live preview (D5)

- Date: 2026-12-14 (work 2026-12-12 to 2026-12-14)
- Request: the owner said "Start D5" (2026-12-12 22:42 UTC); scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §9.1 and §10.
- Owner decision (2026-12-12 22:43 UTC, answer "D5'i ikiye böl"): D5 is the two-column
  layout, the live preview, the byte-identical JSON and the validation messages. The
  orbit designer hand-off becomes a separate package, D5b. The runner always takes the
  initial state and the epoch from `fixtures/spice_snapshots.json`, and the scenario
  config has no field for them. D5b therefore needs those fields in the byte-preserved
  `src/lunar_od/scenario_config.py` and `examples/run_scenario_config.py`, and a
  re-freeze (REQ-SW-007) with its own approval. D5 changes no byte-preserved file.
- Base: `ui/d4-run-stages` (D4), stacked on D3, M1, T1, D2, D1 and the brief
- Receipt: [desktop-scenario-preview-d5-receipt_2026-12-14.json](desktop-scenario-preview-d5-receipt_2026-12-14.json)
- Done when (brief §10): preview and submitted JSON are byte-identical for the same inputs.

## What changed

| Area | Change |
|---|---|
| Layout | Two columns in a splitter (`controllers/scenario_layout.py`). Left, 480 px: template, identity (Ad, Açıklama, Çıktı klasörü) and four numbered steps, *Yörünge ve epok*, *İstasyonlar ve ölçümler*, *Kuvvet modeli* and *Kestirici* (`widgets/step_section.StepSection`). A collapsed step shows a one-line summary. The arc plan and the measurement-model fields are behind "Gelişmiş: yay planı ve ölçüm modeli" in step 2. Right: the preview (`widgets/scenario_preview_panel.ScenarioPreviewPanel`). The action row `Koşuyu başlat`, `Kaydet…`, `Aç…` stands above both columns. The shell gives every page at least 720 px (`_VisiblePageStack` in `desktop_app/app.py`, since `9ed061f`), so in a 1440 × 900 window a row below the columns is under the visible area (687 px). Keyboard order follows the screen: draft recovery and the action row, then the form, then the preview. |
| Submitted JSON | `services.scenario_execution.submission_text(model)` builds the submission document: schema `lunar-od-desktop-submission-v1`, the effective `config` without the run folder, the runner `options` and the `form`. The JSON preview shows it, `Kopyala` copies it, and `prepare_desktop_job` writes the same bytes to `submission.json` in the job folder. The job itself runs `job.json`, which `prepare_desktop_job` builds from the same `execution_payload(model)` and adds the run identity (id, time, run folder) to; `scenario_job.py` checks that its config and options equal `execution_payload` of its form. `QTextDocument.toPlainText()` changes U+00A0, U+2028, U+2029, U+FDD0 and U+FDD1 into a space or a line feed. `submission_text` writes these five characters as JSON escapes (same value), so the text read back from the preview is byte-identical to the file. |
| Preview values | The metadata block shows the estimator, measurement, network and duration as chosen on the form, and the frame (MCI J2000, the frame of the runner's initial state). `services.scenario_preview.scenario_preview(model)` adds what the form does not set: the epoch (UTC) and the initial state with its source; the measurement and cold-start seeds; the truth force-model terms and fingerprint; the planned arc windows. The fingerprint comes from the same call as Stage B of `run_configured_scenario`, so it equals `truth.fingerprint` in the run's `<name>_force_model_manifest.json`. The planned windows use the runner's time grid (`runner_time_grid`, the expression of the byte-preserved runner) and `planned_segments`. |
| Validation | The preview runs on each form change, on the UI thread (timing below). An invalid form disables `Koşuyu başlat`, names the field in the status pill and next to the button, gives the field a red border, opens its step, and scrolls the whole field into view. The action row stays in view; only a short window that must show a field near the end of the form scrolls the page past it, and the hint still names the field. An arc field that the arc mode hides stays visible while it is marked. `FIELD_WIDGETS` maps each message to its widget: the messages of `execution_payload` and `submission_text`, the plan check, and the three cross-field rules of the scenario config that the form's choices can reach (`Başlangıç`, `Menzil hızı modeli`, `Işık zamanı`). A message about a field that is not on the form (for example `ephemeris_step_s`, `min_visibility_samples`, `visibility_enabled`, `max_arcs`, or `bias_mode` from an opened file) names no widget; the pill and the hint then say "form". An invalid form makes no job folder. |
| Plan check | A prescribed plan in which no window can become an arc is invalid: zero windows (the arc is longer than the run), or fewer samples per window than `min_visibility_samples`. The runner skips such windows and stops with "ölçüm yayı oluşmadı" after the truth propagation. The plan row states the runner's rule: a window becomes an arc with at least `min_visibility_samples` samples (visible or not) and at least one visible sample. |
| SPICE state | When the last environment report has a SPICE error (kernel folder, kernel file or SPICE load), the preview shows an `ErrorPanel` with the first problem, their number and an `Ayarlar › Ortam` button. |
| Pre-run check | While the pre-run environment check runs, the form, `Aç…` and `Önceki taslağa dön` are locked, and an archived scenario (`Arşiv › Ayarları düzenle`) cannot replace the form; the status bar says why. So the job runs the form on the screen. |
| Units | `src/lunar_od/units.py` (common layer) is the first conversion module of the engineering rules: `m_to_km`, `h_to_s`, `days_to_h` and `days_to_s`, tested against NIST SP 811 (2008) §4.3, Table 5 and §5.1.1, Table 6 (key `nist_sp811_2008` in `docs/references.bib`). The preview shows the initial \|r\| in km through it, and `execution_payload` converts its time limits through it. |
| Captures | `tools/capture_desktop_shell.py --view scenario`, `scenario-invalid` and `scenario-spice`; the last one points the kernel folder at an empty temporary folder. |

## Timing

Measured on the development PC with an idle CPU (2026-12-14, `time_preview.py` in the
receipt): with the plan cached, a form change takes 0.18 ms (median, n = 50); 0.58 ms
when the force identity is computed again (median, n = 30). The plan is cached per
duration, step, arc duration and arc stride. The largest plan within the form's spin
limits (365 d, 0.5 h arcs every 0.5 h: 17 520 windows) takes 49.9 ms once (median,
n = 5). An opened file is not held to those limits: 249 573 windows take 663 ms once
(median, n = 3).

## Defects found on the way (separate commits)

1. **The desktop preflight was never ready** (before D5, also on `main`). Since WP7.4
   (`f54d01f`, 2026-11-01) `load_spice_kernels` imports `lunar_od.kernel_manifest`. The
   environment probe ran a path-loaded copy of `spice_loader.py`, so its SPICE check
   failed on every machine with "attempted relative import with no known parent
   package". `Koşuyu başlat` then always opened Ayarlar and never started the run. The
   probe now calls the package loader, with its manifest check, after every dependency
   imported. After the fix the real probe reports ready in 5.7 s on this machine
   (measured). Tests: `test_real_probe_accepts_the_installed_kernels_with_their_manifest_check`,
   and `test_real_probe_rejects_a_spice_valid_kernel_the_manifest_does_not_know` (a text
   kernel with one more comment line loads in SPICE, and only the manifest rejects it).
   Both L7, `qt spice`; both fail without the fix.
2. **A missing kernel file was named with the OS text.** A kernel file missing from an
   existing folder showed `[Errno 2] No such file or directory: '<full path>'`, with
   doubled backslashes. It now says "Dosya eksik", as when no folder is found; the
   "Kernel klasörü" row names the folder. New test
   `test_missing_kernel_file_is_reported_without_repeating_the_folder_path`; it fails
   without the change.

## Independent review

Three reviews ran. The first two had four dimensions each, and a verifier per dimension
tried to refute each finding: the first (eight agents) reviewed the D5 commit (`324d1b5`,
later amended to `946bfc0`), the second (seven agents) its fixes. Their confirmed findings
are fixed in `c686d43`. A third, single-agent review of `c686d43` found two more reveal
defects, fixed in `e180cd6` (below the table). Each fix has a test that fails without
it:

| Finding | Fix |
|---|---|
| A form inside the duration window limit could raise from `planned_segments` inside a Qt slot: the runner's grid ends up to one step past the duration. | `execution_payload` checks the limit on the runner's grid end; the plan check runs inside the preview's error handling. |
| The pre-run lock left `Önceki taslağa dön`, `load_archived` and `restore_previous_draft` open, so the job could run a form the page no longer showed. | Locked and refused while the check runs. |
| A marked arc field could be hidden by the arc mode. | It stays visible, with its label, while it is marked. |
| A plan in which no window can become an arc looked valid. | Invalid in the preview (Plan check above). |
| Text that UTF-8 cannot write (a lone surrogate) passed the preview, and the job folder was made before `job.json` was written. | `submission_text` refuses it and names the field; `job.json` is encoded before the folder is made. |
| The reveal scrolled only the form column. The second review found that it ran before an opened step had geometry, that `QScrollArea.ensureWidgetVisible` keeps only a spin box's text cursor in view, and that scrolling the page hid the action row. | The posted layout requests run first; the whole field is scrolled into the form column; the page scrolls no further than the action row (but see the third review). |
| Three cross-field errors reachable from the form named no field (480 of 1152 choice combinations). | Mapped to their fields; a test covers all 144 combinations of the choices that decide validity. |
| Untested: the probe's manifest check, and the grid end in the window count. | The two kernel-backed probe tests above; a closed-form plan that fits only on the runner's grid. |
| The plan row stated the arc rule as sufficient; the runner can still drop a window after measurement generation. | Stated as necessary conditions; tested. |
| The kernel test's hard links outlived the test, and pytest's cleanup can clear the read-only attribute through a link. | Only writable kernels are linked, and every link is removed at the end. |
| Rule and text findings: `inspect_environment` (CC 17) and `execution_payload` (60 lines, CC about 35), two dead QSS selectors, missing type hints, inline m→km and h→s conversions, the action row last in keyboard order, false docstring and record claims (one serializer, timing, "elides"). | Typed helpers (every touched function ≤ 50 lines, CC ≤ 10); `execution_payload` gives the same message or payload as before for 60 085 generated forms (the third review found one difference: an integer duration above 2^53 days, which the form cannot produce, now converts through a float); selectors removed; `lunar_od.units` (`m_to_km`, `h_to_s`, `days_to_h`, `days_to_s`); tab order; texts corrected. |

Third review (`c686d43`): a field near the end of the form (for example *Başlangıç* with
*Karekök formal* and BLS-LM) stayed hidden in windows of 1024 × 700 and smaller, because the
form column could not scroll further and the page stopped at the action row; and a page the
user had scrolled past the action row did not come back. Fix: the page first returns to the
action row, then scrolls down at most to it, and the form column scrolls the rest; only when
the form column is at its end does the page scroll past the action row. The layout requests
now run in 8 passes: a request climbs one nesting level per pass, and the draft restore
needed 4 (probes with 1, 2, 3, 4, 5 and 8 passes over 5 window sizes, collapsed steps and a
scrolled page). Probes: the marked field shows whole in every probed case; the action row
stays in view except for the last fields of the form in short windows. Tests: three window
sizes × three fields, and the draft restore from a scrolled page at two sizes; on `c686d43`
four of them fail, with one pass one fails.

## Deviations from the brief

- **No geometry preview yet.** §9.1 puts a 3D orbit, a contact Gantt for the selected
  window and a measurement count per type and station in the right column. All three
  need the initial state propagated with SPICE (seconds, so a worker), and the initial
  state becomes editable only in D5b. D5 shows the planned windows and the most samples
  in one window instead. The visible-sample count is known only after the run's
  visibility step.
- **Kuvvet modeli is read-only.** The desktop form has no force-model fields, so every
  desktop run uses the default of the scenario config: Moon point mass, Earth and Sun
  third body; no lunar J2, Earth J2, lunar harmonics or SRP. The step shows these terms
  and the fingerprint. Editable force terms need new form fields; they are not in D5.
- **`Yörünge tasarımı → Senaryoya gönder`** is D5b (owner decision above). The
  initial-state row says "Yörünge tasarımından aktarım henüz yok."

## Breaking changes (desktop)

- The JSON preview shows the submission document (`schema`, `config`, `options`,
  `form`), not the form alone; `Kopyala` copies that document. `Kaydet…` still saves the
  form, and `Aç…` still reads a form: it refuses a submission document and names its
  unsupported fields.
- Each desktop job folder has a new file, `submission.json`.
- The desktop refuses three kinds of form before the run that the runner refused only
  later: a planned-window count over 250 000 on the runner's grid end (before, on the
  duration only), a prescribed plan in which no window can become an arc, and text that
  UTF-8 cannot write.

## Captures

1440 × 900, motion off; the environment check had finished before each capture.

![Senaryo with a valid form, dark](../../../images/records/desktop-d5-scenario-workspace.png)
![Senaryo with an arc longer than its stride, light](../../../images/records/desktop-d5-scenario-invalid-workspace-light.png)
![Senaryo with no SPICE kernels, dark](../../../images/records/desktop-d5-scenario-spice-workspace.png)

The other palettes:
[valid, light](../../../images/records/desktop-d5-scenario-workspace-light.png),
[invalid, dark](../../../images/records/desktop-d5-scenario-invalid-workspace.png),
[no kernels, light](../../../images/records/desktop-d5-scenario-spice-workspace-light.png).

## Tests

- `tests/test_scenario_preview.py` (L7, `qt`; 48 tests: 17 functions, a 23-case table, 9 reveal cases and 2 draft-restore cases):
  - The preview text equals the bytes of `submission.json` from `prepare_desktop_job`,
    for a description with Turkish letters and the five changed characters. Its config,
    options and form equal those of `job.json` (config without the run folder). Without
    the escape step the test fails.
  - An invalid arc length and an invalid name block the button, name the field, mark it
    and open its step; a valid value clears the mark.
  - 23 cases: each validation message names the widget that holds its value; the two
    cases about fields that are not on the form name none. All 144 combinations of the
    choices that decide validity give a valid preview or name a field.
  - The window limit refuses the job, not only the preview.
  - Planned windows against two closed-form cases: 1 d of 600 s samples, 2 h arcs every
    6 h, so 4 windows of 13 samples; 1 d of 700 s samples, 1 h arcs every 1.1 h, so 22
    windows of at most 6 samples (21 on a grid that stops at the duration). The test
    reads the grid expression from the byte-preserved runner.
  - A marked arc field stays visible in the mode that hides it; the keyboard order
    follows the screen geometry; a job that cannot be written leaves no folder.
  - Reveal: at 1280 × 860, 1024 × 700 and 760 × 420, an archived run opened from
    *Sonuçlar* with an invalid arc stride, duration or start mode shows the marked field
    whole; for the first two the start button and its hint stay in view. Restoring an
    invalid draft with the page scrolled to its end brings back the field and the action
    row (1024 × 700, 760 × 420). The offscreen platform has no fonts, so the tests judge
    vertical geometry only.
  - The fingerprint is a SHA-256 value and depends on the force model only.
  - Collapsed-step summaries; only SPICE errors open the settings panel, with their
    number; the form, `Aç…`, `Önceki taslağa dön`, the archive load and the draft
    restore are locked while the pre-run check runs.
  - `qt spice`: a real desktop job (0.5 d, BLS-LM, one arc) writes the previewed bytes
    and a force-model manifest whose `truth.fingerprint` equals the preview's and whose
    enabled terms are the three shown.
- `tests/test_environment_readiness.py`: the three probe tests above.
- `tests/test_units.py` (L0): the conversions against NIST SP 811 (2008), Table 5 (kilo)
  and Table 6 (1 h = 3600 s, 1 d = 24 h = 86 400 s).
- Three tests follow the new page; no check is weaker: `test_workspace_appearance.py`
  reads the estimator label from the preview panel, and `test_run_workspace_resume.py`
  reads the seed under `form`. Its round-trip test used a 0.0012 d run with a 0.123 h
  arc; that form makes no arc, so the runner stops with "ölçüm yayı oluşmadı" and the
  plan check now rejects it. The test now uses 0.0123 d (1067 s), still below the
  duration spin minimum of 0.1 d, so it still checks a value outside the spin limits.

## Not done

- D5b: initial-state and epoch fields (re-freeze of `scenario_config.py` and
  `run_scenario_config.py`), `Yörünge tasarımı → Senaryoya gönder`, and the geometry
  preview (3D orbit, contact Gantt, measurement counts).
- Editable force-model fields.
- `Aç…` does not open the `submission.json` of a run.
- The cross-field messages of the scenario config are in English; the field name before
  them is Turkish.
