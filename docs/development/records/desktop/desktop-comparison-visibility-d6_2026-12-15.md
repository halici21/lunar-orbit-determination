# Alignment checklist and Görünürlük empty states (D6)

- Date: 2026-12-15
- Request: the owner said "D6'ya başla" (start D6). Scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §9.4 and §9.5.
- Base: `7b634e6` (D5b close-out, PR #203)
- Receipt: [desktop-comparison-visibility-d6-receipt_2026-12-15.json](desktop-comparison-visibility-d6-receipt_2026-12-15.json)
- No byte-preserved file changed. No run, record or estimator number changed.

## What changed

| Area | Change |
|---|---|
| Karşılaştır, header | A and B each show the trust-panel header of Çözüm (final 3σ, residual RMS, convergence, NIS, error versus truth) from their own records, side by side. `TrustHeader` takes `columns`; with two columns its long labels take a second line. |
| Karşılaştır, checklist | Six rows, each a `StatusPill` with its evidence: true trajectory, measurement model and schedule, visibility, noise seed, initial error, initial covariance. The line under the summary names the changed settings that no row judges (for example `max_iter`) and says when the code or package versions differ, or a run used uncommitted code. |
| Karşılaştır, variable | "Gürültü seed'i" (`measurement_seed`) is a new choice of "İncelenen değişken". The source-file rows, with their full paths, fold after a load ("Kaynak dosyalar"). |
| Kernels | `<run>_run_provenance.json` is now read beside a run, when it exists: kernels with SHA-256, Earth orientation profile, package versions. |
| Report | `lunar-od-recorded-comparison-v1` has a new key `alignment` with `rows` (`key`, `label`, `status`, `detail`, `rule`), `uncovered` and `remarks`. |
| Görünürlük | Both tabs start with a dimmed map, one sentence and the action that fills the tab. Temas planı draws the station map and fills the markers of the selected stations; Ay yüzey izi draws an empty lunar longitude/latitude grid with the near side shaded. D2 had already put both tools on one page. |

## Rules of the checklist

| Status | Rule |
|---|---|
| ✓ Geçti | Both runs recorded the evidence and it is equal. |
| ! Uyarı | The runs differ and the declared variable explains it: it differs between the runs, it belongs to this row, and no other recorded setting that can cause the difference has changed. |
| ✕ Kaldı | The runs differ and the declared variable does not explain it. |
| – Kayıt yok | One run did not record the evidence. A known difference wins over a missing record. |

| Row | Evidence |
|---|---|
| Gerçek yörünge | The recorded truth states at the common epochs, bitwise; also epoch, frame, time scale, origin and the role of the states. At least two common epochs. The causes it reads: initial orbit, epoch, tolerances, force settings, the truth force contract, kernels. |
| Ölçüm modeli ve takvimi | Measurement settings, the recorded observation epochs, the kernels and the Earth orientation. Measurement values are not recorded: they are equal only when truth, visibility, noise and code are equal too. |
| Görünürlük | Network, elevation mask, gap threshold, recorded station positions and contact windows |
| Gürültü seed'i | Noise on or off and the measurement seed; two noise-free runs pass without a seed |
| Başlangıç hatası | Start mode, cold-start seed and scale, and the position of each shared arc: the runner gives draw n to the n-th solved arc |
| Başlangıç kovaryansı | The recorded 1σ values of the initial covariance |

The checklist reads records. It computes no estimate, no verdict on a filter and no
ranking (§11 of the brief: the desktop never recomputes a gate verdict).

## Measured on real runs

Desktop jobs of 1 d (range rate, seed 42), 2026-12-15:

| Pair | Declared variable | Checklist |
|---|---|---|
| BLS-LM and SR-UKF | estimator | 5/6 equal: 145 equal truth states, 49 equal measurement epochs, 4 equal stations |
| SR-UKF at a 10° and at a 20° elevation mask | none | 2/6 equal, 3 undeclared: 49 and 32 measurement epochs, the mask, and arc 4, which starts from another draw |
| Sampling step 600 s and 300 s | sampling step | 3/6 equal, 2 are the variable (49 and 93 measurement epochs); the 145 common truth states are equal |
| Network `multi` and `single` | network | 2/6 equal, 2 are the variable; arc 4 starts from another draw, undeclared |
| Semi-major axis +2000 m and another `rtol` | `rtol` | the truth is an undeclared difference (230 km at most), not the variable |
| Earth orientation `PREDICT` and `MEASURED`, no noise | none | 4/6 equal, the measurement model is an undeclared difference |

In every pair the initial covariance is not recorded (see "Not done").

The tutorial pair (seeds 41000 and 41001) with the noise seed declared: 4/6 equal, the
noise seed is the variable, and the initial error is an undeclared difference, because
the tutorial draws the cold start from the same seed.

## Independent review

A single-agent review of the first version found five important and four minor defects.
The important ones had one effect: the checklist could show two runs as equal, or as
explained by the declared variable, when they were not. The reviewer confirmed the first
three with real desktop jobs; the table above has the same pairs after the fix.

| Finding | Fix |
|---|---|
| Important: another initial orbit was excused as the declared `rtol` or sampling step, and no line named it. | Each row reads the settings that can cause its difference; one undeclared cause removes the excuse. The sampling step no longer controls the truth row: the common truth states stay bitwise equal. |
| Important: "Başlangıç hatası" passed on the seed alone. The runner gives the cold-start draws by position, so after a dropped arc the later arcs start from another draw (317.0 m and 129.8 m for arc 4, measured). | The row compares the position of every shared arc. |
| Important: another Earth orientation kernel gave 5/6 and no remark; noise-free errors changed from 36.06 m to 37.17 m (arc 3, measured). | The kernels and the orientation profile of the run provenance belong to the measurement row. Without that record the row shows "Kayıt yok". |
| Important: another commit or code hash was not in the summary. | The line under the summary names it, and names a run with uncommitted code. |
| Important: "Ölçümler" passed while other rows proved that the measurements differ. | The row is now "Ölçüm modeli ve takvimi" and its rule says what it does not show. |
| A second schedule setting (`arc_mode`) could be excused in the visibility row. | The same cause rule. |
| A start mode that neither run recorded passed. | It is missing evidence, except for one sequential arc, which has one start. |
| One common truth epoch passed. | At least two. |
| A damaged optional evidence file stopped the whole comparison. | The file is not used and a note names it. |

The `desktop` tier found one more: in a machine font wider than the app's, the six cells
held the checklist wide, so it could not take its second row. The cells no longer set a
minimum width.

## Captures

1440 × 900, motion off.

![Karşılaştır, tutorial pair, dark](../../../images/records/desktop-d6-comparison-workspace.png)
![Temas planı before a computation, light](../../../images/records/desktop-d6-contact-empty-workspace-light.png)
![Ay yüzey izi before a computation, dark](../../../images/records/desktop-d6-track-empty-workspace.png)

The other palettes:
[Karşılaştır, light](../../../images/records/desktop-d6-comparison-workspace-light.png),
[Temas planı, dark](../../../images/records/desktop-d6-contact-empty-workspace.png),
[Ay yüzey izi, light](../../../images/records/desktop-d6-track-empty-workspace-light.png).
`python tools/capture_desktop_shell.py docs/images --view comparison` (or
`contact-empty`, `track-empty`) makes them again.

## Tests

- `tests/test_comparison_alignment.py`: each row with equal, different and missing
  evidence; every review finding; the tutorial pair; the report; the page and the
  two-row checklist.
- `tests/test_visibility_empty_states.py`: the dimmed map and its action in both tabs,
  the station selection, a failed first computation.
- `tests/test_recorded_run_workspace.py` reads the run caption from the new header.

The tier results are in the receipt.

## Not done

- Desktop jobs do not record their initial covariance, so that row always shows
  "Kayıt yok" for them. The record needs a new field in the run manifest.
- The kernel record is read beside the run; the result manifest has no hash of it. The
  recorded code hashes cover 8 files, so equal hashes do not prove equal code in a run
  with uncommitted changes. The page says when a run had them.
- The `initial_error_m_mps` field of the tutorial records is not what ran:
  `benchmark_estimators.run_trial` draws the initial error from its seed. The checklist
  does not read that field. The records are unchanged.
- While a Görünürlük tab is empty, its action is on the page twice: in the settings
  column and in the empty state. §9.5 asks for the second one; both start the same
  computation and have the same enabled state.
- At 1024 × 700 the Karşılaştır page scrolls sideways (minimum width 960 px, as before).
