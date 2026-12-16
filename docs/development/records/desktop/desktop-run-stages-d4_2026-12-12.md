# Koşu stages and live arc chart (D4)

- Date: 2026-12-12
- Request: the owner said "Start D4" (2026-12-12); scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §9.2 and §10.
- Owner decision (2026-12-12): add an `arc_callback` hook to the frozen
  `src/lunar_od/scenarios.py` and re-freeze it (REQ-SW-007), so that the page shows
  each arc as it finishes.
- Base: `ui/d3-trust-panel` (D3), stacked on M1, T1, D2, D1 and the brief
- Receipt: [desktop-run-stages-d4-receipt_2026-12-12.json](desktop-run-stages-d4-receipt_2026-12-12.json)
- Done when (brief §10): stage events come from the worker; cancel and failure paths tested.

## What changed

| Area | Change |
|---|---|
| Event contract | `desktop_app/services/run_stages.py`: the job prints `LUNAR_OD_STAGE {json}` lines (schema `lunar-od-stage-v1`). Two kinds: `stage` (`kernels` → `measurements` → `solve` → `report`; solve and report carry the arc count) and `arc` (index, count, value, iterations, stop reason). `StageTracker` accepts only that order; a malformed or out-of-order event raises, and the page then stops tracking stages instead of guessing. |
| Job | `desktop_app/scenario_job.py` passes `stage_callback` and `arc_callback` to `run_configured_scenario` and prints each event. The tutorial and the test tiers print none, so their Koşu page keeps the plain log view. |
| Core hook (re-frozen) | `run_batch_arc_sequence(arc_callback=None)` calls `arc_callback(arc_index, arc_count, arc_result)` after each arc of the serial loop, before the formal handoff; it refuses `parallel=True`, where arcs finish out of order. `run_configured_scenario(stage_callback=None, arc_callback=None)` reports the four stages and hands the arc callback on. |
| Stage strip | `widgets/run_stages.StageProgress`: four steps with glyph and word (○ waiting, ● running, ✓ done, ✕ failed, ■ cancelled), "Yay çözümü i/N" and a thin arc bar. The indeterminate busy bar hides once the arcs are counted. |
| Arc chart | `widgets/run_stages.ArcChart`, one point per finished arc. BLS-LM and SRIF: final batch cost (dimensionless, accepted data plus explicit prior) on a log axis. SR-UKF: normalized mean NIS on a linear axis with a dashed line at its expected value 1 (Bar-Shalom et al. 2001, §5.4, `barshalom2001estimation`). A non-finite value travels as "no value" and draws no point. |
| Stop states | A failed or cancelled job shows an `ErrorPanel` above the chart: the stage it stopped in, the last stderr line as the reason, the next step and the files left in the job folder; the stderr tail is behind "Teknik ayrıntılar". A cancel shows "! Uyarı · İptal", not a failure. |
| Completed | "Sonucu aç" is "Çözümü aç"; every step shows ✓ once the report stage and a valid completion record arrive. |

## Deviation from the brief

§9.2 asks for "BLS cost per iteration, SR-UKF normalized NIS per update". The estimators
do not report iterations or updates while they run, and adding that would change
`estimators.py` and `filters.py` (also frozen). D4 therefore plots one point per
finished arc. Per-iteration progress is a separate decision for the owner.

## Captures

A real BLS-LM desktop job (one day, at most five arcs; it makes four) started by the
capture tool, captured after its third arc (1440 × 900, motion off):

![Koşu running, light](../../../images/records/desktop-d4-run-running-workspace-light.png)
![Koşu cancelled, dark](../../../images/records/desktop-d4-run-cancelled-workspace.png)

The dark running and light cancelled captures are
[desktop-d4-run-running-workspace.png](../../../images/records/desktop-d4-run-running-workspace.png) and
[desktop-d4-run-cancelled-workspace-light.png](../../../images/records/desktop-d4-run-cancelled-workspace-light.png).
The cancelled panel lists `effective_config.json` and `job.json`, the two files the
job had written when it was cancelled. The log line "Process crashed" after a cancel
comes from `ProcessWorker` reporting the kill (behaviour before D4, unchanged).

## Tests

- `tests/test_scenario_progress_callbacks.py` (L7): the arc callback sees every arc in
  order and a run with it is bit-identical to one without (estimated state, posterior
  covariance, final cost, stop reason; two arcs, formal handoff); `parallel=True` with a
  callback raises; the runner reports the four stages in order and hands the callback on.
- `tests/test_run_stages.py` (L7): event round trip, fail-closed parsing, tracker order,
  the page fed line by line (strip, bar, chart axis for cost and NIS, log text), and three
  runs of a real child process through the page's `ProcessWorker`: failure at the solve
  stage, cancel after one arc, and a new run that clears the old panel.
- A real kernel-backed job of each estimator kind printed six events each (BLS-LM and
  SR-UKF, two arcs, 5.8 s); see the receipt.

## Not done

- Per-iteration or per-update progress (see the deviation above).
- The stages and the chart are not saved with the run; after a restart the Koşu page is empty.
