# Test evidence in the desktop archive

- Date: 2026-12-12
- Request: the owner asked (2026-12-12) that the results of the general test runs are put
  in the archive, that tiers not run for a few days are flagged and can be run again, and
  that runs with very few arcs are tested.
- Base: `ui/d2-navigation-shell` (D2, PR #184), stacked on D1 (PR #182) and the brief (PR #180)
- Receipt: [desktop-test-evidence-receipt_2026-12-12.json](desktop-test-evidence-receipt_2026-12-12.json)

## What changed

| Area | Change |
|---|---|
| Tier record | `tools/run_tier.py` passes the tier name in `LUNAR_OD_TEST_TIER`; `tests/conftest.py` writes it and the per-level test counts into the session record (`results/test_runs/*.json`, schema `lunar-od-test-run-v1`, unchanged otherwise). |
| Desktop tier | `tools/run_tier.py desktop`: the kernel-free offscreen Qt tests (`qt and not slow and not spice and not campaign`). Listed in `docs/assurance/test-levels.md`. |
| Evidence | `desktop_app/services/test_evidence.py`: for the commit, desktop, pr and nightly tiers, the latest local record and its verdict. ✓ Geçti only for exit status 0 with no failed test, on the current commit, without uncommitted changes, within 3 days. Older than 3 days, another commit, uncommitted changes, or an unreadable time or commit → ↺ Eski with the reasons. A failure stays ✕ Kaldı however old. No record → – Kayıt yok, never a pass. |
| Archive | Arşiv › Test koşuları shows one row per tier (`widgets/tier_evidence_strip.py`) with the pill, age, counts and commit; "Çalıştır" runs `tools/run_tier.py <tier>` on the Koşu page (non-blocking `QProcess`), and the tab re-reads the records on every visit. The table's Kapsam column names the tier. |
| Koşu | A script run without a scenario job now ends with "Tamamlandı (çıkış kodu 0)" instead of pointing to Çözüm. |

## Captures

![Arşiv › Test koşuları, dark palette](../../../images/records/desktop-test-evidence-workspace.png)

![Arşiv › Test koşuları, light palette](../../../images/records/desktop-test-evidence-workspace-light.png)

## Few arcs

`tests/test_few_arc_records.py` writes one- and two-arc arc-solution records through the
production writer (`write_console_bundle`) for BLS-LM, SRIF and SR-UKF and checks that:

- the loader keeps every arc and the summary reports `N=1` or `N=2`;
- the Çözüm page shows a single-arc record (one table row, arc filter "Tümü", "1");
- a comparison of two one-arc runs pairs the arc, states "Eşleşen N=1; küçük örneklem",
  and every statistic of one value equals that value; runs with 1 and 2 arcs pair only
  the common arc;
- a run with no arc is refused by the writer and nothing is written.

No defect was found in these paths.

## Behaviour the tests protect

| Contract | Test |
|---|---|
| Fresh pass, three-day limit (72 h passes, 72.1 h is stale), other commit, uncommitted changes, unreadable time or commit, failure dominance, latest run wins, CI and untagged records ignored | `test_test_evidence.py` (L7, no Qt) |
| Strip shows ✓ / ↺ / ✕ / – per tier with age and counts; Çalıştır starts the tier on Koşu, is refused while another job runs, and comes back when the run ends | `test_desktop_test_archive.py` |
| Desktop tier is kernel-free and uses registered markers | `test_levels.py` |
| One- and two-arc records | `test_few_arc_records.py` |

## Known limits

- Records live in the worktree's `results/test_runs/` (gitignored). The archive of one
  checkout does not list runs made in another checkout.
- The pr and nightly tiers need SPICE kernels; without them their run fails and the
  archive shows ✕ Kaldı.
