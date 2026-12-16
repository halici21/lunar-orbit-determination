# Çözüm trust panel (D3)

- Date: 2026-12-12
- Request: the owner said "D3'e başla" (2026-12-12); scope from
  [desktop-design-brief.md](../../desktop-design-brief.md) §9.3 and §10.
- Base: `ui/motion-soft` (M1), stacked on T1, D2, D1 and the brief
- Receipt: [desktop-trust-panel-d3-receipt_2026-12-12.json](desktop-trust-panel-d3-receipt_2026-12-12.json)
- Done when (brief §10): the tutorial record and one LRO record render every tab or an
  explicit "kayıt yok".

## What changed

| Area | Change |
|---|---|
| Header | `TrustHeader` above the tabs: the hero value is the 3σ position uncertainty (RSS of the recorded x, y, z variances, m). Four tiles: Artık RMS (or Artık/σ RMS when σ is recorded), Yakınsama, Ortalama NIS, and Gerçeğe/Referansa göre konum hatası. A quantity the record does not hold shows "–" and "– Kayıt yok". |
| Tabs | Genel görünüm, **Hata ve kovaryans** (the former Grafikler), **Artıklar**, **Tutarlılık**, **Yakınsama**, Yörünge, Kayıtlar, **Ürünler**. Each new tab shows its content, or an empty state that names the file which would fill it. The time and filter tools show only on the record tabs. |
| Provenance | `ProvenanceStrip` under the page: run, producer, commit with tree state, seed, source and evidence-file count; the tooltip lists every file with its SHA-256 prefix. |
| Evidence files | `services/trust_records.py` reads two optional files beside a run: `<run>_convergence.csv` (iteration, cost, rms_m, lam, pos_step_m) and `<run>_pass_residuals.csv` (pass_id, station_id, measurement, n, mean, rms, unit, optional sigma). A malformed file is an error, not an empty view. |
| LRO record | `tools/export_lro_console_record.py` copies the F2p three-day LRO fit (2009-260…262, run S1, BLS-LM on PDS two-way range and Doppler) into `docs/media/desktop/data/lro_f2p_s1/`. It computes nothing. |

## Captures

Tutorial record on Tutarlılık, and LRO record on Artıklar (1440 × 900, motion off):

![Trust panel, tutorial, dark](../../../images/records/desktop-d3-trust-tutorial-workspace.png)
![Trust panel, LRO, light](../../../images/records/desktop-d3-trust-lro-workspace-light.png)

The light tutorial and dark LRO captures are
[desktop-d3-trust-tutorial-workspace-light.png](../../../images/records/desktop-d3-trust-tutorial-workspace-light.png) and
[desktop-d3-trust-lro-workspace.png](../../../images/records/desktop-d3-trust-lro-workspace.png).

## What each record shows

| | Tutorial (SR-UKF, synthetic) | LRO F2p S1 (BLS-LM, real data) |
|---|---|---|
| 3σ position (hero) | kayıt yok: UKF updates carry no covariance | kayıt yok: the study saved no state covariance |
| Artıklar | kayıt yok | 16 passes, range, N = 6989; RMS 1.0304 m |
| Tutarlılık | ortalama NIS 3.031, 95 % χ² interval 2.584–3.446, N = 124, m = 3 → ✓ Geçti | kayıt yok: an arc solution has no per-update NIS |
| Yakınsama | 124 updates (sequential filter) | 14 iterations, stop STATIONARY → ✓ Geçti |
| Position error | 25.2 m against truth (last update) | 38.8 m against the LOLA reconstructed orbit at the epoch |
| Yörünge | drawn from the truth states | kayıt yok: no state history in the study |

The pass-weighted RMS of the LRO per-pass residuals equals the study's own post-fit RMS
(1.0303703 m) to 1e-12 relative. The test uses this as an independent check of the
export and of the tile.

## Rules the panel follows

- The desktop does not recompute a gate. The only statistic it computes is the average NIS
  against its two-sided χ² interval, through `lunar_od.diagnostics.analyze_average_consistency`
  (`barshalom2001estimation` §5.4). The NIS dimension comes from the recorded
  NIS / normalized NIS ratio. If the ratio differs between rows, the tile says "kayıt yok".
- The Yakınsama status is copied from the recorded stop reason. Converged or STATIONARY
  gives ✓ Geçti. MaxIter or DampingLimit gives ! Uyarı. Any other reason gives – Kayıt yok.
- Artık/σ has no verdict, because the record holds no test for it.
- The NIS plot marks rejected updates with ✕, a different shape and not only a different
  colour (brief §8.6). The band is the interval for the mean, and the text says so.

## Tests

| Contract | Test |
|---|---|
| Tutorial and LRO readings, LRO numbers against the study, weighted RMS = post-fit RMS | `test_trust_panel.py` |
| Stop-reason mapping, 3σ RSS, residual/σ RMS, NIS refusal cases, malformed and missing evidence files, exporter byte-identity | `test_trust_panel.py` |
| Tab order; both records render every tab or its empty state; tools only on record tabs; product buttons follow the console's state | `test_trust_console.py` |

## Breaking changes

- The Çözüm tab "Grafikler" is now "Hata ve kovaryans". New tabs sit between it and
  Yörünge, and Kayıtlar moved after Yörünge. Index 1 is still the chart page.
- `services.run_details.inspect_run` returns `trust_records` in its dictionary.
- A saved workspace session stores the Çözüm tab by index. A session saved before D3
  reopens on another tab. `tests/test_workspace_appearance.py` now selects the record
  table and the chart page by widget, not by index.

## Known limits

- Both records leave the hero empty. A record with a recorded covariance shows it: an
  arc-solution run with `cov_*` columns.
- The LRO record has no epoch as a time value, because the study did not record one. The
  context bar shows "Epok: kayıt yok".
- The LRO record has no completion record, so the summary line says "Tamamlanma kaydı yok".
  This is correct for an imported study result.
- Residual histograms with N(0,1) and RIC σ envelopes need per-measurement residuals and a
  covariance history. No current record holds these.
