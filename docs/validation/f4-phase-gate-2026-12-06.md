# F4 faz kapısı — sonuçlar (2026-12-06)

Ön-kayıt: [`f4_phase_gate_predeclaration.json`](../../studies/phase17/configs/f4_phase_gate_predeclaration.json)
(taslak `fcaed34`, sahip onayı `fbcb1dd`). Konu: `origin/main` `0d6d223` (WP4.1–WP4.8 birleşik).
Kapı betiği: `studies/phase17/scripts/f4_phase_gate.py` (`94c8751`). Değerler:
[`studies/phase17/results/f4_phase_gate_values.json`](../../studies/phase17/results/f4_phase_gate_values.json).
Yalnız sentetik Level-0 veri kullanıldı; LRO verisi okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen |
|---|---|---|
| G1 eşli benchmark | **PASS** | başarı 1.00 (6 grup); SRIF sonlanma 1.00 / 1.00; medyan konum değişimi en çok +%0.0044 (sınır %1) |
| G2 SR-UKF istisna | **PASS** | 264 koşu: 0 yakalanmamış istisna, 0 sonlu olmayan durum/kovaryans, 0 EST-10 geri dönüş uyarısı |
| G3 MC100 tutarlılık | **PASS** | BLS ANEES 5.296, UKF ANEES 5.756, ANIS 0.9942; üçü de %99 aralığında |
| G4 X-14 | **PASS** | WP4.3/4.3b testleri geçti; tek `SINGULAR_CONDITION_LIMIT = 1e15`, sütun-dengelenmiş koşul sayısı |
| G5 regresyon | **PASS** | hedefli: 171 test, 0 başarısız, 0 hata, 2 xfail; tam: 3499 test, 3455 geçti, 0 başarısız, 0 hata, 32 xfail, 12 atlandı |
| G6 izlenebilirlik | **PARTIAL** | REQ-EST 10 satırın 5'i `passed`; 5'i `partial` (aşağıda adlarıyla) |

**Faz kapısı hükmü: PARTIAL.** Ön-kayıtlı kural: G1–G5 PASS ve G6'da açık REQ satırı varsa PARTIAL.

## Bulgu (kapı sonucu değil): varsayılan α = 1e-3 ile SR-UKF aşırı güvenli

G3b, G3'ün aynı 100 denemesini SR-UKF'nin varsayılan `UnscentedTransformConfig()` ayarıyla (α = 1e-3) koşar.
Ön-kayıtta G3b yalnız raporlanır; istisnaları G2'ye girer (0 istisna).

| UKF ayarı | ANEES | %99 aralığı [5.145, 6.930] | ANIS |
|---|---|---|---|
| α = 0.35 (G3, WP4.7b ayarı) | 5.756 | içinde | 0.9942 |
| α = 1e-3 (varsayılan, G3b) | **7.957** | **dışında** (üst sınırın %15 üstü) | 1.0006 |

Aynı veride, aynı başlangıç hatasında ve aynı Q'da yalnız α değişir. ANIS iki ayarda da tutarlıdır; NEES
ise varsayılan ayarda yükselir. Varsayılan ayarın son kovaryansı gerçek hatadan küçüktür (filtre aşırı
güvenli). Bu bulgu WP4.4 devir notundaki gözlemle uyumludur: α = 1e-3'te güçlü bir açı güncellemesi,
α = 0.35'e göre kovaryans hassasiyetinde ~3 basamak kaybeder (PR #131). Nedeni bu kapıda incelenmedi
(BİLİNMİYOR). Hiçbir varsayılan değiştirilmedi. Varsayılan α kararı sahiptedir.

## G1 — Eşli benchmark (`examples/configs/benchmark.json`, 32 tohum × 2 gürültü)

Koşu: `examples/benchmark_estimators.py --output outputs/f4_gate/benchmark`, 6 dk 23 s (ölçülen; CPU
başka işlerle paylaşıldı). Referans: `docs/figures/benchmark/summary.json` (`47ba179`, kaynak `4d8819a`).

| Grup | başarı | sonlanma | medyan konum hatası (referans → şimdi) | NEES ort. |
|---|---|---|---|---|
| gürültü 1 / BLS-LM | 1.00 | 1.00 | 52.279 → 52.280 m (+%0.0002) | 4.990 → 4.990 |
| gürültü 1 / SRIF | 1.00 | 1.00 | 52.280 → 52.280 m (%0.0000) | 4.990 → 4.990 |
| gürültü 1 / SR-UKF | 1.00 | 1.00 | 52.277 → 52.277 m | 4.990 → 4.990 |
| gürültü 3 / BLS-LM | 1.00 | 1.00 | 96.922 → 96.926 m (+%0.0044) | 5.175 → 5.175 |
| gürültü 3 / SRIF | 1.00 | 1.00 | 96.922 → 96.922 m (%0.0000) | 5.175 → 5.175 |
| gürültü 3 / SR-UKF | 1.00 | 1.00 | 96.924 → 96.924 m | 5.176 → 5.176 |

BLS-LM'nin küçük değişimi WP4.2-R'nin beklenen etkisidir (her iterasyon çağıranın toleransında).

## G2 — SR-UKF'de yakalanmamış istisna (WP4.4)

G1'de 64, G3/G3b'de 200 SR-UKF koşusu: 0 istisna, 0 sonlu olmayan son durum ya da kovaryans. MC'de
EST-10 downdate geri dönüş uyarısı 0 (benchmark bu uyarıyı saymaz). Tüm UKF güncellemeleri kabul edildi.

## G3 — MC100 tutarlılık (WP4.7 AC-1)

Kurulum `tests/test_mc_consistency_wp4_7b.py` ile aynıdır: 3601 s konum yayı, P0 = diag(200 m, 0.2 m/s)²,
rtol 1e-12 / atol 1e-13, UKF α = 0.35. Taban tohum 20261206, 100 deneme, deneme başına
`SeedSequence([20261206, deneme]).spawn(2)`. Koşu süresi 926 s (G3 + G3b birlikte, ölçülen).

| İstatistik | değer | %99 (geçerli) | tam %95 (rapor) | plan metni [5.37, 6.69] (rapor) |
|---|---|---|---|---|
| BLS ANEES (6 sd/deneme) | 5.296 | [5.145, 6.930] içinde | [5.340, 6.698] **dışında** | dışında |
| UKF ANEES (6 sd/deneme) | 5.756 | içinde | içinde | içinde |
| ANIS (bileşen başına) | 0.9942 | [0.9845, 1.0156] içinde | [0.9882, 1.0119] içinde | — |

BLS durumları: 90 J-Stab, 10 Converged (hepsi kabul). BLS ANEES'in tam %95 alt sınırının biraz altında
kalması 2026-11-02 koşusuyla (5.168) aynı yöndedir. İki bağımsız koşuda da BLS ANEES 6'nın altındadır.
Bu durum BLS posteriorunun hafif kötümser olduğunu gösterebilir; bu kapı nedeni sınamaz (BİLİNMİYOR).

## G4 — X-14 (WP4.3)

- `tests/test_covariance_conditioning_wp4_3.py` (5 test) ve `tests/test_observability_scaling_wp4_3b.py`
  (3 test) G5 hedefli koşusunda geçti.
- Kaynak: `src/lunar_od/estimators.py:1947` `SINGULAR_CONDITION_LIMIT = 1e15`; SRIF yolları
  (`:264`, `:534`, `:3858`) ve BLS-LM adımları (`_lm_step` `:2004`, `_lm_step_square_root` `:2073`)
  bu tek sabiti ve sütun-dengelenmiş koşul sayısını (`_equilibrated_condition`, `:1950`) kullanır;
  `dmc_batch.py` aynı yardımcıları çağırır.
- `docs/assurance/assumptions-and-limits.md` madde 2 X-14'ü hâlâ açık fark olarak sayıyordu; bu PR'da düzeltildi.

## G5 — Regresyon

Hedefli (WP4 test dosyaları + `test_srif_acceptance_wp4_1.py` + `test_assessment_evidence.py` +
`test_wp4_2r_bls_loosened_exhaustion.py`): 171 test, 0 başarısız, 0 hata, 2 xfail, 6 dk 37 s.
İki xfail `test_est01_six_and_augmented_paths_agree_at_estimator_tolerance` parametreleridir (EST-01,
belgelenmiş özellik; REQ-EST-001 satırında).

Tam regresyon (`tools/run_tier.py nightly`, kernel'lı, yavaş testler açık): 3499 test; 3455 geçti,
0 başarısız, 0 hata, 32 xfail, 12 atlandı. pytest süresi 11 687 s (195 dk duvar saati; CPU paylaşımlı,
ön-kayıttaki ~11 dk tahmini ölçülmemiş bir değerdi). 32 xfail'in tamamı önceden kayıtlı FAIL'lerdir:
EST-01 (2), harici kâhin O-L/O-M3 (3), WP3.2 Dünya gölgesi (7), ay yansıması (3), SRP ışık zamanı (3),
WP3.3 integratör K_G1 (14). Bu kapı yeni xfail eklemedi. 12 atlama isteğe bağlı kaynak yokluğudur:
Orekit sarmalayıcısı (4), gerçek GRGM660PRIM dosyası (7), gerçek Phase 13G deposu (1).
JUnit XML: `outputs/f4_gate/full.xml` (git dışı).

## G6 — REQ-EST izlenebilirliği

| REQ | WP | Durum | Kapıdaki işlenişi |
|---|---|---|---|
| REQ-EST-001 | 4.1 | passed | G1 (SRIF sonlanma 1.00) |
| REQ-EST-002 | 4.2 | **partial** | belgelenmiş sınır: iki yönlü BLS-LM sabit sönümleme; SRIF ilk iterasyonlarda rtol 1e-8'e gevşer (varsayım 3, taranmadı) |
| REQ-EST-003 | 4.3 | passed | G4 |
| REQ-EST-004 | 4.4 | passed | G2 |
| REQ-EST-005 | 0.2 | passed | — |
| REQ-EST-006 | 1.9 | passed | — |
| REQ-EST-007 | 4.6 | **partial** | belgelenmiş sınır: filtre/rapor bağlantısı, uyarlamalı R, iteratif ayıklama açık |
| REQ-EST-008 | 4.5 | **partial** | belgelenmiş sınır: SRIF, iki yönlü BLS-LM, SR-UKF beyazlatması ve consider raporu açık |
| REQ-EST-009 | 4.7 / 4.9 | **partial** | AC-1 = G3 (PASS). AC-2 kapsam dışı; sahip kararıyla yeni iş paketi **WP4.9** (vv-program F4 tablosu) |
| REQ-EST-010 | 4.8 | **partial** | belgelenmiş sınır: sayılan Doppler / iki yönlü batch DMC, SR-UKF ışık zamanlı DMC açık |

Planda adı geçen testler ve karşılıkları (ad araması; plan adı repoda yoksa kapsayan test verilir):

| Plan adı | Repoda |
|---|---|
| `test_srif_zero_step_cost_identity` | yok; kapsayan: `test_srif_acceptance_wp4_1.py::test_srif_solution_is_a_fixed_point`, `::test_backtrack_halves_along_the_step_and_reports_exhaustion` |
| `test_srif_converges_to_map_with_tight_prior` | yok; kapsayan: `::test_two_way_srif_with_tight_state_prior_is_map_stationary` |
| `test_convergence_exit_at_requested_tolerance` | yok; kapsayan: `test_convergence_certification_wp4_2.py::test_convergence_is_declared_on_a_caller_tolerance_linearisation` |
| `test_heavy_damping_not_labelled_converged` | yok; kapsayan: `::test_uncertified_point_is_never_labelled_converged` |
| `test_station_angles_covariance_vs_qr_reference` | yok; kapsayan: `test_covariance_conditioning_wp4_3.py::test_bias_augmented_covariance_matches_equilibrated_reference` |
| `test_bias_classification_unit_invariant` | yok; kapsayan: `test_observability_scaling_wp4_3b.py::test_bias_decision_is_invariant_to_units` |
| WP4.4'ün dört testi | adıyla var (`test_ukf_robustness_wp4_4.py`) |
| `test_ar1_inter_pass_correlation_near_zero` | yok; kapsayan: `test_correlated_noise_wp4_5.py::test_ar1_inter_pass_and_inter_station_correlation_near_zero` |
| `test_whitened_residuals_white` | yok; kapsayan: `::test_whitened_residuals_are_white` |
| `test_anees_bounds_match_chi2` | yok; kapsayan: `test_consistency_diagnostics_wp4_6.py::test_anees_interval_matches_bar_shalom_example`, `::test_interval_matches_wilson_hilferty` |
| `test_ukf_bls_mc100_nees_nis_chi2_bounds` | yok; kapsayan: `test_mc_consistency_wp4_7b.py::test_bls_and_ukf_are_chi_square_consistent_over_100_trials` |
| `test_truth_100x100_filter_20x20_consider_nees` | **eksik** (WP4.9) |
| `test_dmc_rtn_vs_inertial_equivalence` | yok; kapsayan: `test_dmc_rtn_wp4_8b.py::test_rtn_and_inertial_differ_only_through_the_rotation` |

## Süreç kaydı

- `fcaed34` (00:37): ön-kayıt taslağı, hiçbir hesap yapılmadan.
- Sahip, kapı tanımını bu kapı oturumunda doğrudan onayladı: "Onaylıyorum, G3 için A, AC-2 kapsam dışı
  + ayrı WP". Onay `fbcb1dd` (00:42) ile ön-kayda yazıldı.
- Hesaplar onaydan sonra başladı: benchmark günlüğü 01:01, MC kaydı 01:17, değerler `1bdd3d2` (01:18).
- Ana oturum aynı onayı ("1 kabul, 2a, 3a") daha sonra iletti; içerik `fbcb1dd` ile aynıdır.
- Hesap anında çalışma ağacında yalnız `docs/assurance/assumptions-and-limits.md` ve
  `docs/assurance/vv-program.md` commit edilmemişti (`git_dirty = True`); `src/` ve betik `94c8751`
  ile aynıdır.
- Ölçüt, eşik ya da tohum sonuçtan sonra değişmedi. Kayıt: amendment-log 2026-12-06.

## Sonraki adımlar

1. Sahip kararı: varsayılan α = 1e-3 bulgusu (yukarıda). Bir α taraması ya da varsayılan değişikliği ayrı
   bir ön-kayıtlı iş olur.
2. WP4.9: consider kovaryans yolu ve AC-2 kampanyası.
3. Açık REQ-EST-002/-007/-008/-010 kalemleri.
