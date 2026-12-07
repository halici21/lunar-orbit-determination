# F3 faz kapısı — sonuçlar (2026-12-07)

Ön-kayıt: [`f3_phase_gate_predeclaration.json`](../../studies/phase17/configs/f3_phase_gate_predeclaration.json)
(taslak `a2362db`, sahip onayı `f0cf7a0`). Konu: `origin/main` `f2fa7f4` (WP3.1–WP3.4 birleşik).
Kapı betiği: `studies/phase17/scripts/f3_phase_gate.py`. Değerler:
[`studies/phase17/results/f3_phase_gate_values.json`](../../studies/phase17/results/f3_phase_gate_values.json).
Kapı yeni kampanya koşmadı (sahip kararı D2). Kayıtlı WP3.x sonuçlarını yeniden puanladı ve testleri
yeniden koştu. LRO izleme ya da LOLA verisi okunmadı. Mühürlü hold-out günleri okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen |
|---|---|---|
| G1 tarama (WP3.1) | **PASS** (kabul) | 8 terimin 7'si tarandı; eşiği aşan her terim WP3.2'de ya da mevcut seçimli üretim terimi; eşik altı iki terim varsayımlarda sınırlı. Kehanet açığı: panel SRP taranmadı |
| G2 terim kehanetleri (WP3.2) | **açık** (kehanet) | S1 nitelikli; S2, S3, S4 NOT QUALIFIED; complex-step S3/S4'te yok; terim başına Orekit fikstürü dört terimde yok |
| G3 hata bütçesi satırı | **FAIL** (kabul) | `error_budget.csv` 278 satır; TIDE, LRP, EARTH_SHADOW, SRP_LIGHT_TIME için 0 satır |
| G4 entegratör (WP3.3) | **PASS** (kabul) + açık (kehanet) | (a) 16 geçerlilik girdisi, 8 profil, 192 INTEGRATOR satırı; (b) K_G1 kayıtla aynı (yalnız Radau geçer); (c) O_D 5/5 geçer, O_L D2-50/D2-100 kalır |
| G5 açıklanan pay (WP3.4) | **PASS** (kabul) + açık | 6 hipotez/bileşik koştu, her birinin S_E0 payı var; H8 güç hükmü var; H1 ve H4 kayıtlı nedenle NOT RUN |
| G6 regresyon | **PASS** | hedefli 520 test: 490 geçti, 30 xfail, 0 başarısız, 0 hata; reference 15: 12 geçti, 3 xfail; nightly 3401: 3352 geçti, 34 xfail, 15 atlandı, 0 başarısız, 0 hata |
| G7 izlenebilirlik | **açık** | REQ-DYN-007 `passed`; REQ-DYN-006 `partial`; AC-3 `partial`; REQ-DATA-003 `open`, kanıt boş |

**Faz kapısı hükmü: FAIL.** Ön-kayıtlı kural: bir kabul sütunu kalemi hesaplandığı gibi sağlanmaz ve
hesaptan önce yönlendirilmezse FAIL. G3 sağlanmadı. Sahip D1 için A seçeneğini seçti (yönlendirme yok).
FAIL nedeni yalnız G3'tür. G6 ve yeniden üretim denetimi (G4(b)) geçti. Değerler dosyası 35 açık kalem
listeler; bu kalemler G3 olmasaydı hükmü PARTIAL yapardı.

## G1 — WP3.1 tarama (|δθ/σ|, eşik 0.1)

Kaynak: P0 `wp3_1_materiality_survey.json` (ön-kayıtlı, `WP3_1_INCONCLUSIVE`), A2
`wp3_1_materiality_survey_a2.json` (keşifsel), S5 `wp3_2_s5_replication.json` (ön-kayıtlı tekrar).

| Terim | P0 | A2 | S5 | Sınıf / tekrar | Gittiği yer |
|---|---|---|---|---|---|
| Ay katı gelgiti (k2) | 230 | 230 | 762 | IMPLEMENT / REPLICATED | WP3.2 S1 |
| Albedo/IR (Knocke) | 1.50 | 165 | 181 | IMPLEMENT / REPLICATED | WP3.2 S2 |
| Dünya gölgesi | 12.2 | 200 | 290 | IMPLEMENT (tutulma yayları) / REPLICATED | WP3.2 S3 |
| SRP ışık zamanı yönü | 0.109 | 1.41 | 0.167 | IMPLEMENT / REPLICATED | WP3.2 S4 |
| Dünya J2 yönelimi | 0.019 | 0.108 | 0.079 | IMPLEMENT / MARGINAL_NOT_REPLICATED | mevcut seçimli üretim terimi |
| 1PN Schwarzschild | 0.011 | 0.029 | 0.013 | DOCUMENT_ONLY | varsayımlarda sınırlı |
| Venüs/Jüpiter | 0.0062 | 0.0062 | 0.040 | DOCUMENT_ONLY | varsayımlarda sınırlı |
| Panel/box-wing SRP (LRO) | — | — | — | taranmadı | WP3.4 H4'e ertelendi, koşmadı |

Kabul sağlanır: eşiği aşan her terimin bir yeri var. P0 ön-kayıtlı haliyle `WP3_1_INCONCLUSIVE`'dir.
Kapsamı keşifsel A2 belirledi ve ön-kayıtlı S5 tekrarladı. Panel SRP'nin değeri yoktur (kehanet açığı).

## G2 — WP3.2 terim kehanetleri

| Aşama | (a) genlik kapısı | (b) complex-step < 1e-9 | (c) Orekit < 1 mm/gün | (d) nitelik |
|---|---|---|---|---|
| S1 gelgit | T_G2 8.88e-14 ≤ 1e-12 PASS | 1.85e-15 | fikstür yok | QUALIFIED |
| S2 albedo/IR | L_G3 PASS (kapalı form 1e-10, uyarlamalı referans 3e-4) | 9.26e-15 | fikstür yok | NOT QUALIFIED (L_G6, 4 vakanın 3'ü) |
| S3 Dünya gölgesi | E_G3(a) FAIL: ön koşul 1.41e-8 > 1e-9 (doğruluk 2.97e-6 ≤ 2.5e-4) | yok (yalnız sonlu fark) | fikstür yok | NOT QUALIFIED (E_G3(a), E_G5(a), E_G6) |
| S4 SRP ışık zamanı | LT_G3(a) FAIL: kontrol oranı 20.7 < 100 (hata 2.30e-8 ≤ 1e-7) | yok (yalnız sonlu fark) | fikstür yok | NOT QUALIFIED (LT_G3(a), LT_G4(a), LT_G4(d)) |

Orekit araması WP5.1 `dynamics_cases` D1a, D1b, D2-50, D2-100 ve D3'ü taradı. Bu vakaların hiçbiri
WP3.2 terimlerini içermez. G2 kehanet sütunudur; açık kalemleri hükmü FAIL yapmaz.

## G3 — Hata bütçesi satırı

`docs/development/numerical-core/error_budget.csv` 278 satır içerir. TIDE, LRP, EARTH_SHADOW ve
SRP_LIGHT_TIME terimleri için satır sayısı 0'dır. Kabul sağlanmaz. Sahip kararı D1 = A: kapı satırları
hesaplandığı gibi değerlendirir. Bu PR hata bütçesine satır eklemez.

## G4 — WP3.3 entegratör

(a) Geçerlilik tablosu: 16 girdi (8 profil × T_LIB/T_THESIS) ve 192 INTEGRATOR bütçe satırı. Kabul
sağlanır. Profiller: P_ADAMS, P_BDF, P_D2, P_DOP853, P_LSODA, P_RADAU, P_RK23, P_RK45.

(b) K_G1 `test_two_body_10rev_closure` yeniden koşusu (yavaş testler açık): P_RADAU K_CIRC ve K_ECC
geçti, diğer 14 parametre strict xfail. Kayıtla birebir aynı. Yeniden üretim denetimi geçer.

(c) WP5.1 Orekit referansı (en büyük konum farkı, eşik 1 mm):

| Vaka | O_D | O_L |
|---|---|---|
| D1a | 1.96e-6 m | 2.97e-7 m |
| D1b | 1.28e-6 m | 4.11e-7 m |
| D2-50 | 1.66e-6 m | **6.38e-4 m** (FAIL) |
| D2-100 | 1.14e-5 m | **1.71e-3 m** (FAIL) |
| D3 | 1.15e-4 m | 9.59e-6 m |

O_L FAIL'leri WP5.1 raporunda kayıtlıdır: adım sınırı olmayan üretim `propagate_state`, yakınsamış
çözümden 0.64/1.71 mm uzaklaşır. WP3.3 yörünge durumu: O1 (gölgeli 100 km) CONCLUSIVE; O2 (güneşli
100 km) INCONCLUSIVE (R_G2, 16 sonda hatası); O3 (100×3000 km) INCONCLUSIVE (R_G1, 1 günde 1.55 mm
> 0.1 mm).

## G5 — WP3.4 açıklanan pay

Kaynak: `studies/phase17/results/wp3_4_lro_dynamic_hypotheses.json`. Hüküm `WP34_NOT_EXPLAINED`.
Altı WP3.4 kapısının altısı da PASS. Veri kapsamı: uydurma günleri 2009260–2009262, puanlama günü
2009263. Kapsam ön-kayıtla uyumludur.

| Hipotez | Koşu | S_E0 | Etiket |
|---|---|---|---|
| H2 GL1800F N=600 | A-H2 / B-H2 | +0.080 / −0.024 | MINOR / IMMATERIAL |
| H3 Ay gelgiti | A-H3 / B-H3 | −1.340 / −2.505 | ADVERSE / ADVERSE (LINEARISATION_LIMITED) |
| H5 serbest C_N/S_N | A-H5 / B-H5 | −0.894 / −0.107 | ADVERSE / ADVERSE (LINEARISATION_LIMITED) |
| H6 zaman etiketi sapması | B-H6 | −1.326 | ADVERSE |
| H7 LOLA'dan bağımsız sapma önselleri | B-H7 | −0.0003 | IMMATERIAL |
| H67 bileşik | B-H67 | −1.326 | ADVERSE |
| H8 F2s algılama gücü | — | — | F2S_POWER_INSUFFICIENT, A_det 200 m (dört kipte) |
| H1 GRGM900C | NOT RUN | — | katsayı dosyası diskte yok; indirme sahip onayı ister |
| H4 panel SRP | NOT RUN | — | `src/lunar_od` içinde panel/box-wing SRP modeli yok |

Kabul sağlanır: koşan her hipotezin payı, koşmayanın nedeni kayıtlı. H1 ve H4 açık kalemdir.

## G6 — Regresyon

Ortam: taze `.venv` (Python 3.13, `requirements/windows.txt`), seri koşu (pytest-xdist kurulu değil;
"en çok `-n 2`" kuralına uyar). Kernel'lar varsayılan çözücü zinciriyle bulundu. Gravity kökü
`outputs/gravity`: `tools/fetch_gravity.py` GL1800F ve GRGM1200A'yı yerel kopyalardan SHA-256 ile
doğrulayarak doldurdu. İndirme yapılmadı. Referans platform: bu PC.

| Koşu | Komut | Sonuç | Süre (ölçülen) |
|---|---|---|---|
| hedefli | `tests/test_wp3_*.py` + `tests/test_external_oracle.py`, `LUNAR_OD_RUN_SLOW_TESTS=1` | 520: 490 geçti, 30 xfail, 0 başarısız, 0 hata | 12:36–13:01 |
| reference | `tools/run_tier.py reference` | 15: 12 geçti, 3 xfail | 2 dk 54 s |
| nightly | `tools/run_tier.py nightly` | 3401: 3352 geçti, 34 xfail, 15 atlandı, 0 başarısız, 0 hata; 169 alt test geçti | 56 dk 40 s |

Nightly'deki 34 strict xfail ve kayıtları:

| xfail | Sayı | Kayıt |
|---|---|---|
| WP3.3 K_G1 `test_two_body_10rev_closure` | 14 | amendment-log 2026-11-26 WP3.3 (C_G1, R_G2, K_G1) |
| WP3.2 S3 Dünya gölgesi (E_G3(a), E_G5(a), E_G6 ×5) | 7 | amendment-log 2026-11-25 WP3.2 S3 (E_G3(a)), 2026-11-26 WP3.2 S3 (E_G6) |
| WP3.2 S2 L_G6 | 3 | amendment-log 2026-11-11 ve 2026-11-21 WP3.2 S2 (L_G6) |
| WP3.2 S4 (LT_G3(a), LT_G4(a), LT_G4(d)) | 3 | amendment-log 2026-11-27 WP3.2 S4 |
| `test_frame_spice_validation` sxform enterpolasyonu | 1 | amendment-log 2026-12-06 WP7.3 (T6, TST-03) |
| R4-P12 Richardson | 1 | amendment-log 2026-12-06 WP7.3 (T7) |
| WP5.1 O_L D2-50, D2-100 | 2 | **amendment satırı yok**; WP5.1 raporu ve AC-3 matris satırı |
| WP5.1 O_M3 barisentrik sayılan Doppler | 1 | **amendment satırı yok**; WP5.1 raporu ve AC-3 matris satırı |
| EST-01 altı/genişletilmiş yol (2 parametre) | 2 | **amendment satırı yok**; bağımsız değerlendirme EST-01 ve REQ-EST-001 matris satırı |

Bulgu (sürecin kaydı, ölçüt değişikliği değil): 5 strict xfail'in amendment-log satırı yoktur. Bu
xfail'ler F3 kapısından önce vardı ve F4 kapısında da aynı biçimde sayıldı. Kayıtları WP5.1 raporu,
bağımsız değerlendirme ve matris satırlarıdır. Ön-kayıtlı G6 geçme kuralı "0 başarısız, 0 hata;
strict xfail'ler amendment satırıyla listelenir" der. Kapı betiği yalnız ilk yarısını hesaplar. Ben
listeyi yukarıdaki tablo ile verdim ve eksik satırları açık kalem olarak yazdım. Bu yorum hükmü
değiştirmez: hüküm G3 nedeniyle zaten FAIL'dir. Eksik satırların eklenmesi sahip kararıdır.

15 atlama isteğe bağlı kaynak yokluğudur: Orekit sarmalayıcısı `orekit_jpype` (6), gerçek GRGM660PRIM
dosyası (7), GRAIL katsayı dosyası (`test_mm_truth_field.py`, 1), gerçek Phase 13G deposu (1). Kernel'lı L2+ testlerin hiçbiri atlanmadı. JUnit XML: `outputs/f3_gate/` (git dışı).

## G7 — İzlenebilirlik

| REQ / AC | WP | Durum | Kapıdaki işlenişi |
|---|---|---|---|
| REQ-DYN-006 | 3.3 | **partial** | G4; açık: Orekit noktası, 1–3 günden uzun sertifikalı referans |
| REQ-DYN-007 | 3.1, 3.2, 3.2 S5 | passed | G1, G2 |
| REQ-DATA-003 | 3.4 | **open**, kanıt boş | G5; bu PR WP3.4 kanıtını satıra ekler, durumu değiştirmez |
| AC-3 | 5.1 | **partial** | G4(c); O_L ve O_M3 strict xfail |

Planda adı geçen testler ve karşılıkları:

| Plan adı | Repoda |
|---|---|
| `test_<term>_vs_published_amplitude` | yok; kapsayan: S1 `test_closed_form_matches_iers_coefficients_through_the_production_harmonic_engine`, S2 `test_axis_cases_match_the_closed_form_and_the_1d_integral`, S3 `test_illumination_matches_the_spherical_cap_oracle`, S4 `test_force_law_matches_the_lorentz_transformed_radiation_force` |
| `test_two_body_10rev_closure` | adıyla var (`tests/test_wp3_3_integrator_certification.py`) |

## Süreç kaydı

- `a2362db` (12:08): ön-kayıt taslağı, hiçbir kapı hesabı yapılmadan.
- Ana oturum sahibin onayını iletti: "D1 A, approve scope". Onay `f0cf7a0` (12:10) ile hesaptan önce
  ön-kayda yazıldı.
- İlk hedefli koşu (12:12–12:35) `LUNAR_OD_RUN_SLOW_TESTS` ayarsız koştu: 484 geçti, 20 xfail,
  16 atlandı. K_G1'in 10 parametresi ve 6 yavaş Orekit vakası atlandı, bu yüzden G4(b) karşılaştırması
  eksik kaldı. Koşuyu `targeted_slow_off.*` adıyla sakladım ve yavaş testler açık olarak yeniden koştum
  (12:36–13:01). Bu bir koşu ayarıdır; ölçüt, eşik ya da test değişmedi. Kapı ikinci koşuyu kullanır.
- reference (13:01–13:04) ve nightly (13:04–14:01) koşuları onaydan sonra yapıldı.
- Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tolerans değişmedi. Hiçbir test silinmedi, hiçbir
  dondurulmuş özet güncellenmedi. Kayıt: amendment-log 2026-12-07.

## Sonraki adımlar

1. Hata bütçesi iş paketi (G3): S1–S4 terimleri için `error_budget.csv` satırları. Bu ayrı bir
   ön-kayıtlı iştir.
2. Sahip kararları: H1 için GRGM900C indirmesi; H4 için panel SRP modeli.
3. WP3.2 terimleri için terim başına Orekit fikstürleri (G2(c)).
4. S3 ve S4 için complex-step türev denetimi (G2(b)).
5. K_G1 FAIL'leri (7/8 profil) ve WP5.1 O_L bulgusu (adım sınırı olmayan üretim yayılımı).
6. Amendment satırı olmayan 5 strict xfail (O_L ×2, O_M3, EST-01 ×2) için kayıt kararı.
7. REQ-DATA-003 durum kararı (WP3.4 H7 koştu, IMMATERIAL).
