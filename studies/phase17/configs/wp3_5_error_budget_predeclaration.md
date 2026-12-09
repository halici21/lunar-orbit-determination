# WP3.5 hata bütçesi satırları — ön-kayıt (sahip onaylı 2026-12-09)

Makine okunur kayıt: [`wp3_5_error_budget_predeclaration.json`](wp3_5_error_budget_predeclaration.json).
Konu: `origin/main` `7e778fc`. Hiçbir satır üretilmedi ve hiçbir yeni değer hesaplanmadı.

## Amaç

F3 faz kapısı (2026-12-07) G3'te FAIL verdi. `error_budget.csv` içinde dört WP3.2 terimi için satır yok:
TIDE, LRP, EARTH_SHADOW, SRP_LIGHT_TIME. Sahip kararı D1 = A: G3 hesaplandığı gibi FAIL kalır.
WP3.5 bu satırları ayrı iş paketi olarak ekler. Kayıtlı F3 hükmü değişmez.
WP3.5 G3 bulgusunu yalnız gelecek kapılar için kapatır.

## Önceden bilinenler

- Taslaktan önce WP3.1 A2, WP3.2 S1–S5 raporlarını ve kapı değeri JSON dosyalarını okudum. Kayıtlı değerler bu yüzden biliniyor.
- Depoda `error_budget.csv` dosyasını üreten betik yok. 87 satır `4ce66da` ile, 192 INTEGRATOR satırı `fa6e524` ile geldi.
- WP3.5 yalnız kendi satırları için üretici ekler. Mevcut 278 satır bayt bayt aynı kalır.
- Uygulama satırlarında beklenen FAIL'ler: LRP yol tutarlılığı (L_G6), Dünya gölgesi yol tutarlılığı (E_G6), SRP ışık zamanı FD gradyanı (LT_G4).
- Hiçbir WP3.2 terimi için Orekit fikstürü yok.

## Veri kuralı

Satırlar yalnız işlenmiş kayıtlardan üretilir. Yayılım, OD çözümü, rastgele çekiliş ve indirme yoktur.
LRO izleme verisi ve mühürlü hold-out günleri okunmaz.

| Kaynak | Dosya |
|---|---|
| İhmal, üretim kodu | `studies/phase17/results/wp3_2_s5_replication.json` (18 hücre, 1 gün) |
| İhmal, çalışma kodu | `studies/phase17/results/wp3_1_materiality_survey_a2.json` (9 hücre, 1 gün) |
| Uygulama | `studies/phase17/results/wp3_2_s{1,2,3,4}_gate_values.json` |

## Satır aileleri

Profil adı `TERM_<TERİM>` olur. Sütunlar değişmez. `normalized_maximum = maximum / limit`.

**A — İhmal hatası** (terim yoksa yapılan model hatası). Deneyler `OMISSION/S5_18_CELLS` ve
`OMISSION/A2_9_CELLS`. `maximum` hücrelerin en büyüğüdür. `rms` hücre değerlerinin karesel ortalamasıdır.

| Metrik | Alan | Birim | Sınır | Sınırın kaynağı |
|---|---|---|---:|---|
| `range` | `max_dy_range_m` | m | 1.0 | DSN_REALISTIC menzil gürültüsü |
| `range_rate` | `max_dy_range_rate_mps` | m/s | 3e-5 | DSN_REALISTIC hız gürültüsü |
| `position_1d` | `max_dr_m` | m | boş | terim için ön-kayıtlı konum sınırı yok |
| `od_response` | `response` | sigma | 0.1 | materiality eşiği |

`range_rate` anlık menzil hızıdır, counted Doppler değildir. Durum: DIAGNOSTIC (D1).

**B — Uygulama hatası** (uygulanan terimin kalan hatası). Sınır, aynı dosyadaki WP3.2 ön-kayıtlı eşiktir.
Durum: `maximum <= limit` ise PASS, değilse FAIL.

| Terim | Satırlar (kapı) |
|---|---|
| TIDE | kehanet T_G2 (1e-12), complex-step T_G4 (1e-13), yol T_G6 (1e-5 m), geri kazanım B_G3 (1e-3 m) |
| LRP | kehanet L_G3 uyarlamalı (3e-4), complex-step L_G4 (1e-10), yol L_G6 (1e-5 m), geri kazanım LB_G3 (1e-3 m) |
| EARTH_SHADOW | kehanet E_G3(a) (2.5e-4), FD gradyan E_G4 (1e-6), yol E_G6 (1e-5 m), geri kazanım EB_G3 (1e-3 m) |
| SRP_LIGHT_TIME | kehanet LT_G3(a) (1e-7), FD gradyan LT_G4 (1e-6), yol LT_G6 (taban oranı ≤ 1), geri kazanım LTB_G3 (1e-3 m) |

Bileşik kapı (ön koşul ya da kontrol oranı) FAIL olabilir, satırın kendi metriği geçebilir.
Bu durumda kapsam sütunu kayıtlı bileşik sonucu yazar.

**C — Orekit**. Programdaki kehanet "Orekit fikstürü (< 1 mm/gün, terim başına)". Terim başına bir satır:
`OREKIT/per_term_fixture`, `position_1d`, sınır 1e-3 m, durum NOT_ATTEMPTED, `maximum` boş (D2).

Beklenen satır sayısı: 4 terim × (8 + 4 + 1) = 52.

## Üretici ve testler

- Betik `studies/phase17/scripts/wp3_5_error_budget.py`. Yalnız `TERM_` satırlarını değiştirir. Kaynak SHA-256 değerlerini `studies/phase17/results/wp3_5_error_budget.json` dosyasına yazar. `--check` farkta sıfırdan farklı çıkar.
- Test `tests/test_wp3_5_error_budget.py` (L7):
  1. Her WP3.2 terimi için en az bir satır var. Test satırlardan önce yazılır ve `7e778fc` üzerinde başarısız olur.
  2. İşlenmiş `TERM_` satırları kayıtlardan yeniden üretimle aynıdır.
  3. Her satır ailesinin durum kuralına uyar.
  4. Diğer 278 satır değişmez.

## Hüküm kuralı

- WP3.5 PASS: dört terimin A, B ve C satırları var, üretici satırları aynen üretir, eski satırlar değişmez, yeni testler geçer.
- Satır FAIL ya da NOT_ATTEMPTED bütçe içeriğidir. Hesaplandığı gibi raporlanır. WP3.5'i başarısız yapmaz (D3).
- F3 kapı hükmü kayıtlı haliyle FAIL kalır.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| D1 ihmal durumu | DIAGNOSTIC; PASS/FAIL yok | MATERIAL / NOT_MATERIAL (yeni durum sözcükleri) |
| D2 Orekit | Terim başına NOT_ATTEMPTED satırı | Satır yok; açık yalnız raporda |
| D3 satır FAIL | İçerik; WP3.5'i başarısız yapmaz | Uygulama FAIL'i WP3.5'i PARTIAL yapar |

## Onaydan sonra güncellenecek kayıtlar

`error_budget.csv` (52 satır), `verification-matrix.csv` REQ-DYN-007 bulguları (durum değişmez),
`amendment-log.md` (F3 G3 bulgusu ileriye dönük kapanır, F3 hükmü FAIL kalır), `studies/README.md`,
Türkçe rapor `studies/phase17/reports/wp3_5_error_budget.md`.

Onaydan sonraki her değişiklik, etkilenen satırlar yeniden üretilmeden önce amendment-log satırı olur.

## Sahip onayı

Ana oturum sahibin onayını 2026-12-09 tarihinde iletti: "Approve, all A".
D1 = A, D2 = A, D3 = A. 52 satırlık plan ve PASS kuralları yazıldığı gibi onaylandı.
Onayı satır üretiminden önce kaydettim. Taslak: `1e91db3`.
