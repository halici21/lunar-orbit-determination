# WP3.5 — WP3.2 kuvvet terimleri için hata bütçesi satırları

Tarih: 2026-12-09. Dal: `f3/wp3-5-error-budget`, taban `origin/main` `7e778fc`.
Ön-kayıt: [`wp3_5_error_budget_predeclaration.md`](../configs/wp3_5_error_budget_predeclaration.md)
(taslak `1e91db3`, sahip onayı `be9d30c`: "Approve, all A").

## Özet

- F3 faz kapısı G3'te FAIL verdi. `error_budget.csv` içinde TIDE, LRP, EARTH_SHADOW ve SRP_LIGHT_TIME için satır yoktu.
- WP3.5 bu dört terim için 52 satır ekledi. Her terimde 13 satır var: 8 ihmal, 4 uygulama, 1 Orekit.
- Satırları `studies/phase17/scripts/wp3_5_error_budget.py` betiği işlenmiş kayıtlardan üretir. Yeni yayılım, OD çözümü ya da çekiliş yoktur.
- Durum sayıları: 32 DIAGNOSTIC, 13 PASS, 3 FAIL, 4 NOT_ATTEMPTED.
- WP3.5 hükmü: **PASS** (ön-kayıtlı kurala göre). Üç uygulama FAIL'i bütçe içeriğidir (D3 = A).
- F3 kapı hükmü kayıtlı haliyle **FAIL** kalır. WP3.5 G3 bulgusunu yalnız gelecek kapılar için kapatır.

## Yöntem

Üretici altı kaynak dosya okur. Kaynakların LF-normalize SHA-256 değerleri
[`wp3_5_error_budget.json`](../results/wp3_5_error_budget.json) içindedir.

| Aile | Kaynak | Durum kuralı |
|---|---|---|
| A ihmal | S5 (18 hücre, üretim terimleri), A2 (9 hücre, WP3.1 çalışma kodu) | DIAGNOSTIC |
| B uygulama | `wp3_2_s{1,2,3,4}_gate_values.json`, ön-kayıtlı eşikler | `maximum <= limit` ise PASS |
| C Orekit | yok (fikstür yok) | NOT_ATTEMPTED |

İhmal satırlarında `maximum` hücrelerin en büyüğüdür. `rms` hücre değerlerinin karesel ortalamasıdır.
Yay uzunluğu 1 gündür. `range_rate` anlık menzil hızıdır, counted Doppler değildir.
İhmal satırlarının sınırı DSN_REALISTIC gürültüsüdür (1 m, 3e-5 m/s) ya da 0.1 materiality eşiğidir.
`position_1d` için ön-kayıtlı sınır yoktur.

Üretici yalnız `TERM_` ile başlayan satırları değiştirir. Eski 278 satırın metni ve sırası aynı kaldı.
Test bunu SHA-256 ile denetler.

## Sonuçlar — ihmal hatası (A, S5 üretim kodu, 18 hücre)

Değerler ölçülmüştür (kayıtlı S5 koşusu). Normalize değer = en büyük / sınır.

| Terim | menzil en büyük | menzil hızı en büyük | konum 1 gün en büyük | OD yanıtı en büyük |
|---|---:|---:|---:|---:|
| TIDE | 77.0 m | 7.04e-2 m/s | 86.5 m | 762 σ |
| LRP | 3.26 m | 1.91e-3 m/s | 3.95 m | 181 σ |
| EARTH_SHADOW | 7.61 m | 6.48e-3 m/s | 8.16 m | 290 σ |
| SRP_LIGHT_TIME | 4.37e-3 m | 3.30e-6 m/s | 4.38e-3 m | 0.167 σ |

A2 satırları (9 hücre) aynı büyüklük sırasını verir: TIDE 230 σ, LRP 165 σ, EARTH_SHADOW 200 σ.
A2'de SRP_LIGHT_TIME 1.41 σ olur. A2 bu terim için ön-kayıtlı uzak örtücüyü kullanır.
S5 üretim kodunu kullanır ve 0.167 σ verir. Bu fark WP3.1 ve S5 raporlarında kayıtlıdır.

Yorum: Üç terimin ihmali gürültünün çok üstündedir. SRP_LIGHT_TIME ihmali menzilde gürültünün altındadır.
OD yanıtında 0.1 eşiğini az farkla aşar.

## Sonuçlar — uygulama hatası (B)

| Terim | Satır (kapı) | Değer | Sınır | Durum |
|---|---|---:|---:|---|
| TIDE | kehanet T_G2 | 8.88e-14 | 1e-12 | PASS |
| TIDE | complex-step T_G4 | 1.85e-15 | 1e-13 | PASS |
| TIDE | yol T_G6 | 9.82e-7 m | 1e-5 m | PASS |
| TIDE | geri kazanım B_G3 | 3.45e-7 m | 1e-3 m | PASS |
| LRP | kehanet L_G3 | 1.97e-4 | 3e-4 | PASS |
| LRP | complex-step L_G4 | 9.26e-15 | 1e-10 | PASS |
| LRP | yol L_G6 | 1.56e-5 m | 1e-5 m | **FAIL** |
| LRP | geri kazanım LB_G3 | 7.68e-6 m | 1e-3 m | PASS |
| EARTH_SHADOW | kehanet E_G3(a) | 2.97e-6 | 2.5e-4 | PASS |
| EARTH_SHADOW | FD gradyan E_G4 | 1.11e-7 | 1e-6 | PASS |
| EARTH_SHADOW | yol E_G6 | 1.28e-5 m | 1e-5 m | **FAIL** |
| EARTH_SHADOW | geri kazanım EB_G3 | 1.07e-7 m | 1e-3 m | PASS |
| SRP_LIGHT_TIME | kehanet LT_G3(a) | 2.30e-8 | 1e-7 | PASS |
| SRP_LIGHT_TIME | FD gradyan LT_G4 | 5.66e-4 | 1e-6 | **FAIL** |
| SRP_LIGHT_TIME | yol LT_G6 (taban oranı) | 0.416 | 1 | PASS |
| SRP_LIGHT_TIME | geri kazanım LTB_G3 | 2.55e-7 m | 1e-3 m | PASS |

Üç FAIL, WP3.2 kayıtlarındaki FAIL'lerle aynıdır. Hiçbir değer yeniden hesaplanmadı.
Bileşik kapılar satırın kapsam sütununda yazılıdır:

- E_G3(a): satırın doğruluk metriği geçer. Kehanet ön koşulu 1.41e-8 > 1e-9 olduğu için bileşik kapı FAIL.
- LT_G3(a): satırın doğruluk metriği geçer. Negatif kontrol oranı 20.7 < 100 olduğu için bileşik kapı FAIL.
- LT_G4: S4 keşifsel tanısı aşımı FD adımına bağlar. Bu bir hipotezdir, ispat değildir.

## Sonuçlar — Orekit (C)

Dört terim için Orekit fikstürü yoktur. WP5.1 D1a–D3 vakaları bu terimleri içermez.
Her terim için bir NOT_ATTEMPTED satırı var. Sınır 1e-3 m/gün, `maximum` boş.

## Doğrulama

| Denetim | Sonuç |
|---|---|
| `tests/test_wp3_5_error_budget.py` satırlardan önce (`bf7af7e` üzerinde) | 6 başarısız, 1 geçti (eski 278 satır özeti) |
| Aynı test satırlardan sonra | 7 geçti |
| `wp3_5_error_budget.py --check` | güncel, 52 TERM satırı |
| F3 kapı betiğinin `gate_g3()` işlevi yeni CSV üzerinde (yalnız bilgi, kayıt değişmedi) | eksik terim yok; terim başına 13 satır |
| Kaynak SHA-256 (LF) ile `git show` baytları | S5 için eşleşti |

Ortam: taze `.venv`, Python 3.13.2, `requirements/windows.txt`.

## Sınırlar

- İhmal satırları doğrusal olmayan bir birleşik bütçe değildir. Terimler tek tek ihmal edildi. Katkılar RSS ile birleştirilmedi.
- İhmal satırları sentetik hücrelerden gelir. LRO gerçek verisi için geçerlilik iddiası yoktur.
- `reference_change` hücrelerin en büyük sayısal konum tabanıdır (m). Menzil satırında da konum tabanıdır.
- Orekit açığı kapanmadı. Kapanması ayrı bir iş paketidir.

## Kayıtlar

- `docs/development/numerical-core/error_budget.csv`: 52 satır eklendi (278 → 330).
- `docs/assurance/verification-matrix.csv`: REQ-DYN-007 bulgularına WP3.5 eklendi. Durum değişmedi.
- `docs/assurance/amendment-log.md`: WP3.5 satırı. F3 hükmü FAIL kalır.
- `docs/assurance/vv-program.md`: F3 tablosunda WP3.5 satırı (ön-kayıtla).
- `studies/README.md`: dizin satırı.
