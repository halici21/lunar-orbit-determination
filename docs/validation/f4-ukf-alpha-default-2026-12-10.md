# SR-UKF varsayılan α = 0.35 — sonuçlar (2026-12-10)

Ön-kayıt: [`f4_ukf_alpha_default_predeclaration.json`](../../studies/phase17/configs/f4_ukf_alpha_default_predeclaration.json)
(taslak `bdd2a2a`, sahip onayı `4952457`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/f4_ukf_alpha_default.py`. Değerler:
[`f4_ukf_alpha_default.json`](../../studies/phase17/results/f4_ukf_alpha_default.json) (koşu commit'i `4952457`, çalışma ağacı temiz).
Yalnız sentetik Level-0 veri kullanıldı; LRO verisi okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen | Eşik |
|---|---|---|---|
| G1 sağlamlık (α = 0.35) | **PASS** | 500 koşu: 0 istisna, 0 sonlu olmayan sonuç, tüm güncellemeler kabul | 0 / 0 / tümü |
| G2 ki-kare tutarlılığı (α = 0.35) | **PASS** | ANEES 6.191; ANIS 1.0047 | [5.608, 6.407]; [0.9931, 1.0070] |
| G3 şimdiki varsayılana göre iyileşme | **PASS** | eşli NEES farkı 2.644 ± 0.354, z = 7.47 | z > 2.326 |

**Hüküm: PASS.** Sonuç: `UnscentedTransformConfig().alpha` 1e-3 → 0.35.

## Problem

F4 G3 problemi: 1 saatlik yay, 100 km ay yörüngesi, 3 istasyon, menzil/azimut/yükseliş 60 s arayla (61 epok),
P0 = diag(200 m, 0.2 m/s)², Q = 0. Yeni taban tohum 20261211, 500 deneme. İki α ve BLS-LM aynı gürültüyü ve aynı
başlangıç hatasını kullandı.

## Tüm istatistikler

ANEES: son epokta NEES ortalaması (6 sd/deneme). ANIS: ölçüm bileşeni başına NIS ortalaması.

| Kestirici | ANEES | %99 [5.608, 6.407] | %95 [5.700, 6.307] | ANIS | ANIS %99 | Konum hatası medyan / p95 (m) | Süre (s) |
|---|---|---|---|---|---|---|---|
| SR-UKF α = 0.35 | 6.191 | içinde | içinde | 1.0047 | içinde | 0.369 / 0.788 | 933 |
| SR-UKF α = 1e-3 | **8.835** | **dışında** | dışında | **1.0127** | **dışında** | 0.414 / 1.046 | 805 |
| BLS-LM | 5.910 | içinde | içinde | — | — | — | 70 |

α = 1e-3 satırı ve BLS-LM ön-kayıtta yalnız raporlanır. Downdate geri dönüş uyarısı iki α'da da 0.
BLS durumları: 455 J-Stab, 45 Converged. Süreler ölçülmüştür; makine aynı anda WP5.5 uyumlarını koşuyordu.

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: α = 0.35 G2'yi geçer | **SUPPORTED** | ANEES ve ANIS %99 aralığında |
| H2: α = 1e-3 ANEES üst sınırın üstündedir | **SUPPORTED** | 8.835 > 6.407; F4 (7.957) ve EU M5 (8.518) ile aynı yön, üçüncü bağımsız tohum |
| H3: iki α'nın medyan konum hataları %20 içindedir | **SUPPORTED** | oran 1.12 |

H3'ün metnindeki "fark esas olarak kovaryanstadır" yorumu tam değildir: α = 1e-3'te konum hatasının p95 değeri de
%33 daha büyüktür (1.046 m / 0.788 m). Yani α = 1e-3 yalnız kovaryansı küçültmez, kuyruktaki hatayı da büyütür.

## Uygulama

- `src/lunar_od/filters.py`: varsayılan ve docstring gerekçesi. Başka varsayılan değişmedi.
- Etki: `config` vermeden yapılan doğrudan kütüphane çağrıları yeni sayı verir. Senaryolar, masaüstü uygulaması ve eşli
  benchmark zaten 0.35 kullanıyordu; sonuçları değişmez.
- `filters.py` re-freeze (REQ-SW-007): `cb70043b…` → `1e36958c…`, yalnız bu değişiklik için sahip yetkisiyle.
- I1: `test_ukf_robustness_wp4_4.py::test_library_and_scenario_share_one_default_alpha`.
- `f4_phase_gate.py` G3b varyantı artık α = 1e-3'ü açıkça yazar; F4 kaydı yeniden üretilebilir kalır.

| Uygulama kapısı | Sonuç |
|---|---|
| I1 tek varsayılan | **PASS** |
| I2 hedefli testler | **PASS**; tam regresyon içinde `test_filters.py` 51, `test_scenarios.py` 20, `test_ukf_robustness_wp4_4.py` 14 test geçti, atlanan yok |
| I3 tam regresyon (`tools/run_tier.py nightly`, `c6193a6`) | **PASS, iki koşunun birleşimi**: 3459 test; 3409 geçti, 36 bilinen xfail, 14 atlandı, 0 başarısız |

I3 ayrıntısı: ilk koşu çıkış kodu 1 ile bitti (3387 geçti, 34 xfail, 14 atlandı, 24 kurulum hatası; 96 dk). 24 hatanın
tümü aynıdır: GRGM1200A dosyası varsayılan yerçekimi kökünde yok ve koşu `LUNAR_OD_GRAVITY_ROOT` ayarlanmadan başladı.
Kök, `docs/assurance/test-levels.md` içindeki adımla hazırlandı (`tools/fetch_gravity.py`, SHA-256 doğrulandı). Hatanın
çıktığı dört dosya aynı commit'te yeniden koşuldu: 31 geçti, 2 xfail (G_COEF, WP5.2). Geri kalan testler yeniden koşulmadı.
14 atlama: Orekit kurulu değil (6), GRGM660PRIM dosyası varsayılan yerde yok (7), Phase 13G deposu yok (1).
Bu değişiklik hiçbir beklenen değeri, toleransı, altın kaydı ya da xfail'i değiştirmedi.

## Süreç kaydı

İlk koşu 03:30'da başladı. Windows güncellemesi bilgisayarı yeniden başlattı ve koşuyu yaklaşık 10 dk sonra kesti; koşu
hiçbir istatistik ya da ilerleme satırı yazmamıştı. Aynı commit, betik ve tohumla 13:09'da baştan koşuldu.
Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.

İlk hedefli koşuda ayar adı yanlış yazıldı (`LUNAR_OD_RUN_SLOW_TESTS` yerine `LUNAR_OD_RUN_SLOW`) ve 20 yavaş test
atlandı. I2 bu yüzden tam regresyondaki sayılarla değerlendirildi.

## Sınırlar

- Tek problem: 1 saatlik yay, 200 m önsel hata, güçlü üç istasyon geometrisi, Q = 0, dinamik model hatası yok. Sonuç daha
  uzun yaylara ya da daha büyük başlangıç hatasına genellenmez.
- α = 1e-3'teki aşırı güvenin kök nedeni sınanmadı (BİLİNMİYOR). Kovaryans basamağı kaybı uyumlu bir açıklamadır.
- 0.35'in en iyi değer olduğu gösterilmedi; yalnız tutarlı ve 1e-3'ten iyi olduğu gösterildi.
