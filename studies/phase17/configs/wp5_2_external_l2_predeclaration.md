# WP5.2 harici kehanet L2 testleri — ön-kayıt (sahip onaylı 2026-12-09)

Makine okunur kayıt: [`wp5_2_external_l2_predeclaration.json`](wp5_2_external_l2_predeclaration.json).
Konu: `origin/main` `dfb24c1`. Hiçbir test, beklenen değer ya da kehanet değeri yazılmadı veya hesaplanmadı.
`pyerfa` ve `pyshtools` bu çalışma ağacının hiçbir ortamında kurulu değil.

## Amaç

Program metni (F5, WP5.2): pyerfa, pyshtools ve SPICE çağıran L2 testleri.
`test_grail_100x100_accel_vs_pyshtools` için sınır rel < 1e-12'dir.
`test_utc_tt_tdb_chain_vs_erfa_1972_2050` için sınır 1 ns'dir. Kabul: CI'da kernel önbelleğiyle.

## Testler ve kapılar

| Kapı | Test | Kehanet | Sınır |
|---|---|---|---|
| T_LEAP | `test_tai_minus_utc_vs_erfa_dat_1972_2050` | `erfa.dat` (ERFA yerleşik tablo) | tam eşitlik |
| T_CHAIN | `test_utc_tt_tdb_chain_vs_erfa_1972_2050` | `dtf2d → utctai → taitt → dtdb → tttdb` | ≤ 1 ns |
| T_SPICE_TT | `test_utc_tt_chain_vs_spice_str2et_1972_2050` | ERFA TT; ölçülen SPICE `str2et` + `unitim` | ≤ 1 µs |
| G_COEF | `test_grail_coefficients_vs_pyshtools_reader` | `SHGravCoeffs.from_file` | katsayılar bit bit; GM, r0 ≤ 1 ulp |
| G_ACC | `test_grail_100x100_accel_vs_pyshtools` | `gravmag.MakeGravGridPoint` | max rel < 1e-12 |

- T_CHAIN üretim zincirini (`station_time.utc_to_tdb_seconds`, naif0012 artık saniye tablosu) ölçer.
  Yerler: yer merkezli, DSS-14, DSS-43, DSS-63. Her etiket kendi günündeki `et0` ile çağrılır.
- T_SPICE_TT 1 ns'ye ulaşamaz. SPICE epoğu tek float64 saniye olarak taşır; 2050'de 1 ulp = 2.4e-7 s.
  Bu test T_CHAIN'in 1 ns kapısını gevşetmez. Ayrı bir SPICE kapısıdır.
- G_ACC iki alanı (GRGM1200A, GL1800F) ve iki motoru (Python Pines, Numba ikizi) dener.
  İki motor da aynı katsayı dizilerini alır. Kehanete yalnız n ≥ 2 terimleri verilir.
- G_ACC'de "rel" katı okunur: ‖Δa‖ / ‖a_pert‖, n ≥ 2 pertürbasyonu üzerinde.
  Toplam alana göre göreli hata da raporlanır, ama kapı değildir.

## Izgaralar

- **G_TIME:** 1972-01-01'den 2050-12-31'e 7 günde bir etiket (yaklaşık 4120).
  Günün saati `(k × 3637.123456) mod 86400` s'dir.
  27 artık saniyenin her biri için 7 etiket vardır: 23:59:59.000, :59.999, :60.000, :60.500, :60.999, ertesi gün 00:00:00.000 ve .001.
- **G_GRAV:** yarıçap r_ref + {0, 10, 50, 100, 1000, 5000} km.
  60 Fibonacci yönünden |enlem| ≤ 80° olanlar ve 8 sabit yön kullanılır.
- **Enlem sınırı 80°:** Kehanet Legendre fonksiyonlarını x = sin(enlem) ile hesaplar.
  x'in yuvarlaması eps / cos(enlem) rad enlem hatası verir. 89.9°'de bu hata tek başına rel ≈ 6e-12 yapar.
  80°'de aynı hata yaklaşık 6e-14'tür. Kutup yakını noktalar (85°, 89°, ±89.9°) yalnız raporlanır.

## Yeni bağımlılık (sahip kararı D1)

`requirements/oracle.txt`: `pyerfa==2.0.1.5`, `pyshtools==4.14.1`. İkisi de BSD-3-Clause lisanslıdır.
pyshtools şunları da getirir: astropy, xarray, requests, pooch, tqdm, boule.
Kurulumda çözülen sürümler `oracle.txt` içine sabitlenir.
pyshtools 4.14.1 tekerleğinin numpy 2.4.3 ile uyumu: BİLİNMİYOR. Kurulum hatası WP5.2'yi durdurur ve raporlanır.
Kütüphane bağımlılığı (`requirements.txt`, `pyproject.toml`) değişmez.

- **A (öneri):** `requirements/windows.txt` içine `-r oracle.txt` eklenir. Bütün işler ve yerel referans ortamı kehanetlere sahip olur.
- **B:** `oracle.txt` yalnız PR katmanı ve gece işinde kurulur. Yerel çalıştırmada eksikse L2 testleri FAIL verir.
- **C:** WP5.2 durur.

## Seviye ve CI

- `tests/levels.py`: zaman dosyası `(external_oracle, "spice")`, yerçekimi dosyası `(external_oracle, "gravity numba")`.
- Testler PR katmanında koşar. Bu katman doğrulanmış kernel önbelleğini ve SHA-256 doğrulanmış yerçekimi önbelleğini kullanır.
- Kernel ya da alan dosyası eksikse test FAIL verir, atlanmaz (REQ-SW-003). Kehanet modülü eksikse toplama hatası olur.
- İki dosyanın toplam süre bütçesi CI'da ≤ 120 s'dir. Aşılırsa `slow` sessizce eklenmez; sahibe bildirilir.

## Ret kuralı

Başarısız kapı hesaplandığı gibi raporlanır. `xfail(strict=True)` yalnız değişiklik günlüğü satırıyla kullanılır.
Sonuçtan sonra sınır, ızgara ya da nokta kümesi değişmez. Değişirse keşif amaçlı ve etiketli bir değişiklik olur.

## Sahipten beklenen kararlar

- **D1:** Yeni test bağımlılıklarını onayla ve kurulum yerini seç (A / B / C).
- **D2:** Kapıları yazıldığı gibi onayla: T_LEAP tam, T_CHAIN 1 ns, T_SPICE_TT 1 µs, G_COEF bit bit, G_ACC rel < 1e-12 (|enlem| ≤ 80°).

## Sahip onayı (2026-12-09)

Sahip D1 = A seçti: `requirements/windows.txt` `requirements/oracle.txt` dosyasını içerir.
Sahip D2'yi onayladı: kapılar yazıldığı gibi kalır. Onaydan önce hiçbir değer hesaplanmadı.
