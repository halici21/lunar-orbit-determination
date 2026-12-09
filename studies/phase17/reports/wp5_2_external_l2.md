# WP5.2 — harici kehanet L2 testleri (pyerfa, pyshtools, SPICE)

Tarih: 2026-12-09. Dal: `f5/wp5-2-external-l2`, taban `main` `dfb24c1`.
Ön kayıt: [`wp5_2_external_l2_predeclaration.json`](../configs/wp5_2_external_l2_predeclaration.json), commit `419eaab`.
Sahip onayı: D1 = A (`requirements/windows.txt` `requirements/oracle.txt` dosyasını içerir), D2 = kapılar aynen.
Değerler: [`wp5_2_external_l2_values.json`](../results/wp5_2_external_l2_values.json), betik
[`wp5_2_external_l2_values.py`](../scripts/wp5_2_external_l2_values.py).

## Sonuç özeti

| Kapı | Test | Ölçülen en büyük değer | Sınır | Hüküm |
|---|---|---:|---:|---|
| T_LEAP | `test_tai_minus_utc_vs_erfa_dat_1972_2050` | 0 s (4314 etiket) | tam eşitlik | PASS |
| T_CHAIN | `test_utc_tt_tdb_chain_vs_erfa_1972_2050` | 1.46e-10 s (DSS-43) | 1e-9 s | PASS |
| T_SPICE_TT | `test_utc_tt_chain_vs_spice_str2et_1972_2050` | 2.38e-7 s | 1e-6 s | PASS |
| G_ACC | `test_grail_100x100_accel_vs_pyshtools` | 3.95e-13 (GL1800F, Numba) | < 1e-12 | PASS |
| G_COEF | `test_grail_coefficients_vs_pyshtools_reader` | 1 katsayı farklı (C̄₀₀) | bit bit | **FAIL** |

G_COEF hesaplandığı gibi FAIL verdi. Testi `xfail(strict=True)` yaptım ve
[değişiklik günlüğüne](../../../docs/assurance/amendment-log.md) satır ekledim ("WP5.2 (G_COEF)").
Kapıyı değiştirmedim.

## Zaman zinciri (T_LEAP, T_CHAIN, T_SPICE_TT)

- Izgara: 1972-01-01'den 2050-12-31'e 4314 UTC etiketi. Bu etiketler 27 artık saniyenin her biri için 7 etiketi içerir.
- T_LEAP: naif0012 `DELTET/DELTA_AT` ve `erfa.dat` her etikette aynı değeri verdi.
  ERFA tablosunun son adımı 2017-01 (37 s). Tablonun `expires` değeri 2017-06-30'dur. ERFA bir kez "dubious year" uyarısı verdi; bu beklenen durumdur.
- T_CHAIN, yer başına en büyük |fark|:

  | Yer | En büyük |fark| | Etiket |
  |---|---:|---|
  | yer merkezli | 2.91e-11 s | 1996-12-14T19:25:34.739712 |
  | DSS-14 | 1.02e-10 s | 2016-12-31T20:12:45.874688 |
  | DSS-43 | 1.46e-10 s | 1977-12-31T23:59:59.000000 |
  | DSS-63 | 1.16e-10 s | 1973-12-31T23:59:59.999000 |

  İstasyonlu farklar artık saniye günlerinde en büyüktür. Neden: ERFA günün UTC kesrini 86401 s'ye böler, `station_time` 86400 s'ye böler.
  Ön kayıt bu etkiyi < 2e-10 s olarak tahmin etti. Ölçülen değer bu tahminin içindedir.
- T_SPICE_TT: en büyük fark 2.38e-7 s'dir. Bu değer 2034'te float64 ET'nin 1 ulp değerine eşittir. İşaretli ortalama 1.0e-8 s'dir.
- Sınırlama: `station_time.dtdb`, ERFA C kaynağının bir portudur. T_CHAIN portun doğruluğunu sınar, Fairhead–Bretagnon serisinin kendisini sınamaz.
  2017'den sonra iki tablo da 37 s tutar. Bu aralık gelecekteki UTC'yi değil, iki uygulamayı karşılaştırır.

## Yerçekimi (G_ACC, G_COEF)

- Alanlar: GRGM1200A ve GL1800F, 100×100, dosyanın kendi GM ve r_ref değerleri (1738.0 km).
  Kapılı nokta kümesi 68 yön × 6 yükseklik = 408 noktadır, |enlem| ≤ 80°.
- G_ACC, alan ve motor başına en büyük rel (n ≥ 2 pertürbasyonu):

  | Alan | Python | Numba | Medyan (Python) |
  |---|---:|---:|---:|
  | GRGM1200A | 3.63e-13 | 3.92e-13 | 4.1e-15 |
  | GL1800F | 3.93e-13 | 3.95e-13 | 4.0e-15 |

  En büyük değer 0 km yükseklikte, 71.8° enlemdedir. Yükseklik arttıkça hata düşer: 5000 km'de ≤ 4.2e-15.
  Toplam alana göre göreli hata ≤ 1.1e-16'dır. Bu değer yalnız raporlanır.
- Kutup yakını tanı (kapı değil): 89.9°'de en büyük 1.09e-12, −89.9°'de en büyük 2.99e-12.
  Bu değerler ön kayıttaki kehanet koşullanması tahminiyle uyumludur (89.9°'de ≈ 6e-12'ye kadar).
- G_COEF: n = 1..100 kayıtlarının hepsi bit bit aynıdır. GM ve r_ref de bit bit aynıdır.
  Tek fark C̄₀₀'dır: lunar_od 0, pyshtools 1. PDS SHADR dosyalarında 0. derece kaydı yoktur.
  Yükleyici C̄₀₀ değerini 0 bırakır; motorlar zaten yalnız n ≥ 2 değerlendirir. pyshtools `set_degree0=True` ile 1 yazar.
  Ön kayıttaki "iki taraf aynı ondalık dizgeyi okur" varsayımı (0,0) için yanlıştı.

## Bağımlılık ve CI

- `requirements/oracle.txt`: `pyerfa==2.0.1.5`, `pyshtools==4.14.1` ve çözülen geçişli küme (astropy 8.0.3, xarray 2026.12.0, boule 0.7.0, pooch 1.9.0 ve diğerleri), hepsi sabitlenmiş.
- `requirements/windows.txt` bu dosyayı içerir. CI'ın her işi bu profili kurar.
- pyshtools 4.14.1, numpy 2.4.3 ile CPython 3.13.2 üzerinde içe aktarıldı ve çalıştı.
- `tests/levels.py`: zaman dosyası `(external_oracle, "spice")`, yerçekimi dosyası `(external_oracle, "gravity numba")`.
  Testler PR katmanında kernel ve yerçekimi önbelleğiyle koşar. Veri eksikse test FAIL verir.
- Yerel süre (bu makine): bütün WP5.2 testleri yaklaşık 30 s sürdü. En uzun test Python motoru, alan başına 5.5 s.

## Süreç notu

Sahip D1 ve D2 onayını önce bu oturumda verdi. Aynı onay ("D1 A, approve gates") sonra ana oturumdan da geldi.
Onayı hesaptan önce ön-kayıt dosyalarına yazdım. Ama ayrı bir commit yapmadım. Onay, sonuçlarla aynı commit'e (`8ce6898`) girdi.
Ön kayıt `419eaab` kapıları ve sınırları onaydan önce sabitledi. Onaydan sonra kapı değişmedi.
pyshtools 4.14.1 numpy 2.4.3 ile uyumlu çıktı. Hiçbir sürüm sabitlemesini değiştirmedim.

## Açık maddeler

- **G_COEF:** Kapı n ≥ 1'e daraltılsın mı (yeni ön kayıt satırı), yoksa test strict xfail olarak mı kalsın? Bu karar sahibindir.
- Kaynakça: `sofa_time_scales` girdisinin belge sürümü ve yılı UNVERIFIED olarak işaretli.
