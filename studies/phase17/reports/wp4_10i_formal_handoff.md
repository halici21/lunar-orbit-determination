# WP4.10-I — M2 yay devrinin üretime alınması

Tarih: 2026-12-11. Dal: `f4/formal-handoff-i`, [PR #161](https://github.com/halici21/lunar-orbit-determination/pull/161).
Ön-kayıt: [`wp4_10i_formal_handoff_predeclaration.md`](../configs/wp4_10i_formal_handoff_predeclaration.md)
(sahip onayı 2026-12-11: I1 = A, I2 = A, I3 = A). Önceki çalışma: [WP4.10-R](wp4_10r_formal_handoff.md).

## Özet

- Hüküm, hesaplandığı gibi: **`NOT_QUALIFIED`**. Ön-kayda göre `main` değişmez.
- G1 (aşırı güven) üç senaryoda düştü: P3 (27.6), P5 (12.3) ve P6 (1.99). Sınır 1.5'tir.
- Diğer bütün kapılar sekiz senaryoda geçti. Saklı P8 yörüngesi bütün kapıları geçti.
- P3 ve P5'in nedeni 1. yaydır. Üretim çözücüsü 1. yayda 10 yinelemede durdu. Devir, yakınsamamış sonucu geçerli saydı.
- P6'da ikinci bir neden vardır. Bu neden BİLİNMİYOR.
- Bugünkü üretim kodu aynı koşuda sekiz senaryonun sekizinde G1 sınırını aştı (en büyük NEES/6: 9.9 – 303 213).

## Koşu

Aday `2e70efc`, taban `b0af51e`; iki ağaç da temizdi. P7'de 100 deneme ve 112 yay, diğer senaryolarda 200 deneme ve 12 yay.
Tohum tabanı 41008. Koşu yaklaşık 1 saat 50 dakika sürdü; hata veren deneme yoktur. Kayıt:
[`wp4_10i_formal_handoff_confirmation.json`](../results/wp4_10i_formal_handoff_confirmation.json) ve aynı adlı `.npz`.
V1, G1, G2, G5 değerlerini ve G3 nokta oranlarını `.npz` dizilerinden ayrı bir hesapla doğruladım.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır |
|---|---|---|
| V1, 1. yay NEW ile BASE | sekiz senaryoda bit bit aynı | bit bit aynı |
| V2, WP4.10-R çözücüsü ile fark | 0.0034 σ | 0.05 σ |
| V3, bugünkü kusur | sekiz senaryoda görüldü | en az birinde |

## Kapılar

| Senaryo | G1 en büyük NEES/6 (≤ 1.5) | G2 ortalama (≥ 0.5) | G3 BASE üst sınırı (≤ 1.05; P7 ≤ 1.5) | G3 HOT üst sınırı (≤ 1.05) | G4 (≤ 1e-4) | G5 (≥ 0.95) |
|---|---:|---:|---:|---:|---:|---:|
| P1 `range_rate` | 0.98 | 0.87 | 0.795 | 0.023 | 3.0e-9 | 1.00 |
| P2 `position` | 0.91 | 0.86 | 0.395 | 0.080 | 3.1e-9 | 1.00 |
| P3 eliptik | **27.6 FAIL** | 8.94 | 1.002 | 0.008 | 8.5e-11 | 1.00 |
| P4 `two_way_range` | 0.93 | 0.87 | 0.376 | 0.033 | 1.0e-6 | 1.00 |
| P5 `global_full` sapma | **12.3 FAIL** | 3.36 | 0.600 | 0.013 | 7.9e-9 | 1.00 |
| P6 aykırı ölçümler | **1.99 FAIL** | 1.16 | 0.270 | 0.030 | 9.0e-9 | 1.00 |
| P7 28 gün, BLS-LM | 0.99 | 0.74 | 1.226 | 0.021 | 2.6e-9 | 1.00 |
| P8 saklı yörünge | 0.98 | 0.81 | 0.892 | 0.004 | 9.0e-9 | 1.00 |

**G6 PASS:** değişmeyen modların 14 karşılaştırması bit bit aynıdır.

**G7 PASS:** hiçbir test düşmedi.

| Kademe | Yer | Sonuç |
|---|---|---|
| commit | yerel | 1577 geçti |
| pr | GitHub, `main` ile birleşik | 1106 geçti |
| nightly | yerel, `-n 6`, yavaş testler açık | 3467 geçti, 92 atlandı |

- İlk yerel `pr` ve `nightly` koşularında aynı 24 test hazırlık hatası verdi. GRGM1200A dosyası `LUNAR_OD_GRAVITY_ROOT`
  altında yoktu. `tools/fetch_gravity.py` ile dosyaları yerleştirdim ve `nightly` kademesini baştan koştum.
- Kampanya verisi kapalıydı. Bu veriyi isteyen testler atlandı.
- Değişen test beklentileri: `test_epoch_translation_consistency.py` artık `state_sqrt_information` işlevini denetler.
  `test_eigen_floor_lean.py` silinen işlevlerin iki parametresini bırakır. `test_model_profile_transport.py` içindeki
  `test_handoffs_keep_the_same_srp_and_profile` testi `sqrt_formal` parametresini bırakır.

## Keşifsel tanı (hükümden sonra, hükmü değiştirmez)

Betik: `studies/phase17/scripts/wp4_10i_arc1_diagnosis.py`. Kayıt:
[`wp4_10i_arc1_diagnosis.json`](../results/wp4_10i_arc1_diagnosis.json). Aynı (artık harcanmış) tohumlar kullanıldı.

1. P3'teki düşüş 200 denemenin birinden gelir (deneme 161). 1. yay 10 yinelemede yakınsamadı. NEES/6 değeri 67 576 oldu.
2. P5'teki düşüş de bir denemeden gelir (deneme 96). 1. yay yine yakınsamadı. NEES/6 değeri 2630 oldu.
3. 1. yaya 40 yineleme verince P3 ve P5 sınırın altına iner. P6 inmez:

| Sonraki yayların en büyük NEES/6 değeri | 10 yineleme (kayıt) | 40 yineleme (tanı) |
|---|---:|---:|
| P3 | 27.6 | 0.97 |
| P5 | 12.3 | 1.00 |
| P6 | 1.99 | **1.73** |

4. P6'da 1. yayın NEES/6 değeri 40 yinelemede de 5'i aşar (200 denemenin 32'si). 18 denemede sonraki bir yay da 5'i aşar.
   Bu senaryoda 3σ aykırı ölçüm ayıklaması açıktır. Nedenin ayıklama olduğunu bu tanı göstermez.

## Yorum

- Yeni devir çözücüsü her sonraki yayda yakınsadı. Ama girdisini sorgulamaz: yakınsamamış bir 1. yayın kovaryansını
  gerçek bilgi sayar.
- Yakınsamamış bir 1. yay sık görülür. P3'te 200 denemenin 55'i, P7'de 100 denemenin hepsi 10 yinelemede durdu. Bu
  denemelerin çoğu doğru sonuca yeterince yakındı.
- Geliştirme koşusu (36 deneme) bu kusuru göstermedi. Doğrulamada P3 ve P5'te 200 denemede birer kez görüldü.
- P7'de NEW, BASE'ten %17 daha büyük konum hatası verir. Ön-kayıt bunu öngördü ve sınırı buna göre koydu.

## Sonraki adım için gerekenler

1. 1. yay için bir kural: ya kendi yineleme bütçesiyle yakınsamaya kadar çözmek, ya da yakınsamamış sonucu devretmemek.
2. P6 için nedeni bulan ayrı bir tanı.
3. Yeni bir ön-kayıt ve yeni tohumlar. 41008 tabanı ve P8 yörüngesi artık harcanmıştır.

## Sınırlar

Ön-kayıttaki sınırlar geçerlidir. Veri sentetiktir ve kuvvet modeli hatası içermez. `two_way_range` için `station_range`,
`pass_range` ve `station_time_tag` sapma modlarının yalnız testi vardır; Monte Carlo doğrulaması yoktur.
