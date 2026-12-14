# EU M2–M4 ortak çalışma: üç gürültü kaynağı birlikteyken gürültü kestirimi — sonuçlar (2026-12-14)

Ön-kayıt: [`eu_noise_identification_predeclaration.json`](../../studies/phase17/configs/eu_noise_identification_predeclaration.json)
(taslak `364c297`, sahip onayı `1518345`: D1 = A, D2 = A, D3 = A; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_noise_identification.py`. Değerler:
[`eu_noise_identification.json`](../../studies/phase17/results/eu_noise_identification.json)
(provenance: `1518345`, çalışma ağacı koşunun başında ve sonunda temiz; 12 işçiyle 6363 s). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), M2–M4 ortak çalışması. Yalnız sentetik Level-0 verisi;
LRO verisi okunmadı.

## Özet

Soru: EU M2, M3 ve M4 araçlarının her biri yalnız kendi gürültü kaynağıyla sınandı. Gerçek veride bütün kaynaklar
birlikte etkiler. Diğer iki kaynak varken her araç dürüst kalır mı, yoksa bir kaynağı başka bir kaynak sanır mı?

Her denemede tek bir gerçek yörünge ve tek bir ölçüm kümesi var. Üç araç aynı veriyi alır:

- M2 (`noise_mle`): düz CKF3 UKF'nin Gauss olabilirliğinden `r_scale` ve q.
- M3 (`bias_process_fit`): BLS-LM artıklarından σ_b, τ ve σ_w; ayrıca zaman korelasyonu testi.
- M4 (`student_t_dof`): ν = 5 ve gerçek q ile koşan dayanıklı UKF'nin ölçüm farklarından s ve ν.

Yay 1 saat, 61 epok ve 3 istasyondur (EU M2 yayı, konum türü, 549 değer). Gerçek yörüngede her hücrede beyaz ivme
süreç gürültüsü var: q = 1e-8 m²/s³. Ölçüm gürültüsü istasyon sigması birimindedir. Her hücrede 100 deneme var;
toplam 400 deneme.

| Hücre | Ölçüm gürültüsü |
|---|---|
| J0 | beyaz Gauss |
| JB | sapma (Ornstein-Uhlenbeck, σ_b = 1, τ = 600 s) + beyaz Gauss |
| JH | beyaz Student-t, ν = 5 |
| JBH | sapma + beyaz Student-t, ν = 5 |

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 M2: q'nun %95 aralığı gerçeği içerir, 4 test | **FAIL** | J0 94, JB 63, JH 94, JBH 73 | ≥ 88 / 100 |
| G2 M3: sapma yokken korelasyon testi susar, 2 test | **FAIL** | J0 94, JH 78 | ≤ 11 / 100 |
| G3 M3: aralık gerçek σ_b ve τ'yu içerir, 4 test | **FAIL** | JB σ_b 19, τ 60; JBH σ_b 39, τ 72 | ≥ 88 / 100 |
| G4 M4: Gauss beyaz gürültüde yanlış ağır kuyruk yok, 2 test | **PASS** | J0 1, JB 3 | ≤ 4 / 100 |
| G5 M4: aralık ν = 5'i içerir, 2 test | **FAIL** | JH 96, JBH 47 | ≥ 89 / 100 |

**Hüküm: FAIL.** Pilot bu sonucu öngörmüştü (ön-kayıt, `pilot_before_declaration`). Her kapı ayrıca tek başına
okunur: kapı, o aracın diğer kaynakların bulunduğu veride kullanılıp kullanılamayacağını söyler.

## Hipotezler

| Hipotez | Durum | Ölçülen | Sınır |
|---|---|---|---|
| H1: ölçüm sapması M2'nin q kestirimini büyütür | **CONFIRMED** | q / q_gerçek > 1: JB 85, JBH 79 | ≥ 64 / 100 |
| H2: sapma yokken M3 süreç gürültüsünü sapma sanır | **CONFIRMED** | korelasyon testi: J0 94, JH 78 | ≥ 64 / 100 |
| H3: sapma, M4'ün ν = 5'i kapsamasını azaltır | **CONFIRMED** | JH 96 / 100, JBH 47 / 100; Fisher p = 6.8e-16 | p ≤ 0.01 |

## Kestirimler (medyan; %10 – %90)

| Hücre | M2 q / q_gerçek | M2 `r_scale` (beklenen) | M3 σ_b | M3 τ [s] | M3 korelasyon istatistiği | M4 ν | M4 s |
|---|---|---|---|---|---|---|---|
| J0 | 0.92 (0.38 – 1.63) | 1.00 (1) | 0.92 (0.44 – 2.25) | 1085 | 32 (5.1 – 142) | 1000 (21 – 1000) | 0.99 |
| JB | 2.42 (0.77 – 4.54) | 1.77 (2) | 1.52 (1.15 – 2.80) | 1108 | 191 (110 – 282) | 799 (17 – 1000) | 1.36 |
| JH | 0.82 (0.34 – 1.86) | 1.64 (5/3) | 0.78 (0.40 – 2.25) | 876 | 13 (0.9 – 71) | 5.03 (3.99 – 7.51) | 1.02 |
| JBH | 1.85 (0.63 – 4.54) | 2.41 (8/3) | 1.41 (1.04 – 2.42) | 890 | 95 (49 – 192) | 9.11 (6.31 – 23.5) | 1.40 |

Iskaların yönü (yalnız rapor):

- M2: JB'deki 37 ıskanın 36'sı, JBH'deki 27 ıskanın 27'si q'yu büyük kestirir. J0'daki 6 ıskanın 6'sı küçük kestirir.
- M3: JB'deki 81 σ_b ıskasının 81'i, JBH'deki 61 ıskanın 61'i σ_b'yi büyük kestirir.
- M4: JBH'deki 53 ν ıskasının 53'ü ν'yü büyük kestirir.

Yakınsama: M2 400 uyumun 400'ünde yakınsadı; hiçbir parametre sınırda kalmadı. M3 sapma-ve-beyaz uyumu 400'ün
400'ünde yakınsadı. M4 ν uyumu J0'da 60, JB'de 50, JBH'de 5 denemede üst sınırda (1000) kaldı. Kural gereği bu
uyumlar G5'te ıska sayılır; G5 yalnız JH ve JBH hücrelerinde hesaplanır.

## Bulgular

1. **Süreç gürültüsü ile ölçüm sapması birbirine karışır.** 1 saatlik yayda q = 1e-8 m²/s³, deterministik BLS
   uyumunda zamanda korelasyonlu artık bırakır. M3 bu artığı ölçüm sapması sanır: sapma yokken J0'da korelasyon testi
   100 denemenin 94'ünde ateşler, medyan σ_b 0.92'dir. Sapma varken M3 iki kaynağı toplar ve σ_b'yi büyük kestirir
   (JB medyanı 1.52). Ters yönde M2, sapmanın bir kısmını süreç gürültüsü sanır (JB medyan q / q_gerçek 2.42).
2. **Sapma ağır kuyruğu gizler.** Sapmanın Gauss katkısı ölçüm farklarının kuyruğunu inceltir. M4 JBH'de medyan
   ν = 9.1 verir; ağır kuyruğu 100 denemenin 71'inde bulur (JH'de 98).
3. **Ağır kuyruk M2'yi bozmaz.** JH'de q kapsaması 94 / 100'dür. Gauss olabilirlik t5 gürültüsünün fazla varyansını
   `r_scale` ile taşır (medyan 1.64; beklenen 5/3).
4. **M4'ün yanlış alarm oranı korunur.** Sapma varken de M4 Gauss beyaz gürültüde ağır kuyruk bulmaz (JB 3 / 100).

## Kullanım

1. M3'ü BLS artıklarına uygulamadan önce dinamik model hatasını değerlendir. Modellenmemiş süreç gürültüsü varken M3
   sonucu ölçüm sapmasının üst sınırıdır, kestirimi değildir.
2. Ölçümde sapma olabilecekse M2'nin q kestirimini süreç gürültüsünün üst sınırı olarak oku.
3. M4'ün ν kestirimini sapma varken ağır kuyruğun alt sınırı olarak oku (büyük ν = daha az ağır kuyruk).
4. Hiçbir kestirimi başka bir aracın girdisi yapma. Bu çalışma araçları zincirlemedi.

## Ön-kayıttan sapma

Yoktur. Pilotta (tohum 13) betikte bir hata çıktı ve kapı koşusundan önce düzeltildi: JB ve JBH'de gerçek değerdeki
profil olabilirlik oranı σ_w'yi 0'da tutuyordu. Düzeltilmiş profil σ_w'yi yeniden kestirir; EU M3, C3 hücresinde
aynısını yaptı. Ön-kayıt bu hatayı ve düzeltmeyi yazar. Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum
değişmedi.

## Sınırlar

- Tek yay, tek geometri, yalnız konum türü. Menzil hızı bu çalışmada yok.
- Her kaynağın tek düzeyi var. Karışma, süreç gürültüsü etkisinin istasyon sigmasına oranıyla büyür. İkinci bir q
  düzeyi (D1 seçenek B) koşulmadı; karışmanın hangi q değerinde kaybolduğu BİLİNMİYOR.
- M4'e gerçek q verildi. Gerçek kullanımda q da kestirilir.
- Yalnız sentetik veri (D2 = A). F2 LRO artıklarının kullanımı açık bir sahip kararıdır.

## Değişmeyenler

`src/lunar_od`, korumalı dosyalar, senaryo varsayılanları ve EU M2, M3, M4 modülleri değişmedi. Çalışma yalnız
`main` üzerindeki modülleri okudu.
