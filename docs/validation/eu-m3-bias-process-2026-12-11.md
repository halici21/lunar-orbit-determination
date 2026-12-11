# EU M3: ölçüm sapmasının sigma ve zaman sabiti kestirimi — sonuçlar (2026-12-11)

Ön-kayıt: [`eu_m3_bias_process_predeclaration.json`](../../studies/phase17/configs/eu_m3_bias_process_predeclaration.json)
(taslak `6c8f0ff`, sahip onayı `de757ba`, kapsam B; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m3_bias_process.py`. Değerler:
[`eu_m3_bias_process.json`](../../studies/phase17/results/eu_m3_bias_process.json)
(provenance: `b18da93`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M3. Yalnız sentetik Level-0 verisi; LRO verisi
okunmadı.

## Özet

Soru: Zamanda korelasyonlu bir ölçüm hatasının sigması ve zaman sabiti τ, bitmiş bir yığın çözümün artıklarından
yörünge kovaryansını tutarlı yapacak kadar iyi kestirilir mi?

Model: gürültü = sapma (Ornstein-Uhlenbeck, σ_b ve τ) + beyaz gürültü (σ_w). Birim istasyon sigmasıdır. Yöntem
kısıtlı olabilirliktir (REML): ölçümlerin yörüngeye göre türevlerini kullanır. Böylece yörünge çözümünün soğurduğu
sapma hesaba girer. Yay 1 saat, 61 epok ve 3 istasyondur; her hücrede 200 deneme var.

| Hücre | σ_b | τ | σ_w |
|---|---|---|---|
| C1 | 1 | 600 s | 0 |
| C2 | 1 | 1800 s | 0 |
| C3 | 1 | 600 s | 1 |
| C4 | 0 | – | 1 |

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 dürüst aralık, 14 test | **PASS** | %95 aralık gerçeği 184 – 196 kez içerir | ≥ 179 / 200 |
| G2 kestirilen τ ile mevcut ayar, C1, C2, C4, 6 test | **PASS** | ortalama NEES 5.78 – 6.37 | [5.259, 6.800] |
| G3 doğru öneri: beyaz pay bulunur (C3) | **PASS** | 200 ve 200 | ≥ 190 / 200 |
| G3 doğru öneri: yanlış bulgu (C1, C2) | **PASS** | 7 – 10 | ≤ 20 / 200 |
| G4 tek GLS adımı, bütün hücreler, 8 test | **PASS** | ortalama NEES 5.48 – 6.51 | [5.241, 6.822] |

**Hüküm: PASS.** 3600 yığın çözümün hepsi yakınsadı.

## Ortalama NEES (beklenen değer 6)

| Hücre, ölçüm türü | Beyaz ağırlık (varsayılan) | Mevcut ayar, kestirilen τ | GLS adımı | Mevcut ayar, gerçek τ |
|---|---|---|---|---|
| C1 konum | 58.4 | 6.37 | 6.34 | 6.10 |
| C1 menzil hızı | 70.3 | 6.01 | 5.99 | 5.80 |
| C2 konum | 93.5 | 6.11 | 6.13 | 5.92 |
| C2 menzil hızı | 107.8 | 6.18 | 6.24 | 5.92 |
| C3 konum | 68.5 | **14.2** | 6.51 | – |
| C3 menzil hızı | 77.1 | **16.4** | 6.39 | – |
| C4 konum | 5.96 | 5.83 | 5.63 | – |
| C4 menzil hızı | 5.93 | 5.78 | 5.48 | – |

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: türevler olmadan τ aralığı C2 konumda G1 sınırını tutmaz | **SUPPORTED** | 95 / 200 (sınır 179) |
| H2: C3'te mevcut ayar iyimser kalır | **SUPPORTED** | NEES 14.2 ve 16.4 (üst sınır 6.800) |

## Kestirimler (medyan; %10 – %90)

| Hücre | Gerçek τ | REML, konum | REML, menzil hızı | Türevsiz, konum | Türevsiz, menzil hızı |
|---|---|---|---|---|---|
| C1 | 600 s | 589 (451 – 790) | 591 (465 – 748) | 461 | 529 |
| C2 | 1800 s | 1810 (1220 – 2480) | 1730 (1280 – 2430) | 991 | 1510 |
| C3 | 600 s | 566 (383 – 908) | 565 (401 – 850) | – | – |

σ_b medyanı bu hücrelerde 0.98 – 1.00, σ_w medyanı C3'te 0.99 ve 1.00'dir.

## Kullanım

1. Yığın çözümü beyaz ağırlıkla yap. Artıkları ve türevleri istasyon sigmasına böl.
2. `fit_bias_process` çağır.
3. `correlation_time_s` bir değer verirse onu `measurement_correlation_time_s` olarak kullan ve istasyon sigmalarını
   `sigma_bias` ile çarp.
4. `correlation_time_s` None ise `gls_step` çağır. Mevcut ayar beyaz payı temsil edemez.
5. Aralık için `noise_mle.profile_likelihood` kullan. Wald aralığı pilotta kısa kaldı.

## Ön-kayıttan sapma

Yoktur. Kapıdan önceki duman koşusunda (tohum 7, 10 deneme) C2 konum NEES'i 10.4 çıktı. Aynı tohumun 120 ek denemesi
6.35, gerçek τ ile 6.10 verdi; yüksek değer az sayıda denemenin şansıydı.

## Sınırlar

- Kuvvet modeli doğrudur ve istasyon sigmaları bilinir. Kuvvet modeli hatası da korelasyonlu artık üretir; yöntem onu
  sapma sayar.
- Bir çağrıda tek bir τ vardır. τ yay uzunluğuna yaklaşınca tanımlanamaz.
- Kovaryans, kestirilen τ'nun belirsizliğini içermez.
- C4'te sapma yoktur; orada τ anlam taşımaz (%10 – %90 aralığı iki parametreli modelde 3 – 21 s). Menzil hızında bu
  modelin 5 / 200 kestirimi yakınsama testini geçmedi; NEES bunları da içerir.
- Yay, istasyon geometrisi ve ölçüm aralığı tektir. Gerçek LRO artıklarında kullanım ayrı bir sahip kararıdır.

## Değişmeyenler

`estimators.py`, `noise_models.py`, `noise_mle.py`, korumalı dosyalar ve senaryo varsayılanları değişmedi. Sonuç
görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.
