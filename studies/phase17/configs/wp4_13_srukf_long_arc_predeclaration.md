# WP4.13 ön-kaydı — SR-UKF'nin uzun yay iyimserliğinin tanısı

Durum: **SAHİP ONAYLADI** (2026-12-12, "Onayla, K1–K4 = A"; onaylanan taslak `44b9d25`). Onay doğrulama koşusundan önce kaydedildi.
Makine kaydı: [wp4_13_srukf_long_arc_predeclaration.json](wp4_13_srukf_long_arc_predeclaration.json).
Dayanak: [WP4.11 raporu](../reports/wp4_11_filter_stress_matrix.md), C6 hücresi; [WP4.12 raporu](../reports/wp4_12_ieks_start.md).

## Soru

Model doğru ve öncül küçükken SR-UKF uzun yaylarda iyimserdir. Bu iyimserliğin nedeni, sigma noktalarının tek tek ve ayrı
integrasyonla yayılması mıdır? Var olan bir seçenek iyimserliği zarar vermeden giderir mi? Çalışma üretim kodunu değiştirmez.

## Bilinen durum

- WP4.11 C6 (24 saat, 20 m öncül): SR-UKF r = 5.4. EKF ve REF tutarlıydı.
- WP4.12: 12 saatlik bütün range-rate yaylarında SR-UKF r ≈ 1.3 oldu; 20 m öncülde de böyleydi.

## Geliştirmede öğrenilenler

Geliştirme tabanı 43001'dir. Hücre başına 24–28 deneme koştum. Betikler commit edilmedi. **Bu sayılar kanıt değildir.**
r = yörünge çerçevesi NEES / 6; beklenen değer 1'dir.

12 saatlik range-rate yayı, 20 m öncül, 28 deneme:

| SR-UKF ayarı | Ortalama r |
|---|---:|
| α = 0.35, tolerans 1e-12 (WP4.11/12 ayarı) | 1.47 |
| karekök yerine standart biçim | 1.50 |
| α = 1; cubature3; cubature5 | 1.62–1.64 |
| α = 0.05 | 1.09 (konum hatası %29 büyük) |
| **STM ile tahmin** (`use_stm_linearization`) | **1.095** |
| tolerans 1e-11; 1e-13; 1e-14 (rtol = atol; üretim varsayılanı rtol 1e-11, atol 1e-12'dir) | 1.64; 1.14; 1.11 |
| EKF | 1.095 |

24 deneme:

| Hücre | SR-UKF 1e-12 | SR-UKF 1e-13 | SR-UKF STM | EKF |
|---|---:|---:|---:|---:|
| 24 sa, range-rate | 4.97 | 1.26 | 0.99 | 0.99 |
| 4 sa, range-rate | 1.20 | 1.20 | 1.20 | 1.20 |
| 4 sa, konum | 0.86 | 0.86 | 0.88 | 0.88 |

**Okuma.** Hata yay uzunluğuyla ve toleransla büyür. Sabit sıkı toleransta sigma yayılımıyla büyümez. STM ile tahmin onu tümüyle
kaldırır. Bir EKF durumundan başlayan tek adım sınaması da aynı yönü gösterdi. Sigma kovaryansı 60 saniye sonra Φ P Φᵀ'ye
0.9998–1.0002 genelleştirilmiş özdeğer içinde uydu. 3 saat sonra, tolerans 1e-12 ve α = 0.05 ile 5000 kata kadar saptı.
1e-13 toleransta 0.94–1.25 içinde kaldı. EKF, STM'yi durumla aynı ODE'de integre eder ve bu hatayı göstermez.

**Varsayım (bu çalışmanın sınadığı):** Her sigma noktası kendi uyarlamalı adımlarıyla integre edilir. İntegrasyon hatası noktadan
noktaya düzgün değişmez ve kovaryansın ince yönlerini bozar. WP4.11'de iyimserlik yalnız en ince iki yöndeydi.

## Kestiriciler

Hepsi karekök biçimidir. Süreç gürültüsü ve uyarlamalı seçenek yoktur. Başlangıç denemenin öncülüdür.

| Kod | Ayar | Rol |
|---|---|---|
| REF | WP4.11'in MAP referansı (A1 ile) | denetim |
| SRUKF_T11 | α = 0.35, tolerans 1e-11 / 1e-12 (üretim varsayılanı) | karşılaştırma |
| SRUKF_T12 | α = 0.35, tolerans 1e-12 | karşılaştırma |
| SRUKF_T13 | α = 0.35, tolerans 1e-13 | aday |
| SRUKF_STM | α = 0.35, tolerans 1e-12, STM ile tahmin | aday |
| EKF | tolerans 1e-12 | karşılaştırma |

## Hücreler

Öncül 20 m, model doğru, beyaz gürültü, adım 60 s. Öncül hız σ'sı konum σ'sının binde biridir (1/s).

| Hücre | Yay | Ölçüm | Yörünge | Rol |
|---|---|---|---|---|
| L12 | 12 sa | range-rate | O1 | uzun yay |
| L24 | 24 sa | range-rate | O1 | uzun yay; mekanizma testleri |
| L12P | 12 sa | konum | O1 | uzun yay, başka ölçüm |
| L12H | 12 sa | range-rate | O4, saklı | uzun yay |
| S4 | 4 sa | range-rate | O1 | zarar denetimi |
| S4P | 4 sa | konum | O1 | zarar denetimi |

O4 bu çalışma için yeni bir saklı yörüngedir: 40 × 250 km, 88° eğim. Yalnız şunlara baktım: 12 saatte 743 gözlem, 36–37 dakikalık
boşluklar, gürültüsüz model artığı 3.8e-3 σ. Üzerinde hiçbir kestirim koşmadım. O3 artık saklı değildir; WP4.12 sonuçlarını açtı.

## Deneme planı

- Hücre başına **300 deneme**. Tohum: `SeedSequence([44002, deneme]).spawn(3)`. Bootstrap tohumu 44003.
- Ortak rastgele sayılar, kıyas epoku (son gözlem) ve gerçek yörünge toleransı (1e-12) WP4.11 ile aynıdır.

## Etiket, kapılar ve hüküm

Etiketler WP4.11'in kuralıdır. Tutarlılık bölgesi [0.80, 1.25]'tir. Düzey, sınır başına tek yanlı 0.05/12'dir (2 aday × 6 hücre).

Her aday için, altı hücrenin **hepsinde**:

| Kapı | Kural |
|---|---|
| G1 tutarlılık | etiket TUTARLI (başarısız deneme ≤ %5 dâhil) |
| G2 doğruluk | RMS konum hatasının REF'e oranı: eşli bootstrap %97.5 üst sınırı ≤ 1.10 |

| Hüküm | Koşul |
|---|---|
| `QUALIFIED_BOTH` | iki aday da geçer |
| `QUALIFIED_STM` | yalnız SRUKF_STM geçer |
| `QUALIFIED_T13` | yalnız SRUKF_T13 geçer |
| `NOT_QUALIFIED` | hiçbiri geçmez |
| `INVALID_SETUP` | bir geçerlilik kontrolü geçmez |

**Mekanizma hükmü** (aday hükmünün yanında ayrıca raporlanır): Üç koşul da sağlanırsa `SUPPORTED`, yoksa `NOT_SUPPORTED`.

- M1: SRUKF_T12, L24'te İYİMSER.
- M2: L24'te deneme başına log NEES sıralıdır: T11 > T12 > T13. İki tek yanlı Wilcoxon işaretli sıra testi, her biri 0.025 düzeyinde.
- M3: L24'te SRUKF_STM'nin ortalama r'si EKF'ninkinden en çok 0.05 ayrılır.

Etiket kuralının benzetimle bulunan davranışı (40 000 tekrar, χ²₆ dağılımı, aday–hücre başına):

| Gerçek r | TUTARLI, N = 300 | İYİMSER, N = 300 | TUTARLI, N = 200 |
|---:|---:|---:|---:|
| 1.00 | 0.9999 | 0 | 0.994 |
| 1.05 | 0.997 | 0 | 0.962 |
| 1.10 | 0.905 | 0 | 0.735 |
| 1.25 | 0.007 | 0.005 | 0.007 |
| 1.40 | 0 | 0.751 | 0 |
| 1.50 | 0 | 0.996 | 0 |

## Geçerlilik kontrolleri

| Kontrol | Kural | Geliştirme değeri |
|---|---|---|
| V0 referans | REF her hücrede TUTARLI | ölçülmedi (WP4.11 C6: 1.01) |
| V1 çözücü | REF çözümlerinin ≥ %99'unda son adım ≤ 0.05 σ | ölçülmedi (WP4.11: %100) |
| V4 model kimliği | gürültüsüz artık gerçek durumda ≤ 0.01 σ | O4 3.8e-3 σ; 24 sa 8.9e-3 σ (WP4.11) |
| V5 tekrar | S4'ün ilk 3 denemesi bit bit aynı | ölçülmedi |

Biri geçmezse hüküm `INVALID_SETUP` olur.

## Önceden yazılan sonuçlar

| Sonuç | Ne yapılır |
|---|---|
| Bir aday geçer | SR-UKF tahmini için ayrı bir üretim iş paketi önerilir. Seçenekler: STM tahmini ya da tolerans için varsayılan, ya da bütün sigma noktalarını ortak adımlı tek bir ODE'de yaymak. Bu çalışma varsayılanı değiştirmez. |
| Mekanizma `SUPPORTED` | WP4.11 C6 ve WP4.12'nin SR-UKF sonuçları bu nedene bağlanır. "IEKS → SR-UKF, STM ile" sonraki bir çalışmanın adayı olur. |
| `NOT_QUALIFIED` | Hiçbir ilaç önerilmez. Mekanizma sonucu sıradaki tanıyı belirler. |

Hipotezler (hükmü değiştirmez):

- **H1:** SRUKF_STM altı hücrenin hepsinde iki kapıyı da geçer.
- **H2:** SRUKF_T13, L24'te TUTARLI olmaz.
- **H3:** SRUKF_T12, L12P'de TUTARLI olmaz (etki ölçüm türüne bağlı değildir).
- **H4:** Mekanizma `SUPPORTED` çıkar.

## Yalnız raporlanan ölçütler

Güncelleme başına r, konum hatası, bileşen başına NIS, süre, SRUKF_T11 etiketleri. Ayrıca her SR-UKF son kovaryansının EKF'ninkine
göre genelleştirilmiş özdeğerleri, deneme başına.

## Uygulama ve maliyet

1. Sahip onayını bu dosyaya ve JSON'a işle, commit et.
2. Sürücüyü `studies/phase17/scripts/` altında yaz; WP4.11'in problem, REF ve puanlama kodunu kullan. `src/` altında değişiklik yapma.
3. Testler yaz: hüküm tablosu, kapılar, mekanizma testleri (bilinen sıralı ve sırasız örnekler).
4. 43001 tabanında az denemeyle dene. Ağacı commit et. 44002 tabanını bir kez koş. Her hücreden sonra ara kayıt yaz.

Tahmini maliyet, geliştirme sürelerinden: bütün hücrelerde deneme başına ~280 s, 8 süreçle ~3 saat. Makine paylaşılırsa daha uzun sürer.
Makine şebekeye bağlı olmalıdır.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| K1 adaylar | SRUKF_STM ve SRUKF_T13 | yalnız SRUKF_STM |
| K2 deneme sayısı | 300 | 200: süre üçte bir azalır; r = 1.05'te TUTARLI gücü 0.962 olur |
| K3 üretim varsayılanı | SRUKF_T11 karşılaştırma olarak koşulur | koşulmaz: süre ~%15 azalır; M2 testi T12 > T13'e iner |
| K4 saklı hücre | L12H hükme girer | yalnız raporlanır |

## Sınırlar

- Tek dönem, iki yörünge, tek istasyon ağı, altı durum, yalnız sentetik ölçüm. LRO verisi ve mühürlü günler okunmaz.
- Yalnız küçük öncül. STM tahmini, büyük öncülün gerektirdiği doğrusal olmayan yayılımı kaldırır. Büyük öncülü WP4.12 kapsar.
- Model doğru, beyaz gürültü, süreç gürültüsü yok.
- Toleranslar m ve m/s birimindeki göreli ve mutlak değerlerdir. Başka bir durum ölçeklemesi sayıları değiştirebilir.
- Hücreler aynı rastgele sayıları kullanır; bağımsız kanıt değildirler.

## Değişiklik kuralı

Onaydan sonraki her tasarım değişikliği önce [amendment-log.md](../../../docs/assurance/amendment-log.md) dosyasına yazılır. Başarısız sonuç
hesaplandığı gibi raporlanır.
