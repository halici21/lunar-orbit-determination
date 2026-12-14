# EU M6: bitmiş SR-UKF koşusu için sigma-noktası RTS smoother — sonuçlar (2026-12-11)

Ön-kayıt: [`eu_m6_sigma_point_smoother_predeclaration.json`](../../studies/phase17/configs/eu_m6_sigma_point_smoother_predeclaration.json)
(taslak `4a4bb8b`, sahip onayı `c5a1b93`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m6_sigma_point_smoother.py`. Değerler:
[`eu_m6_sigma_point_smoother.json`](../../studies/phase17/results/eu_m6_sigma_point_smoother.json)
(provenance: `e9061c5`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M6. Yalnız sentetik Level-0 veri kullanıldı;
LRO verisi okunmadı.

## Özet

Soru 1: Bitmiş bir SR-UKF koşusunun smoother çözümü yay boyunca istatistiksel olarak tutarlı mıdır?
Soru 2: Bu smoother, sınanan bir durumda mevcut iteratif EKF smoother'dan (IEKS) daha iyi midir?

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 tutarlılık (9 sınama) | **PASS** | ANEES 5.949 – 6.216 | [5.4512, 6.5809] |
| G2 filtreye göre konum kazancı (9 sınama) | **PASS** | en küçük kazanç 0.098 m; üst sınır −0.079 m | üst sınır < 0 |
| G3 geçerli çıktı | **PASS** | 1200 / 1200 | 1200 / 1200 |

**Hüküm: PASS.** Ön-kayıttaki kullanım kuralı ise **IEKS'i önerilen smoother olarak bırakır**: M6 hiçbir sınamada
IEKS'ten anlamlı ölçüde iyi değildir, beş sınamada anlamlı ölçüde kötüdür. M6 yalnız mevcut bir UKF koşusunun
smoother'ı olarak tanımlanır.

Problem: EU M2 yayı (1 sa, 61 epok, 3 sentetik istasyon), süreç gürültüsü 1e-8 m²/s³; Q ve R bütün kestiricilerde
bilinir. Tohum 20261214, durum başına 400 deneme. `pos200` ve `pos2000`: menzil ve açılar, öncül 200 m ve 2 km.
`rr200`: ayrıca menzil hızı, öncül 200 m.

## Kapı değerleri

Fark sütunları eşli ortalamadır (± 1 standart hata).

| Durum | Epok | M6 ANEES | M6 − filtre, konum (m) | M6 − IEKS, konum (m) |
|---|---|---|---|---|
| pos200 | 0 dk | 6.079 | −0.755 ± 0.037 | **+0.142 ± 0.012** |
| pos200 | 15 dk | 6.162 | −0.474 ± 0.024 | +0.001 ± 0.001 |
| pos200 | 30 dk | 6.097 | −0.298 ± 0.017 | +0.0000 ± 0.0001 |
| pos2000 | 0 dk | 6.216 | −1.128 ± 0.048 | **+0.194 ± 0.015** |
| pos2000 | 15 dk | 6.178 | −0.479 ± 0.025 | +0.001 ± 0.001 |
| pos2000 | 30 dk | 6.098 | −0.298 ± 0.017 | −0.0000 ± 0.0002 |
| rr200 | 0 dk | 5.975 | −1.402 ± 0.037 | **+0.007 ± 0.002** |
| rr200 | 15 dk | 6.097 | −0.257 ± 0.011 | **+0.009 ± 0.002** |
| rr200 | 30 dk | 5.949 | −0.098 ± 0.006 | **+0.007 ± 0.002** |

Kalın değerlerde ortalama − 3.059 standart hata sıfırın üstündedir.

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: ilk epokta IEKS'in konum hatası üç durumda da daha küçüktür | **SUPPORTED** | farklar 0.142, 0.194 ve 0.007 m |
| H2: tek geçişli EKF + RTS ilk epokta üç durumda da G1 aralığının dışındadır | **SUPPORTED** | ANEES 12.1, 62 729 ve 7.33 |

## Yalnız raporlanan kalemler

İlk epokta RMS konum hatası ve ANEES:

| Durum | Filtre | M6 | EKF + RTS | IEKS |
|---|---|---|---|---|
| pos200 | 1.769 m / 5.81 | 0.933 m / 6.08 | 1.099 m / 12.1 | **0.789 m** / 6.01 |
| pos2000 | 2.256 m / 6.30 | 0.990 m / 6.22 | 76.2 m / 62 729 | **0.789 m** / 6.01 |
| rr200 | 1.786 m / 5.95 | 0.247 m / 5.98 | 0.295 m / 7.33 | **0.238 m** / 5.97 |

- **Kütüphanenin varsayılan nokta kuralı** (unscented, α 0.35) ile M6: dokuz ANEES değerinin sekizi G1 aralığındadır.
  `pos200` ilk epok değeri 6.691'dir ve üst sınır 6.581'in üstündedir. G1 bu kural için geçerli değildir.
- **Filtre–smoother tutarlılığı:** |x_filtre − x_smoother| > 3 √(P_filtre − P_smoother) oranı %0.256, %0.270 ve
  %0.277'dir (durum başına 144 000 bileşen). Gauss beklentisi %0.270'tir. Doğru modelde bu denetimin yanlış alarm oranı
  beklendiği gibidir; model hatasını yakalama gücü ölçülmedi.
- M6 − IEKS, en büyük bileşen farkı: medyan 0.46, 0.62 ve 0.25 σ; en büyük 2.36 σ.
- Süre (medyan, 8 süreç birlikte): filtre 1.2 – 1.3 s, M6 ek 0.38 s, IEKS tek başına 0.60 – 0.81 s.
- IEKS 1200 koşunun 1200'ünde yakınsadı.

## Yorum

M6 ile IEKS arasındaki fark ilk epokta toplanır. M6, filtrenin ilk güncellemede 200 m ya da 2 km belirsizlikle yaptığı
yaklaşıklığı devralır; IEKS ise smoother çözümü çevresinde yeniden doğrusallaştırır. Bu bir açıklamadır; ayrı bir
deneyle sınanmadı.

## Ön-kayıttan farklar

- **Uyuşmazlık denetimi genişledi.** Ön-kayıt bir güncellemenin yeniden hesaplanmasını yazar. Uygulama iki güncellemeyi
  hesaplar: ilk güncelleme ve son zaman adımı. Testler, son adımın yanlış nokta kuralını ayırt etmediğini gösterdi
  (fark 1e-8). İlk güncelleme 200 m öncülde ayırt eder (en az 2e-5; sınır 1e-6). Değişiklik kapı koşusundan önce yapıldı ve kapı
  ölçütlerine dokunmaz.
- Kapı, eşik, tohum ve deneme sayısı değişmedi. Koşudan sonra modülde yalnız docstring değişti.

## Sınırlar

- Q, R ve kuvvet modeli doğrudur. Model hatası, veri boşluğu ya da gerçek LRO verisi sınanmadı.
- Yaylar 1 saattir ve sentetik izleme sıktır.
- K_SRP, DMC ve dondurulmuş durumlar desteklenmez; çağrı hata verir.
- Derece 5 cubature kuralının ağırlıkları 4'ten çok durumda negatiftir. Smoother kovaryansı pozitif tanımlı değilse
  çağrı hata verir. Bu kuralın istatistiksel tutarlılığı sınanmadı.

## Değişmeyenler

`filters.py`, `ekf.py`, korumalı dosyalar ve senaryo varsayılanları değişmedi.
