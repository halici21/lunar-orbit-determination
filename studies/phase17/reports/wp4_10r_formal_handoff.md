# WP4.10-R — devir önseli tek bir MAP çözücüsünün içinde

Tarih: 2026-12-10. Dal: `f4/formal-handoff-r`.
Ön-kayıt: [`wp4_10r_formal_handoff_predeclaration.md`](../configs/wp4_10r_formal_handoff_predeclaration.md)
(taslak `1565bd9`, sahip onayı `eb28ffa`: R1 = A, R2 = A, R3 = A).
Önceki çalışma: [WP4.10](wp4_10_formal_handoff.md), hükmü `INVALID_SETUP` olarak kalır.

## Özet

- Hüküm, hesaplandığı gibi: **`QUALIFIED_M2_MAP_QSMALL`**.
- M2 = yörünge çerçevesi önseli + tek MAP çözümü + küçük süreç gürültüsü (0.1 m, 1e-5 m/s).
- M2 üç senaryoda da bütün kapıları geçti. Bu, saklı S3 yörüngesini kapsar.
- M1 (Q yok) ilk adaydı ve S3'te G1'de FAIL verdi: en büyük NEES/6 11.5, sınır 1.5.
- İki değer sınıra çok yakındır: M2'nin S3 G3 değeri 1.0486 (sınır 1.05) ve S1 V0 üst sınırı 1.1492 (sınır 1.15).
- Üretim kodu değişmedi. Üretime alma ayrı bir iş paketidir.

## Koşu

Üç senaryo, senaryo başına 200 deneme ve 12 yay, 4 varyant, tabanlar 41005 ve 41006. V0 senaryo başına 1000 ek deneme
kullandı. Koşu temiz ağaçta `eb28ffa` ile kesintisiz yapıldı ve 2 saat 17 dakika sürdü. Kayıt:
[`wp4_10r_formal_handoff_confirmation.json`](../results/wp4_10r_formal_handoff_confirmation.json) ve aynı adlı `.npz`.
V0, G1, G3 ve G5 değerleri `.npz` dizilerinden ayrı bir hesapla doğrulandı.

## Geçerlilik kontrolleri

| Kontrol | S1 | S2 | S3 | Sınır |
|---|---:|---:|---:|---|
| V0, 1. yay NEES/6 | 1.108 | 0.970 | 1.006 | |
| V0, güven sınırları | 1.067 – **1.1492** | 0.942 – 0.999 | 0.976 – 1.037 | [0.85, 1.15] |
| V1, üretim döngüsü | eşit | eşit | eşit | bit bit |
| V2a, üretim SRIF'i ile fark | 3.3e-4 σ | 2.6e-3 σ | 4.0e-4 σ | 0.05 σ |
| V2b, yeniden başlatma farkı | 1.3e-3 σ | 4.1e-3 σ | 1.7e-3 σ | 0.05 σ |
| V3, A'nın en büyük NEES/6 değeri | 23.3 | 2293 | 4.18 | > 1.5 |

Bütün kontroller PASS. S1'in 1. yayı devir olmadan da yaklaşık %11 (NEES'te) aşırı güvenlidir. V0 burada sınırın hemen
altında geçti. Aynı ölçüm 41004 tabanında 1.058 vermişti. Nedeni BİLİNMİYOR.

## Kapılar

| Kapı (sınır) | M1 S1 | M1 S2 | M1 S3 | M2 S1 | M2 S2 | M2 S3 |
|---|---:|---:|---:|---:|---:|---:|
| G1 en büyük NEES/6 (≤ 1.5) | 1.20 | 1.03 | **11.5 FAIL** | 1.00 | 0.87 | 0.98 |
| G2 ortalama NEES/6 (≥ 0.5) | 1.10 | 0.97 | 3.50 | 0.88 | 0.83 | 0.86 |
| G3 A'ya göre üst sınır (≤ 1.05) | 0.625 | 0.369 | 1.007 | 0.787 | 0.378 | **1.0486** |
| G3 H'ye göre üst sınır (≤ 1.05) | 0.019 | 0.077 | 0.008 | 0.024 | 0.079 | 0.009 |
| G4 birim farkı (≤ 1e-4) | 9.8e-6 | 1.3e-7 | 1.0e-5 | 3.2e-9 | 2.9e-9 | 8.4e-11 |
| G5 en kötü yay yakınsaması (≥ 0.95) | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |

Bütün M1 ve M2 çözümleri en çok 3 yinelemede yakınsadı. Reddedilen adım yoktur.

Medyan RMS konum hatası:

| | A | M1 | M2 | H |
|---|---:|---:|---:|---:|
| S1 (m) | 3.01 | 2.10 | 2.77 | 122 |
| S2 (m) | 265 | 88.4 | 92.5 | 1247 |
| S3 (m) | 1.99 | 1.98 | 1.97 | 256 |

M2, S1 ve S2'de konum hatasını A'ya göre azaltır (geometrik ortalama oranı 0.71 ve 0.33). S3'te kazanç yoktur: oran
1.022'dir. S3'te M2'nin yararı konum hatası değil, tutarlı bir sonsaldır.

## Keşifsel tanı (hükümden sonra, hükmü değiştirmez)

Betik: `studies/phase17/scripts/wp4_10r_exploratory.py`. Soru: M1, S3'te neden aşırı güvenli?

1. Hata rastgele değildir. 200 denemenin ortalama hatası 12. yayda konumda yaklaşık 0.9 σ olur. σ değeri yaklaşık 4 cm'dir.
2. Yayılım, S3'te 1e-12 toleransla devir başına en çok 7.0 mm hata yapar (S1'de 0.16 mm). M1 bu hatayı modellemez.
3. İlk 40 denemeyi 3e-14 toleransla yineledim. Gerçek yörünge, gürültü ve başlangıçlar aynıdır.

| M1, S3, NEES/6 (40 deneme) | 6. yay | 8. yay | 10. yay | 12. yay |
|---|---:|---:|---:|---:|
| tolerans 1e-12 | 1.06 | 1.80 | 4.29 | 10.2 |
| tolerans 3e-14 | 0.97 | 1.03 | 1.11 | 1.14 |

Neden, kestirimcinin entegrasyon hatasıdır. Süreç gürültüsü olmayan bir devir bu hataya karşı korumasızdır. M2'nin küçük
süreç gürültüsü bu hatadan büyüktür ve onu örter.

## Yorum

- WP4.10'daki C3 ve C4 hatası çözücüden geliyordu. Önselin biçimi doğruydu.
- Saklı senaryo gerekliydi. S1 ve S2 tek başına M1'i seçtirirdi.
- A'nın S3'teki kusuru küçüktür (4.18) ve son yaylarda görülür. Kusurun büyüklüğü yörüngeye ve ölçüme bağlıdır.

## Üretime almadan önce gerekenler

1. D3 = A kararı geçerlidir: M2, `formal` ve `sqrt_formal` için varsayılan olur. Bu bir davranış değişikliğidir ve etkilenen
   referans kayıtları sahip onayıyla yenilenir.
2. Bu çalışma 1e-12 tolerans kullandı. Üretim varsayılan toleranslarında Qsmall'ın yeterli olduğu ayrıca gösterilmelidir.
3. Gerçek veri için Qsmall yeterli sayılmaz. Kuvvet modeli hatası burada yoktur.
4. Kapsam altı durumdur. Bias ve K_SRP içeren devirler ayrı tasarım ister.

## Sınırlar

Ön-kayıttaki sınırlar geçerlidir: aynı dinamik, sentetik veri, iki yörünge, tek dönem, 6 ya da 24 saatte bir 2 saatlik yay.
