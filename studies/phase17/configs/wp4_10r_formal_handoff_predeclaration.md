# WP4.10-R ön-kaydı — devir önseli tek bir MAP çözücüsünün içinde

Durum: **ONAYLANDI (2026-12-10).** Doğrulama koşusu bu onaydan sonra başlar.
Makine kaydı: [wp4_10r_formal_handoff_predeclaration.json](wp4_10r_formal_handoff_predeclaration.json).
Betik: `studies/phase17/scripts/wp4_10r_formal_handoff.py`. Çekirdek: `wp4_10r_map_core.py`.
Önceki çalışma: [WP4.10 raporu](../reports/wp4_10_formal_handoff.md). Onun `INVALID_SETUP` hükmü kayıtlı haliyle kalır.

## Amaç

Yörünge çerçevesi önseli tek bir çözücüde tutarlı bir sonsal veriyor mu? Konum hatası bugünkü devirden ve sıcak
başlangıçtan kötü olmamalı. Sonuç, geliştirmenin hiç görmediği bir yörüngede de geçerli olmalı. Bu çalışma üretim
kodunu değiştirmez.

## WP4.10'a göre değişenler

| Konu | WP4.10 | WP4.10-R | Neden |
|---|---|---|---|
| Çözücü | Önsel, kestirimcinin dışında yeniden doğrusallaştırılır | Bilinmeyenler yörünge çerçevesi koordinatlarıdır; önsel maliyeti tam kareseldir | Dış döngü 100 denemenin 27'sinde iki nokta arasında kaldı |
| Adım denetimi | Yok | Adım yalnız gerçek MAP maliyeti düşünce kabul edilir | Döngüyü önler |
| V0 | Katı χ² aralığı, 100 deneme | Eşdeğerlik: güven sınırları [0.85, 1.15] içinde, 1000 deneme | Katı aralık, örnek büyüyünce küçük sapmada da FAIL verir |
| G5 | Bütün yayların ortalaması | Her yay ayrı | Ortalama, 2. yaydaki hatayı gizledi |
| Senaryo | S1, S2 | S1, S2 ve saklı S3 | S1 ve S2 artık geliştirme verisidir |
| Deneme | 100 | 200 | Çözücü hızlıdır |

G1–G4 eşikleri WP4.10 ile aynıdır.

## Önceden bilinenler

41001, 41002 ve 41004 tabanları harcanmıştır. Burada yalnız geliştirme verisidir. Prototip, 41002, 100 deneme,
2–12. yaylardaki en büyük NEES/6 ortalaması:

| Devir | S1 | S2 | Yakınsama |
|---|---:|---:|---:|
| WP4.10 C3 | 1.13 | 6.89 | S2, 2. yay %73 |
| **M1** (Q yok) | 1.13 | 1.05 | %100, en çok 3 yineleme |
| WP4.10 C4 | 0.96 | 2.06 | S2, 2. yay %73 |
| **M2** (Qsmall) | 0.96 | 0.91 | %100, en çok 3 yineleme |

Bu sürücü 41001 tabanında 40 denemeyle koştu. M1 ve M2 iki senaryoda da bütün kapıları geçti.
**S1 ve S2'nin geçmesi bu yüzden beklenir.** Yeni bilgi S3'tür. S3'te hiçbir çözüm koşulmadı. Yalnız yay sayısına (12),
gözlem sayısına (yay başına 8–17) ve en düşük irtifaya (50.2 km) bakıldı.

## Senaryolar

| Kod | Ölçüm | Yörünge | Yay |
|---|---|---|---|
| S1 | `range_rate` | 100 km, dairesel, kutupsal | 6 saatte bir 2 saat |
| S2 | `position` | S1 ile aynı | 6 saatte bir 2 saat |
| S3 (saklı) | `range_rate` | 50 × 300 km, 30° eğim | 24 saatte bir 2 saat |

Deney birimi 12 yaylık bir tohumlu denemedir. Yaylar bağımsız deneme sayılmaz. Bir denemede bütün varyantlar aynı gerçek
yörüngeyi, gürültüyü ve ilk soğuk başlangıcı kullanır. Doğrulama tabanları 41005 (200 deneme) ve 41006'dır (V0, 1000 deneme).

## Varyantlar

| Kod | Devir |
|---|---|
| A | Bugünkü `formal`: üretim tabanı, Q yok |
| M1 | Yörünge çerçevesi önseli, taban yok, Q yok, tek MAP çözümü |
| M2 | M1 + Qsmall (0.1 m, 1e-5 m/s) |
| H | Önsel yok, sıcak başlangıç (doğruluk kıyası) |

## Hüküm kuralı

| Kontrol | Kural |
|---|---|
| V0 | 1. yay NEES/6 ortalamasının iki tek yanlı %95 güven sınırı [0.85, 1.15] içinde |
| V1 | A, `run_batch_arc_sequence` ile bit bit aynı |
| V2a | Önselsiz çalışma çözücüsü, 1. yayda üretim SRIF'i ile 0.05 σ içinde aynı (20 deneme) |
| V2b | Önselden rastgele bir başlangıç aynı çözüme 0.05 σ içinde gider (20 deneme, her devir) |
| V3 | A, G1 sınırını en az bir senaryoda aşar; aşmazsa `DEFECT_NOT_REPRODUCED` |

V0, V1 ya da V2 kapılı bir senaryoda geçmezse hüküm `INVALID_SETUP` olur.

| Kapı | Kural |
|---|---|
| G1 | Her devir yayında (2–12) NEES/6 deneme ortalaması ≤ 1.5 |
| G2 | Bu ortalamaların ortalaması ≥ 0.5 |
| G3 | RMS konum hatası oranı A'ya ve H'ye göre, %95 tek yanlı üst sınır ≤ 1.05 |
| G4 | (m, m/s) ve (km, mm/s) birimlerinde önsel bilgi farkı ≤ 1e-4 |
| G5 | **Her** yayda çözümlerin en az %95'i yakınsar |

Sıra M1, M2'dir. Kapılı her senaryoda bütün kapıları geçen ilk aday `QUALIFIED` olur. Hiçbiri geçmezse hüküm
`NONE_QUALIFIED` olur ve üretim değişmez. Geçiş sonrası üretim değişikliği ayrı bir iş paketidir.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| R1 V0 kuralı | Eşdeğerlik [0.85, 1.15], 1000 deneme | WP4.10'daki katı %99 χ² aralığı |
| R2 saklı senaryo | S3 bir kapıdır; S3 geçmeden aday seçilmez | S3 yalnız raporlanır |
| R3 eski kararlar | D1–D3 = A kalır: G1 sınırı 1.5, Q'suz aday önce, geçen devir varsayılan olur | Yeniden karar verilir |

## Sınırlar

- Gerçek ve kestirimci aynı dinamiği kullanır. Geçiş, kuvvet modeli hatası için kanıt değildir.
- M1 ve M2 ile tutarlılık ölçütü aynı koordinatları kullanır. V0 ölçütü devirsiz sınar; G3 bu koordinatları kullanmaz.
- Yalnız sentetik veri, altı durum, iki yörünge ve tek dönem kapsanır. LRO verisi ve mühürlü günler okunmaz.

## Sahip onayı

Sahip 2026-12-10 tarihinde taslağı (`1565bd9`) onayladı. Yanıtı "Onayla ve koş" idi. Soru, üç karar için A seçeneğini
öneriyordu: R1 = A, R2 = A, R3 = A. Eşikler, aday sırası ve tasarım taslaktaki ile aynıdır. Bundan sonraki her tasarım
değişikliği önce `docs/assurance/amendment-log.md` dosyasına yazılır.
