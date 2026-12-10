# WP4.10 ön-kaydı — yaylar arası kovaryans devri (`formal`, `sqrt_formal`)

Durum: **ONAYLANDI (2026-12-10).** Doğrulama koşusu bu onaydan sonra başlar.
Makine kaydı: [wp4_10_formal_handoff_predeclaration.json](wp4_10_formal_handoff_predeclaration.json).
Betik: `studies/phase17/scripts/wp4_10_formal_handoff.py`. Çekirdek: `wp4_10_handoff_core.py`.

## Amaç

Hangi devir önseli tutarlı bir sonsal verir? Yanıt birimden bağımsız olmalı. Konum hatası bugünkü yoldan ve sıcak
başlangıçtan kötü olmamalı. Bu çalışma üretim kodunu değiştirmez.

## Kusur

1. `_safe_information_from_covariance`, devredilen kovaryansın özdeğerlerini `1e-14 · λ_max` değerinde keser.
   Kesme m ve m/s karışık birimlerde yapılır. Süreç gürültüsü verilmezse kesme etkindir.
2. Asıl neden kesme değildir. Kısa bir yay, yörüngenin dönmesini zayıf gözler. Bu hata Kartezyen bileşenlerde bir
   eğridir. Kartezyen elips yalnız eğrinin teğetidir. Sonraki yay bu elipsi önsel olarak alır ve aşırı güvenli olur.

## Önceden bilinenler

Geliştirme tohumlarının tabanı 41001'dir. Bu tohumlar doğrulamada kullanılmaz.

| Ölçüm (geliştirme, NEES/6 deneme ortalaması) | S1 `range_rate` | S2 `position` |
|---|---|---|
| 1. yay, Kartezyen, 40 deneme | 4792 | 38 |
| 1. yay, yörünge çerçevesi, 40 deneme | 1.12 | 1.08 |
| A (bugünkü taban), yay 2–12 en büyük, 8 deneme | 12.5 | 8238 |
| C3 (yörünge çerçevesi, Q yok), en büyük, 8 deneme | 1.48 | 2.11 |
| C4 (yörünge çerçevesi + Qsmall), en büyük, 8 deneme | 1.14 | 1.26 |

Medyan RMS konum hatası: A 3.63 m ve 315 m; C3 1.99 m ve 127 m; C4 3.01 m ve 120 m.

Geliştirme koşuları tasarımı değiştirdi. JSON dosyasındaki `design_changes_from_development` listesi her değişikliği
ve nedenini verir. G1–G5 eşikleri geliştirme koşularından önce yazıldı ve değişmedi. Olası sonuç kısmen bellidir: C3 ve C4
geçebilir. C3, S2'de G1 sınırına yakındır. C4'ün S1'deki G3 sonucu açıktır.

## Veri kuralı

- Deney birimi bir tohumlu denemedir (12 ardışık yay). Yaylar bağımsız deneme sayılmaz.
- Bir denemede bütün varyantlar aynı gerçek yörüngeyi, gürültüyü ve ilk soğuk başlangıcı kullanır.
- Doğrulama: taban 41002, senaryo başına 100 deneme.
- Yalnız sentetik veri kullanılır. LRO verisi ve mühürlü günler okunmaz.

## Varyantlar

| Kod | Devir |
|---|---|
| A | Bugünkü `formal`: üretim tabanı, Q yok |
| B | Taban yok, dengelenmiş ters, Q yok (kontrol) |
| C1 / C2 | B + Qsmall (0.1 m, 1e-5 m/s) / Qmedium (1 m, 1e-4 m/s) |
| C3 | B, önsel maliyeti yörünge çerçevesi koordinatlarında karesel; Q yok |
| C4 | C3 + Qsmall |
| H | Önsel yok, sıcak başlangıç (doğruluk kıyası) |

## Hüküm kuralı

Geçerlilik: V0 (1. yay tutarlı, %99 χ² aralığı), V1 (A, `run_batch_arc_sequence` ile bit bit aynı), V2 (B'nin ilk
önseli maliyeti `sqrt_formal` ile her yönde %1 içinde aynı). Biri geçmezse hüküm `INVALID_SETUP` olur. A ve B G1 sınırını aşmazsa
hüküm `DEFECT_NOT_REPRODUCED` olur.

| Kapı | Kural |
|---|---|
| G1 | Her devir yayında (2–12) NEES/6 deneme ortalaması ≤ 1.5 |
| G2 | Bu ortalamaların ortalaması ≥ 0.5 |
| G3 | RMS konum hatası oranı A'ya ve H'ye göre, %95 tek yanlı üst sınır ≤ 1.05 |
| G4 | (m, m/s) ve (km, mm/s) birimlerinde önsel bilgi farkı ≤ 1e-4 |
| G5 | Yay çözümlerinin en az %95'i yakınsar |

İki senaryoda bütün kapıları geçen ilk aday seçilir. Sıra D2'dedir. Hiçbiri geçmezse hüküm `NONE_QUALIFIED` olur ve
üretim değişmez.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| D1 G1 sınırı | 1.5 (mühendislik sınırı); katı χ² aralığı yalnız raporlanır | Katı %99 χ² üst sınırı (100 denemede ≈ 1.15) |
| D2 aday sırası | C3, C4, C2, C1 (ayar parametresi olmayan önce) | C4, C3, C2, C1 |
| D3 geçerse varsayılan | Seçilen devir `formal` ve `sqrt_formal` varsayılanı olur | İsteğe bağlı seçenek olur; bugünkü davranış kalır |

## Sınırlar

- Gerçek ve kestirimci aynı dinamiği kullanır. Geçiş, kuvvet modeli hatası için kanıt değildir.
- C3 ve C4 ile tutarlılık ölçütü aynı koordinatları kullanır. V0 ölçütü devirsiz sınar; G3 bu koordinatları kullanmaz.
- Yalnız altı durumlu çözüm, tek yörünge, tek dönem ve 6 saatte bir 2 saatlik yay kapsanır.

## Onaydan sonra güncellenecek kayıtlar

`docs/assurance/vv-program.md` (WP4.10 satırı), `docs/assurance/verification-matrix.csv`, `studies/README.md` ve
sonuç raporu. Onaydan sonraki her tasarım değişikliği önce `docs/assurance/amendment-log.md` dosyasına yazılır.

## Sahip onayı

Sahip 2026-12-10 tarihinde taslağı (`847ccac`) onayladı. Yanıtı "Onayla ve koş" idi. Soru, üç karar için A seçeneğini
öneriyordu: D1 = A, D2 = A, D3 = A. Eşikler, aday sırası ve tasarım taslaktaki ile aynıdır.
