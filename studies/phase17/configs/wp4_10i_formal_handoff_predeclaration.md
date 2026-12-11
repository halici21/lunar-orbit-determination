# WP4.10-I planı ve ön-kaydı — M2 devrini üretime alma

Durum: **ONAYLANDI (2026-12-11).** Doğrulama koşusu bu onaydan sonra, dondurulmuş aday commit ile başlar.
Makine kaydı: [wp4_10i_formal_handoff_predeclaration.json](wp4_10i_formal_handoff_predeclaration.json).
Önceki çalışma: [WP4.10-R raporu](../reports/wp4_10r_formal_handoff.md), hüküm `QUALIFIED_M2_MAP_QSMALL`.
Geliştirme ölçümleri: [wp4_10i_formal_handoff_exploratory.json](../results/wp4_10i_formal_handoff_exploratory.json).

## Amaç

M2, `formal` ve `sqrt_formal` modlarının varsayılan devri olacak (D3 = A). Bu paket M2'yi `src/lunar_od` içine koyar.
Sonra üretimin kendi ayarlarında sınar. Bütün kapılar geçmezse `main` değişmez.

## Neden doğrudan birleştirmiyoruz?

| Konu | WP4.10-R | Üretim |
|---|---|---|
| Tolerans | rtol = atol = 1e-12 | Ayar dosyaları ve masaüstü: rtol 1e-10, atol 1e-11 |
| Yineleme bütçesi | 40 | 10 |
| Ölçüm | `position`, `range_rate` | `two_way_range` da var |
| Çözülen büyüklük | Altı durum | Ölçüm sapması (bias) da var |
| Aykırı ölçüm | Yok | 3σ ile eleme var |
| İlk yay | SRIF | BLS-LM de var |
| Zincir | 12 yay | Masaüstü 28 günlük ön ayarı: 112 yay |

Geliştirme bir sorun gösterdi. rtol 1e-10 iken S3'ün en kötü yayında çözümlerin yalnız %90'ı yakınsamış sayıldı (40
deneme, arşivlenmemiş ön koşu). Kalan düzeltme 0.011–0.018 σ idi. Sınır 0.01 σ'dır. İntegrasyon gürültüsü son adımı engelledi. Çözüm doğruydu, durma
kuralı eksikti.

## Geliştirme ölçümleri

Taban 41005 harcanmıştır. Değerler üretim varsayılanlarıyla alındı (rtol 1e-10, 10 yineleme). P1–P6: 36 deneme.
P7: 18 deneme. "Yeni" M2'dir, "bugün" üretimdeki devirdir. NEES/6, 2. yaydan sonraki en büyük deneme ortalamasıdır.
İdeal değer 1'dir, sınır 1.5'tir.

| Durum | NEES/6 yeni | NEES/6 bugün | Konum RMS yeni (m) | Konum RMS bugün (m) | Oran yeni/bugün (üst sınır) |
|---|---:|---:|---:|---:|---:|
| P1 `range_rate`, SRIF | 1.07 | 26.55 | 2.78 | 3.88 | 0.61 (0.77) |
| P2 `position`, SRIF | 0.86 | 3150 | 90.89 | 322 | 0.30 (0.41) |
| P3 eliptik yörünge, SRIF | 0.92 | 3005 | 2.17 | 2.35 | 0.97 (1.04) |
| P4 `two_way_range` | 1.02 | 15894 | 124 | 191 | 0.37 (0.50) |
| P5 ölçüm sapması | 1.04 | 128 | 2.93 | 5.41 | 0.56 (0.75) |
| P6 aykırı ölçüm | 1.19 | 1519 | 6.26 | 40.98 | 0.21 (0.34) |
| P7 112 yay, BLS-LM | 1.08 | 752 | 0.99 | 0.84 | 1.25 (1.38) |
| P1, BLS-LM, 10 yineleme | 1.07 | 1.39 | 2.59 | 2.09 | 1.31 (1.44) |
| P1, BLS-LM, 200 yineleme | 1.07 | 24.85 | 2.80 | 3.87 | 0.63 (0.79) |
| P3, BLS-LM, 10 yineleme | 0.92 | 3103 | 2.08 | 2.23 | 0.96 (1.03) |

Bu tablodan üç sonuç çıkar:

1. M2 her satırda tutarlıdır ve her yayda yakınsar.
2. Bugünkü devrin belirsizliği birçok satırda kullanılamaz durumdadır.
3. **10 yinelemeli BLS-LM satırlarında M2'nin konum hatası bugünkünden büyüktür.** Bugünkü devir orada
   neredeyse hiç yakınsamaz (%3'ten az). Yayılmış başlangıcın yanında durur. Kuvvet hatası olmayan benzetimde bu durma yarar sağlar. 200 yineleme verince
   bugünkü devir M2'den kötü olur.

## Üretim değişikliği

| Dosya | Değişiklik |
|---|---|
| `src/lunar_od/orbit_frame.py` (yeni) | Yörünge çerçevesi koordinatları, tersi ve kapalı biçimli Jacobian |
| `src/lunar_od/arc_handoff.py` (yeni) | Önsel çarpanı, MAP çözücüsü, yay modeli ve tek giriş işlevi |
| `src/lunar_od/exceptions.py` (yeni) | Temel hata sınıfı ve devir hatası |
| `src/lunar_od/scenarios.py` | Toplu `formal` ve `sqrt_formal` dalları yeni işlevi çağırır; eski karekök devir yolu silinir |
| Örnekler, testler, belgeler | Çağrı yerleri, `docs/adr/0002`, `docs/changelog.md`, destek matrisi, UI belgesi |

Davranış kuralları:

- **Süreç gürültüsü:** `process_noise_covariance=None` toplu modlarda Qsmall demektir (0.1 m, 1e-5 m/s). Verilen matris
  onun yerine geçer. Sıfır matris, gürültü yok demektir. UKF'de `None` bugünkü anlamını korur.
- **Modlar:** `formal` ve `sqrt_formal` aynı işlevi çağırır. İki ad kalır, çünkü kayıtlı senaryo dosyaları onları kullanır.
- **Kestirimci:** Seçilen kestirimci (BLS-LM ya da SRIF) yalnız ilk yayı çözer. Sonraki yayları MAP çözücüsü çözer.
  `formal` modda BLS-LM ile SRIF kıyası bu yüzden yalnız ilk yayı kıyaslar.
- **Durma kuralı:** Adım reddedilirse ve kalan düzeltme 0.1 σ altındaysa çözüm yakınsamıştır. Bu, mevcut HARDEN-D27
  kuralı ve eşiğidir.
- **Hata:** Devredilen kovaryans pozitif tanımlı değilse kod yay numarasıyla hata verir. Taban ve sessiz sıcak başlangıç yoktur.
- **Değişmeyenler:** `cold`, `hot`, UKF'nin bütün modları, `estimators.py`, `filters.py`, ölçüm ve dinamik modülleri.

## Etkilenen kayıtlar

Yavaş testler açıkken iki devir işlevini izledim. Biçimsel mod ya da senaryo koşucusu adı geçen 18 test dosyası koştu.

- **Testler:** `test_scenarios.py` içinde 6, `test_model_profile_transport.py` içinde 2 test yeni yoldan geçer.
  `test_epoch_translation_consistency.py` silinecek işlevi çağırır.
- **Dondurulmuş hash:** Bu taramada toplu `formal` koşusundan gelen dondurulmuş bir değer bulmadım. Harici kampanya
  verisini isteyen testler taramada yoktu. Gece kademesi bir kayıt gösterirse listeler, yenilemek için onayını isterim.
- **Örnek:** `formal_handoff_process_noise_report.py` içindeki Q0 durumu sıfır matris vermelidir.
- **Tez:** `tab:range_rate_ablation` tablosunda iki `formal` BLS-LM satırı bugünkü devirle üretildi. Yeni kod başka sayı
  verir. Tabloyu yeniden koşmak bu paketin dışındadır.

## Doğrulama koşusu

Aynı `run_batch_arc_sequence` çağrısı iki kaynak ağacında koşar: taban `b0af51e` ve aday commit. Gerçek yörünge, yaylar,
gürültü ve ilk başlangıç aynıdır. Yeni tohum tabanı 41008'dir.

| Kod | İçerik | Deneme |
|---|---|---:|
| P1 | `range_rate`, 100 km kutupsal, 12 yay | 200 |
| P2 | `position`, aynı yörünge | 200 |
| P3 | `range_rate`, 50 × 300 km, 30° eğim, 24 saatte bir yay | 200 |
| P4 | `two_way_range` | 200 |
| P5 | `range_rate` + genel ölçüm sapması | 200 |
| P6 | `range_rate` + %3 aykırı ölçüm, 3σ eleme | 200 |
| P7 | 112 yay, BLS-LM: masaüstü "28-Day Stability" düzeni | 100 |
| P8 (**saklı**) | `range_rate`, 200 km dairesel, 60° eğim, 12 saatte bir yay | 200 |

P8'de hiçbir çözüm koşmadım. Yalnız gözlem sayısına (yay başına 5–18) ve en düşük irtifaya (199.9 km) baktım.

| Kontrol | Kural |
|---|---|
| V1 | İki ağacın ilk yay sonucu bit bit aynı |
| V2 | Üretimdeki M2, 1e-12 toleransta WP4.10-R'nin M2'si ile 0.05 σ içinde aynı (S1–S3, 20 deneme) |
| V3 | Bugünkü devir en az bir senaryoda G1 sınırını aşar |

| Kapı | Kural |
|---|---|
| G1 | İlk yaydan sonraki her yayda NEES/6 deneme ortalaması ≤ 1.5 |
| G2 | Bu ortalamaların ortalaması ≥ 0.5 |
| G3 | RMS konum hatası oranı, %95 tek yanlı üst sınır ≤ 1.05: bugünkü devre ve sıcak başlangıca göre. P7'de bugünkü devre göre ≤ 1.5 (karar I3) |
| G4 | Birim değişiminde önsel bilgi farkı ≤ 1e-4 |
| G5 | İlk yaydan sonraki her yayda çözümlerin en az %95'i yakınsar |
| G6 | Değişmeyen modlar iki commit'te bit bit aynı |
| G7 | `commit`, `pr` ve `nightly` test kademeleri geçer; değişen her test iddiası nedeniyle listelenir |

Bütün kontroller ve kapılar geçerse hüküm `QUALIFIED_FOR_PRODUCTION` olur ve PR'ı onayına sunarım. Biri geçmezse hüküm
`NOT_QUALIFIED` olur ve `main` bugünkü haliyle kalır.

**Bilinen risk:** P3, G3 sınırına yakındır. WP4.10-R orada 200 denemeyle 1.0486 ölçtü. Sınırı bu yüzden gevşetmedim.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| I1 kapsam | Bütün toplu ölçüm türleri, ölçüm sapması ve aykırı eleme dahil | Yalnız altı durumlu `position` ve `range_rate`; `formal` modlar diğerlerini hata ile reddeder |
| I2 tolerans | Devir çözümü en gevşek 1e-11 / 1e-12 ile koşar ve sonuç bunu kaydeder | Kullanıcının toleransı aynen kullanılır |
| I3 P7 doğruluğu | Geçerli bir kovaryans karşılığında konum hatasının en çok 1.5 katına çıkmasını kabul et | Sınır 1.05 kalır; geliştirme bunun geçmeyeceğini gösteriyor, yani üretim değişmez |

I2 = A'nın gerekçesi: rtol 1e-9 iken S3'te NEES/6, çözüm tavansız koşunca 5.79 oldu, tavanla 0.92 kaldı.

## Adımlar

1. Sahip onayı ve üç kararın kaydı.
2. Yeni modüller ve L0/L1 testleri, sonra `scenarios.py` bağlantısı ve çağrı yerleri.
3. Harcanmış tohumlarla V2 ve geliştirme koşusu; aday commit'in dondurulması.
4. `commit`, `pr` ve `nightly` kademeleri.
5. Doğrulama koşusu. Tahmini süre 3–4 saattir; her senaryodan sonra ara kayıt yazılır.
6. Rapor, hüküm ve birleştirme kararı için sahibe dönüş.

## Sınırlar

- Gerçek ve kestirimci aynı dinamiği kullanır. Qsmall, kuvvet modeli hatasının modeli değildir.
- Gözlenmeyen istasyon içeren `station_full` sapması bugün de ilk yayda hata verir. Bu paket onu değiştirmez.
- SRP, yayılım profili ve `position` sapmaları yalnız testlerle kapsanır, Monte Carlo ile değil.
- Yalnız sentetik veri vardır. LRO verisi ve mühürlü günler okunmaz.

## Sahip onayı

Sahip 2026-12-11 tarihinde taslağı (`b031fa5`) onayladı. Yanıtı "Onayla ve uygula" idi. Soru, üç karar için A seçeneğini
öneriyordu: I1 = A, I2 = A, I3 = A. Eşikler ve tasarım taslaktaki ile aynıdır. Bundan sonraki her tasarım değişikliği
önce `docs/assurance/amendment-log.md` dosyasına yazılır.
