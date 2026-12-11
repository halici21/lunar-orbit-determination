# WP4.10-I2 planı ve ön-kaydı — M2 devrinin onarımı

Durum: **ONAYLANDI (2026-12-11).** Doğrulama koşusu bu onaydan sonra, dondurulmuş aday commit ile başlar.
Makine kaydı: [wp4_10i2_formal_handoff_predeclaration.json](wp4_10i2_formal_handoff_predeclaration.json).
Önceki çalışma: [WP4.10-I raporu](../reports/wp4_10i_formal_handoff.md), hüküm `NOT_QUALIFIED`.
Geliştirme ölçümleri: [wp4_10i2_exploratory.json](../results/wp4_10i2_exploratory.json).

## Amaç

WP4.10-I'de G1 kapısı P3, P5 ve P6'da düştü. Bu paket nedenleri onarır ve yeni tohumlarla yeniden sınar. Bütün kapılar
geçmezse `main` değişmez.

## Nedenler

| Kod | Neden | Etki |
|---|---|---|
| F1 | Kod, 10 yinelemede duran ilk yay sonucunu yakınsamış gibi devretti | P3 ve P5'te birer deneme |
| F2 | Çözücü, reddedilen bir adımdan sonra sönümü 0'dan 1e-4'e çıkardı. İlk yayın en zayıf yönünün özdeğeri yaklaşık 3e-9'dur. Bu sönüm o yönü dondurdu | İlk yayın yeniden çözümü yakınsamadı |
| F3 | 3σ kuralı ham artığa bakar. Yaklaşık 32 bileşenli bir ilk yayda aykırı ölçüm çözümü kendine çeker ve gizlenir | P6 |
| F4 | Sonraki yay bozuk önsel ile çelişti, ama kod bu çelişkiyi denetlemedi | P6 |
| F5 | 6 bilinmeyene karşı 7 ölçüm varsa maliyet vadisi düz ve eğridir. Tam yakınsayan çözüm burada daha kötüdür | İlk yayı her durumda yeniden çözmek P4'ü bozar (0.93 yerine 3.76) |

F2, WP4.10-I'de yazdığım `arc_handoff.map_fit` işlevinin kusurudur.

## Geliştirme ölçümleri

41005 ve 41008 tabanları harcanmıştır. Tablo bir hüküm değildir. Değer, ilk yaydan sonraki en büyük NEES/6 deneme
ortalamasıdır. İdeal değer 1'dir, sınır 1.5'tir. Satırlarda 200 deneme vardır, P7'de 48.

| Durum | Taban | WP4.10-I kuralları | Onarılmış |
|---|---|---:|---:|
| P1 `range_rate` | 41008 | 0.98 | 0.98 |
| P2 `position` | 41008 | 0.91 | 0.91 |
| P3 eliptik | 41008 | 27.57 | 0.97 |
| P3 eliptik | 41005 | 0.98 | 0.98 |
| P4 `two_way_range` | 41008 | 0.93 | 0.93 |
| P5 ölçüm sapması | 41008 | 12.29 | 1.00 |
| P5 ölçüm sapması | 41005 | 8.27 | 1.01 |
| P6 aykırı ölçüm | 41008 | 1.99 | 1.19 |
| P6 aykırı ölçüm | 41005 | 53.22 | 1.32 |
| P7 112 yay, BLS-LM | 41008 | 1.12 | 1.11 |
| P8 200 km yörünge | 41008 | 0.98 | 0.97 |
| P2 + aykırı ölçüm | 41008 | 3.08 | 1.02 |
| P3 + aykırı ölçüm | 41008 | 22.67 | 1.17 |
| P4 + aykırı ölçüm | 41008 | 7.43 | **1.88** |
| P5 + aykırı ölçüm | 41008 | 154.56 | **1.68** |

P6'da (41008) ortanca konum hatası 6.50 m'den 2.94 m'ye indi. "WP4.10-I kuralları" sütunu eski devir ve ayıklama
kurallarını kullanır. P6 (41008) satırı dışında bu sütunda da sönüm düzeltmesi vardır.

Her parçanın gerekli olduğunu P6'da sınadım:

| Seçenek | Taban 41008 | Taban 41005 |
|---|---:|---:|
| Yalnız ilk yayı yeniden çöz | 2.23 | 2.28 |
| + ortak maliyetli maske, önsel denetimi yok | 2.37 | ölçmedim |
| + önsel denetimi, daha basit maske araması | 1.93 | 1.55 |
| + önsel denetimi, tam maske araması (**öneri**) | 1.19 | 1.32 |
| Aykırı ölçümler biliniyor (ulaşılabilir sınır) | 0.98 | ölçmedim |

İlk yayı yalnız maliyet çok düşerse değiştiren seçeneği eledim. P6'da (41005) 1.51 ve P2 + aykırı ölçümde 1.95 verdi.

## Üretim değişikliği

| Dosya | Değişiklik |
|---|---|
| `src/lunar_od/arc_handoff.py` | Sıfırdan farklı en küçük sönüm 1e-12 olur. İlk yay için önselsiz yeniden çözüm eklenir |
| `src/lunar_od/arc_outliers.py` (yeni) | Ortak maliyetli maske araması ve önsel denetimi |
| `src/lunar_od/scenarios.py` | İkinci yaya ilk yayın yeniden çözümü devredilir |

Davranış kuralları:

1. **İlk yay:** Kod, bilinmeyen başına en az iki ölçüm bileşeni varsa ilk yayı yeniden çözer. Daha az ölçümde kestirimci
   sonucunu devreder. Yeniden çözüm yakınsamazsa kod yay numarasıyla hata verir.
2. **Maske:** Çözüm ve maske tek bir maliyeti azaltır. Tutulan ölçüm artığının karesini, reddedilen ölçüm 9 (3σ) ekler.
   Kaynak: Hinich ve Talwar (1975), DOI 10.1080/01621459.1975.10480271. Künyeyi Crossref'te doğruladım, makaleyi okumadım.
3. **Ret sınırı:** Ret oranı %30'u geçemez. Önsel satırlarıyla birlikte bilinmeyen sayısından en az bir fazla satır kalır.
4. **Önsel denetimi:** Önsel, maliyeti χ²(n) dağılımının 1e-4 noktasından çok artırırsa kod önseli bırakır. Uyarı yazar
   ve sonuca kaydeder. Bunun için de bilinmeyen başına iki bileşen gerekir.
5. Maske araması ve önsel denetimi yalnız `robust_outlier_rejection=True` iken çalışır.
6. `cold`, `hot`, UKF modları, `estimators.py` ve `filters.py` değişmez.

## Doğrulama koşusu

Taban commit, güncel `main` olan `2a21e55`tir. Yeni tohum tabanı 41010'dur, bootstrap tohumu 41011'dir.

| Kod | İçerik | Deneme |
|---|---|---:|
| P1–P5 | WP4.10-I ile aynı | 5 × 200 |
| P6 | `range_rate` + %3 aykırı ölçüm | 400 |
| P7 | 112 yay, BLS-LM | 100 |
| P8 | WP4.10-I'nin saklı yörüngesi; artık harcanmış | 200 |
| P9 (**saklı**) | `range_rate`, 150 km dairesel, 75° eğim, 8 saatte bir yay | 200 |
| P10 (**saklı**) | P9 + %3 aykırı ölçüm | 400 |
| P11 | P2 + %3 aykırı ölçüm | 200 |
| P12 | P3 + %3 aykırı ölçüm | 200 |
| D1, D2 (yalnız tanı) | P4 ve P5 + %3 aykırı ölçüm | 2 × 200 |

P9 yörüngesinde hiçbir çözüm koşmadım. Yalnız gözlem sayısına (yay başına 8–20) ve irtifaya (150.0 km) baktım.

| Kontrol | Kural |
|---|---|
| V1 | İki ağacın raporladığı ilk yay sonucu bit bit aynı |
| V2 | Üretim, WP4.10-R çözücüsü ve bu paketin prototipi ile 0.05 σ içinde aynı (20 deneme, taban 41005) |
| V3 | Bugünkü devir en az bir senaryoda G1 sınırını aşar |

Kapılar WP4.10-I'nin kapılarıdır. Hiçbir sınırı değiştirmedim:

| Kapı | Kural |
|---|---|
| G1 | İlk yaydan sonraki her yayda NEES/6 deneme ortalaması ≤ 1.5 |
| G2 | Bu ortalamaların ortalaması ≥ 0.5 |
| G3 | RMS konum hatası oranı, %95 tek yanlı üst sınır ≤ 1.05; P7'de bugünkü devre göre ≤ 1.5 |
| G4 | Birim değişiminde önsel bilgi farkı ≤ 1e-4 |
| G5 | İlk yaydan sonraki her yayda çözümlerin en az %95'i yakınsar |
| G6 | Değişmeyen modlar iki commit'te bit bit aynı |
| G7 | `commit`, `pr` ve `nightly` test kademeleri geçer |

**Reddedilen deneme (yeni kural):** İlk yay kestirimcisi iki ağaçta da `RankDeficientCovarianceError` verirse denemeyi
sayar ve kapıların dışında tutarım. P1–P12'nin birinde bu sayı %1'i geçerse hüküm `INVALID_SETUP` olur. Başka her hata
başarısız denemedir. Geliştirmede P1–P12 karşılıklarında ret yoktu. P4 + aykırı ölçümde 4, P5 + aykırı ölçümde 1 ret vardı.

Bütün kontroller ve kapılar P1–P12'de geçerse hüküm `QUALIFIED_FOR_PRODUCTION` olur. Biri geçmezse hüküm
`NOT_QUALIFIED` olur ve hiçbir şeyi birleştirmem.

**Bilinen risk:** G1, P6 ve P10'da düşebilir. P6'nın 400 geliştirme denemesini yeniden örnekledim. 400 denemelik
örneklerin %97'si geçti, 200 denemeliklerin %89'u geçti. Bu yüzden bu iki senaryoda 400 deneme var. P10 için geliştirme
ölçümü yoktur.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| K1 ilk yay raporu | Raporlanan ilk yay, kestirimcinin kendi sonucu kalır. Yalnız devredilen sonuç yeniden çözümdür | Yeniden çözüm raporlanan sonucun da yerine geçer. V1 kontrolü o zaman yeniden yazılmalıdır |
| K2 aykırı ölçüm | Bu plandaki maske araması ve önsel denetimi | Aykırı ölçüm işi yapılmaz. `formal` modlar ayıklama isteğini hata ile reddeder. P6, P10, P11 ve P12 plandan çıkar |
| K3 iki zayıf birleşim: `two_way_range` + ayıklama, ölçüm sapması + ayıklama | Çalışır, uyarı yazar, belgede "yeterliliği gösterilmedi" diye durur | `formal` modlar bu iki birleşimi hata ile reddeder |

Onay, `src/lunar_od/scenarios.py` dosyasının bu paket için eklemeli hash yenilemesini de kapsar. Son hash raporda yer alır.

## Adımlar

1. Sahip onayı ve üç kararın kaydı.
2. `main` dalının bu dala alınması. `docs/changelog.md` ve `studies/README.md` çakışır.
3. Üretim değişikliği ve L0/L1 testleri.
4. Harcanmış tohumlarla V2; aday commit'in dondurulması.
5. `commit`, `pr` ve `nightly` kademeleri.
6. Doğrulama koşusu. Tahmini süre 4–6 saattir. WP4.10-I 1500 denemeyle 1 saat 50 dakika sürdü.
7. Rapor, hüküm ve birleştirme kararı için sahibe dönüş.

## Sınırlar

- Onarımı, başarısız bir doğrulamadan sonra ve harcanmış tohumlarla tasarladım. Hükmü yeni tohumlar ve saklı P9 ile P10 korur.
- D1 ve D2'nin G1 sınırını aşmasını bekliyorum.
- Gerçek ve kestirimci aynı kuvvet modelini kullanır. Önsel denetimi bir kuvvet modeli sınaması değildir.
- Yalnız sentetik veri vardır. LRO verisi ve mühürlü günler okunmaz.

## Sahip onayı

Sahip 2026-12-11 tarihinde taslağı (`6a8938e`) onayladı. Yanıtı "Onayla ve uygula" idi. Soru, üç karar için A seçeneğini
öneriyordu: K1 = A, K2 = A, K3 = A. Eşikler ve tasarım taslaktaki ile aynıdır. Bundan sonraki her tasarım değişikliği
önce `docs/assurance/amendment-log.md` dosyasına yazılır.
