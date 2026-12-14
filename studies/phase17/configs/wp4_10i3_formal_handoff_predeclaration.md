# WP4.10-I3 ön-kaydı — süreç gürültüsü ve ilk iki yayın ortak çözümü

Durum: **ONAYLANDI (2026-12-14).** Doğrulama koşusu onaydan sonra, dondurulmuş aday commit ile başlar.
Makine kaydı: [wp4_10i3_formal_handoff_predeclaration.json](wp4_10i3_formal_handoff_predeclaration.json).
Plan: [wp4_10i3_formal_handoff_plan.md](wp4_10i3_formal_handoff_plan.md) (sahip onayı 2026-12-13; o onay bu ön-kaydı
kapsamaz). Önceki çalışma: [WP4.10-I2 raporu](../reports/wp4_10i2_formal_handoff.md), hüküm `NOT_QUALIFIED`.

## Amaç

WP4.10-I2'de tek başarısız kapı G3 idi (saklı P9, üst sınır 1.376). Bu paket iki sorunu birlikte onarır ve yeni tohumlarla
yeniden sınar. Bütün kapılar geçmezse `main` değişmez.

## Nedenler

| Kod | Neden | Kanıt (harcanmış tohumlar) |
|---|---|---|
| S1 | Devirdeki 0.1 m konum süreç gürültüsü uzun zincirde doğruluğu sınırlar | P9'da G3 üst sınırı 0.1 m ile 1.376, 0.01 m / 1e-6 m/s ile 0.987 |
| S2 | Önseli olmayan kısa bir yayın sağlam çözümü bazen aykırı ölçümü tutar. Kovaryans bu hatayı göstermez | P11'de 0.01 m ile 2. yay NEES/6 1.61; 1. yay temizken 1.02 |
| D0 | S2'nin çoğu bir arama hatası değildir. Kesik karesel maliyet yanlış maskeyi gerçekten tercih eder | Yanlış çözümlerin yalnız %29–44'ünde daha düşük maliyetli bir maske vardı |
| T | Ortak çözümün maliyeti 8–26 saatlik aralıkta tümleme gürültüsü taşır. Çözücü en küçük noktada her adımı reddeder | Adımın binde biri maliyeti 0.13'e kadar değiştirdi; sıkı toleransla üç başarısız deneme 2–3 yinelemede yakınsadı |

## Geliştirme ölçümleri

41005, 41008 ve 41010 tabanları harcanmıştır. Tablo bir hüküm değildir. Bu tabanlarda üç aday denedim: C2, C2-W, C2-T.
Hücre: ilk yaydan sonraki en büyük NEES/6 deneme ortalaması / G3 üst sınırı (bugünkü devre karşı) / başarısız deneme.
Sınırlar: NEES/6 ≤ 1.5; G3 ≤ 1.05 (P7'de ≤ 1.5).

| Senaryo | I2, 0.01 m (41010) | C2 (41010) | C2-W (41010) | C2-T (41010) | C2-T (41008) | I2, 0.1 m (41008) |
|---|---|---|---|---|---|---|
| P11 `position` + aykırı | 1.61 / 0.148 / 0 | 1.06 / 0.137 / 0 | 1.06 / 0.137 / 0 | 1.06 / 0.137 / 0 | 1.27 / 0.167 / 0 | 1.02 / 0.179 / 0 |
| P6 aykırı ölçüm | 1.10 / 0.118 / 0 | 1.29 / 0.113 / 0 | 1.29 / 0.113 / 0 | 1.29 / 0.113 / 0 | 1.01 / 0.101 / 0 | 1.19 / 0.128 / 0 |
| P10 (P9 + aykırı) | 0.95 / 0.768 / 0 | 1.04 / 0.568 / 0 | 1.05 / 0.569 / 0 | 1.04 / 0.568 / 0 | — | — |
| P12 eliptik + aykırı | 0.96 / 0.962 / 0 | 0.99 / 0.634 / 0 | 0.98 / 0.632 / 0 | 0.99 / 0.633 / 0 | 1.03 / 0.631 / 0 | 1.17 / 0.944 / 0 |
| P9 | 0.95 / 0.987 / 0 | 1.00 / 0.988 / 0 | 1.00 / 0.988 / 0 | 1.00 / 0.988 / 0 | — | — |
| P1 `range_rate` | 0.88 / 0.747 / 0 | 0.99 / 0.737 / 0 | 0.99 / 0.737 / 0 | 0.99 / 0.738 / 0 | — | — |
| P2 `position` | 1.00 / 0.358 / 0 | 1.01 / 0.358 / 0 | 1.01 / 0.358 / 0 | 1.01 / 0.358 / 0 | — | — |
| P3 eliptik | 0.93 / 0.974 / 0 | 0.98 / 0.975 / **2** | 0.97 / 0.975 / **1** | 0.97 / 0.974 / 0 | 1.01 / 0.962 / 0 | 0.97 / 0.996 / 0 |
| P4 `two_way_range` | 1.02 / 0.333 / 0 | 1.01 / 0.331 / 0 | 1.01 / 0.331 / 0 | 1.01 / 0.331 / 0 | 1.01 / 0.368 / 0 | 0.93 / 0.377 / 0 |
| P5 ölçüm sapması | 0.91 / 0.555 / 0 | 0.97 / 0.542 / 0 | 0.97 / 0.547 / **1** | 0.97 / 0.542 / 0 | 0.99 / 0.488 / 0 | 1.00 / 0.589 / 0 |
| P8 200 km | 0.94 / 0.876 / 0 | 1.01 / 0.870 / 0 | 1.01 / 0.869 / 0 | 1.01 / 0.870 / 0 | — | — |
| P7 112 yay | 0.92 / 0.979 / 0 | 1.01 / 0.971 / 0 | 1.01 / 0.971 / 0 | 1.01 / 0.971 / 0 | — | — |

Kayıtlar: [`wp4_10i3_c2_development.json`](../results/wp4_10i3_c2_development.json),
[`wp4_10i3_c2w_41010.json`](../results/wp4_10i3_c2w_41010.json),
[`wp4_10i3_c2t_41010.json`](../results/wp4_10i3_c2t_41010.json),
[`wp4_10i3_c2t_41008.json`](../results/wp4_10i3_c2t_41008.json). Ayrıntılar planın "Aşama 2" bölümündedir.

**Kalan tek denemelik kuyruklar.** C2-T'de birkaç deneme hâlâ aşırı güvenlidir:

- 41010 P6: 2. yayda NEES/6 106, 81.8 ve 50.8 olan üç deneme. 2. yay ortak çözümün içindedir.
- 41008 P11: 8 numaralı denemede 6. yay NEES/6 70.7. Bu yayın önseli düşürüldü ve önselsiz tek yay çözümü hiçbir bileşeni
  atmadı. Bu yol, ortak çözümün dışındadır (K3).

G1 bir deneme ortalamasıdır. Geliştirme denemelerini yeniden örnekledim (4000 çekiş, `default_rng(20261214)`, 41010 ve
41008 kayıtları birlikte). G1'in geçme payı:

| Senaryo | WP4.10-I2 deneme sayısı | Pay | Önerilen deneme sayısı (K2 = A) | Pay |
|---|---:|---:|---:|---:|
| P6 | 400 | 0.845 | 800 | 0.953 |
| P11 | 200 | 0.909 | 400 | 0.982 |

Kaydı olan diğer senaryoların hepsinde pay 1.000'dir. P13 ve P14 için kayıt yoktur. Vekil P9 ve P10'da pay 1.000'dir.

## Üretim değişikliği

| Dosya | Değişiklik |
|---|---|
| `src/lunar_od/arc_handoff.py` | Varsayılan süreç gürültüsü 0.1 m / 1e-5 m/s yerine 0.01 m / 1e-6 m/s. Yeni sabitler `JOINT_FIT_RTOL` = 1e-13, `JOINT_FIT_ATOL` = 1e-14. Yeni işlev `refit_first_arcs`. `HANDOFF_MODEL` `orbit_frame_map/3` olur |
| `src/lunar_od/arc_join.py` (yeni) | `join_arcs`: iki yayın zaman ızgarasını, geçiş geometrisini ve örnek dizinlerini tek bir `HandoffArc` içinde birleştirir |
| `src/lunar_od/scenarios.py` | Toplu `formal` modlarda ortak çözüm, 1. yayın yeniden çözümünün yerine geçer |

Davranış kuralları:

1. **Ortak çözüm:** Zincirde en az iki yay varsa kod 1. ve 2. yayın ölçümlerini önselsiz, tek bir sağlam çözümde çözer.
   Çözüm 1. yayın ilk anındadır ve 1. yay kestiricisinin sonucundan başlar. Maliyet ve maske araması WP4.10-I2'deki
   gibidir.
2. **Koşul:** Birleşik yayda bilinmeyen başına en az iki ölçüm bileşeni olmalıdır. Yoksa WP4.10-I2 yolu kalır: 1. yay tek
   başına yeniden çözülür, 2. yaya olağan devir yapılır.
3. **Tümleme:** Yalnız ortak çözüm `rtol` 1e-13 ve `atol` 1e-14 ile tümlenir. Diğer bütün çözümler ve yaymalar
   `handoff_tolerances()` değerlerini korur.
4. **Hata:** Ortak çözüm yakınsamazsa kod yay numaralarıyla `ArcHandoffError` verir.
5. **2. yay raporu (K1):** 2. yay, ortak çözümün kendi ilk anına yayılmış hâlini ve yayılmış kovaryansını raporlar. Süreç
   gürültüsü eklenmez, çünkü 2. yay çözümün içindedir. `termination_detail` değeri `JOINT_FIT_WITH_ARC_1` olur.
6. **3. yaya devir:** Ortak çözüm 1. yayın ilk anından 3. yayın ilk anına yayılır. Süreç gürültüsü bir kez eklenir.
   Geliştirme koşuları da böyle yaptı.
7. **Değişmeyenler:** `cold`, `hot`, bütün UKF modları, `estimators.py` ve `filters.py` değişmez. Raporlanan 1. yay
   sonucu kestiricinin sonucudur (WP4.10-I2 K1). Önsel denetimi ve düşürülen önselden sonraki önselsiz tek yay çözümü
   (3. yaydan sonra) WP4.10-I2'deki gibi kalır (K3).

Kaynak: kesik karesel kayıp için Hinich ve Talwar (1975), DOI 10.1080/01621459.1975.10480271 (WP4.10-I2'deki gibi).
Ortak çözüm ve sıkı tolerans bu projenin tasarımıdır. Dış kaynak bulmadım.

## Doğrulama koşusu

Taban commit, aday dondurulmadan önce bu dala alınan `main` commit'idir. Taslak günü `main` `f00aaa9` idi. Yeni tohum
tabanı **41100**, bootstrap tohumu **41101**. 2026-12-14 tarihinde iki değer depoda hiçbir yerde tohum olarak geçmiyordu.

| Kod | İçerik | Deneme |
|---|---|---:|
| P1–P5 | WP4.10-I2 ile aynı | 5 × 200 |
| P6 | `range_rate` + %3 aykırı ölçüm | 800 (K2 = B: 400) |
| P7 | 112 yay, BLS-LM | 100 |
| P8 | 200 km yörünge; harcanmış | 200 |
| P9 | WP4.10-I2'nin saklı yörüngesi; artık harcanmış | 200 |
| P10 | P9 + %3 aykırı ölçüm; harcanmış | 400 |
| P11 | P2 + %3 aykırı ölçüm | 400 (K2 = B: 200) |
| P12 | P3 + %3 aykırı ölçüm | 200 |
| P13 (**saklı**) | `range_rate`, 120 km dairesel, 15° eğim, düğüm boylamı 300°, enlem argümanı 120°, 10 saatte bir yay | 200 |
| P14 (**saklı**) | P13 + %3 aykırı ölçüm | 400 |
| D1, D2 (yalnız tanı) | P4 ve P5 + %3 aykırı ölçüm | 2 × 200 |

P13 yörüngesinde hiçbir çözüm koşmadım. Yalnız gözlem sayısına (yay başına 8–18) ve irtifaya (120.0 km) baktım. Bu
denetimi 15° ve 45° eğimde, gürültü tohumu 0 ile yaptım. Durumu yörünge öğelerinden `MU_MOON_M3S2` ve `R_MOON_M` ile
hesapladım. Aynı yöntem P9'un durumunu 4e-7 m içinde yeniden üretir.

| Kontrol | Kural |
|---|---|
| V1 | NEW ve BASE'in 1. yay kestirimleri her denemede bit bit aynı |
| V2 | (a) Üretim, 3. yaydan sonra WP4.10-R çözücüsü ile 0.05 σ içinde aynı (WP4.10-I2'deki gibi). (b) Üretim, C2-T geliştirme kayıtlarıyla 0.05 σ içinde aynı: taban 41010, P3, P5, P6 ve P11'in ilk 20 denemesi, ilk yaydan sonraki her yay |
| V3 | Bugünkü devir en az bir senaryoda G1 sınırını aşar |

V2 aday dondurulmadan önce koşar. V2 geçmezse doğrulama koşusu başlamaz ve sahibe dönerim. V2 (b) kayıtları yerel ve
git dışıdır (`results/wp4_10i3_c2t_41010`, kaynak `1ce791e`); SHA-256 değerleri makine kaydındadır. Kayıtlar kaybolursa
geliştirme betiğini `1ce791e` commit'inde yeniden koşarım.

Kapılar WP4.10-I ve WP4.10-I2'nin kapılarıdır. Hiçbir sınırı değiştirmedim:

| Kapı | Kural |
|---|---|
| G1 | İlk yaydan sonraki her yayda NEES/6 deneme ortalaması ≤ 1.5 |
| G2 | Bu ortalamaların ortalaması ≥ 0.5 |
| G3 | RMS konum hatası oranı, %95 tek yanlı üst sınır ≤ 1.05; P7'de bugünkü devre göre ≤ 1.5 |
| G4 | Birim değişiminde önsel bilgi farkı ≤ 1e-4. Önseli olan her yayda ölçülür: 3. yaydan sonra, çünkü 2. yayın önseli yoktur |
| G5 | İlk yaydan sonraki her yayda çözümlerin en az %95'i yakınsar |
| G6 | Değişmeyen modlar iki commit'te bit bit aynı |
| G7 | `commit`, `pr` ve `nightly` test kademeleri geçer |

Reddedilen deneme kuralı WP4.10-I2'deki gibidir. Yalnız tanı amaçlı ölçüler: D1, D2, 1. yay NEES, NEES/6 değeri 20'yi aşan
her deneme-yay (deneme ve yay numarasıyla), düşürülen önseller, WP4.10-I2 yoluna dönen ortak çözümler, süre.

Bütün kontroller ve kapılar P1–P14'te geçerse hüküm `QUALIFIED_FOR_PRODUCTION` olur. Saklı P13 ve P14 bu kapsamın
içindedir. Biri geçmezse hüküm `NOT_QUALIFIED` olur ve hiçbir şeyi birleştirmem.

**Bilinen riskler:**

1. G1, P6 ve P11'de tek bir aşırı güvenli deneme yüzünden düşebilir. Yeniden örneklemeyle geçme payı K2 = A ile 0.953 ve
   0.982, K2 = B ile 0.845 ve 0.909'dur.
2. G3, saklı P13'te düşebilir. Kayıt yoktur. En yakın benzer P9'da üst sınır 0.988 idi (sınır 1.05).
3. V2 (b): üretimdeki ortak çözüm 1. yay kestiricisinin sonucundan başlar. Geliştirme betiği ise birleşik pencerenin
   kestirimci sonucundan başladı. Maske araması bu yüzden birkaç denemede başka bir maske bulabilir. V2 bu farkı
   dondurmadan önce ölçer.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| K1 2. yay raporu | 2. yay, ortak çözümü kendi ilk anında raporlar. Geliştirme ölçümleri bunu ölçtü | 2. yay rapor için kendi kestiricisinin sonucunu tutar; yalnız devir ortak çözümü kullanır. Ölçülmedi; bir geliştirme ölçümü daha ister |
| K2 deneme sayısı | P6 800, P11 400 (P14 400). Tek bir deneme G1'i tek başına belirleyemesin. Sınırlar değişmez | WP4.10-I2'nin sayıları: P6 400, P11 200 (P14 400) |
| K3 düşürülen önsel yolu | Ölçüldüğü gibi: düşürülen önselden sonraki önselsiz tek yay çözümü WP4.10-I2'deki gibi kalır. Bu bir bilinen risktir | Önce bir geliştirme turu daha: önseli düşürülen yay da bir sonraki yayla birlikte çözülür. Yeni aday, yeni ölçümler, yeni taslak |

Onay şunları da kapsar:

- `src/lunar_od/scenarios.py` dosyasının bu paket için eklemeli hash yenilemesi. Son hash raporda yer alır.
- Devrin yeni varsayılan süreç gürültüsü: 0.01 m / 1e-6 m/s. WP4.10-R, M2 değişkenini 0.1 m / 1e-5 m/s ile yeterli bulmuştu.
  Bu varsayılan değişir.

## Adımlar

1. Sahip onayı ve üç kararın kaydı.
2. `main` dalının bu dala alınması. `main` 91 commit öndedir. `estimators.py` ve `filters.py` dosyalarını değiştirdi;
   `scenarios.py` dosyasını değiştirmedi.
3. Üretim değişikliği ve testler. L0: `join_arcs` ile birleşen yayın gerçek durumdaki artıkları ve tasarımı, iki yayınkiyle
   tümleme toleransı içinde aynıdır. L0: ortak çözüm gürültüsüz veride gerçek durumu verir. L1: değişmeyen modlar bit bit
   aynı. Değişen her test beklentisi nedeniyle listelenir.
4. Harcanmış tohumlarla V2; aday commit'in dondurulması.
5. `commit`, `pr` ve `nightly` kademeleri.
6. Doğrulama koşusu. Tahmini süre 5–7 saattir (ölçülmemiş tahmin). Bilgisayar koşu boyunca uyanık tutulur.
7. Rapor, hüküm ve birleştirme kararı için sahibe dönüş.

## Sınırlar

- Adayı, harcanmış tabanlarda üç geliştirme turundan sonra seçtim (C2, C2-W, C2-T). Hükmü yalnız yeni tohumlar
  (41100/41101) ile saklı P13 ve P14 korur.
- NEES/6 değeri 50–106 olan tek denemeler gerçek aşırı güven olaylarıdır. G1 bir ortalamadır. Daha çok deneme ortalamayı
  kesinleştirir, kuyruğu onarmaz. Rapor 20'yi aşan her deneme-yayı listeler.
- Ortak çözüm küresel en küçüğün kanıtı değildir. Maske araması bir yerel arama olarak kalır.
- D1 ve D2 için C2-T geliştirme ölçümü yoktur. Sonuçları yalnız tanıdır.
- Gerçek ve kestirimci aynı kuvvet modelini kullanır. Yalnız sentetik veri vardır. LRO verisi ve mühürlü günler okunmaz.
- PR #161 taslak kalır. Bu paket aynı dalda (`f4/formal-handoff-i`) sürer.

## Sahip onayı

Sahip 2026-12-14 tarihinde taslağı (`666f0af`) onayladı. Yanıtı "Onayla (K1–K3 = A)" idi: K1 = A, K2 = A,
K3 = A. Eşikler ve tasarım taslaktaki ile aynıdır. Bundan sonraki her tasarım değişikliği önce
`docs/assurance/amendment-log.md` dosyasına yazılır.
