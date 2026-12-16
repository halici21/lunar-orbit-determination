# WP4.10-I3 — ilk iki yayın ortak çözümü ve küçük süreç gürültüsü

Tarih: 2026-12-16. Dal: `f4/formal-handoff-i3` ([PR #161](https://github.com/halici21/lunar-orbit-determination/pull/161)
dalının devamı). Ön-kayıt: [`wp4_10i3_formal_handoff_predeclaration.md`](../configs/wp4_10i3_formal_handoff_predeclaration.md)
(sahip onayı 2026-12-14: K1 = A, K2 = A, K3 = A). Plan ve geliştirme ölçümleri:
[`wp4_10i3_formal_handoff_plan.md`](../configs/wp4_10i3_formal_handoff_plan.md). Önceki çalışma:
[WP4.10-I2](wp4_10i2_formal_handoff.md), hüküm `NOT_QUALIFIED`.

## Özet

- Hüküm, hesaplandığı gibi: **`QUALIFIED_FOR_PRODUCTION`**. Bütün kontroller ve kapılar P1–P14'te geçti.
  Saklı P13 ve P14 bu kapsamın içindedir.
- G1 (aşırı güven): en büyük ortalama NEES/6 1.197'dir (P11, 2. yay); sınır 1.5.
- G3 (doğruluk): en büyük üst sınır 1.017'dir (saklı P13); sınır 1.05.
- `main`'deki devir aynı koşuda on dört senaryonun on dördünde G1 sınırını aştı (en büyük NEES/6: 9.5 – 508 000).
- Üç tek deneme hâlâ aşırı güvenlidir (NEES/6 25–60). Bu kuyruğun nedeni kapanmadı.
- Hüküm yalnız sentetik veri ve aynı kuvvet modeli için geçerlidir.

## Koşu

Aday `57c1672`, taban `820ea35`; iki ağaç da temizdi. Tohum tabanı 41100, bootstrap tohumu 41101 (ikisi de yeni).
P6'da 800, P10, P11 ve P14'te 400, P7'de 100 deneme ve 112 yay, diğer senaryolarda 200 deneme ve 12 yay. Kayıt:
[`wp4_10i3_formal_handoff_confirmation.json`](../results/wp4_10i3_formal_handoff_confirmation.json) ve aynı adlı `.npz`.

**Süreç kaydı:** Koşu 2026-12-14 18:07'de başladı. Son ara kayıt 18:31'dedir; bilgisayar aynı dakikada uykuya geçti ve
koşu durdu. O ana kadar P1 bitmiş, P2 yarım kalmıştı. Sahip 2026-12-16 tarihinde sürdürmeyi onayladı. Koşuyu aynı
commit, tohum, yorumlayıcı ve işçi sayısıyla (14) sürdürdüm; ara sonuçlara göre hiçbir ayarı değiştirmedim. Sürücü
diskteki 58 deneme parçasını yeniden kullandı. Sürdürmeden önce bu parçaların üçünü yeniden hesapladım: süre kaydı
dışında bit bit aynıydılar. Koşu 2026-12-16 00:39 – 04:48 arasında bitti.

**Bağımsız denetim:** Kapıları `.npz` dizilerinden, sürücünün değerlendirme kodunu kullanmadan yeniden hesapladım.
645 parçanın hepsi kayıttaki dizilerle bit bit aynıdır. G1 değerleri aynıdır. G3 üst sınırları başka bir bootstrap
tohumuyla en çok 0.002 değişti.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır |
|---|---|---|
| V1, 1. yay NEW ile BASE | on dört senaryoda bit bit aynı | bit bit aynı |
| V2 (a), WP4.10-R çözücüsü ile fark | 0.0020 σ | 0.05 σ |
| V2 (b), C2-TA geliştirme kayıtlarıyla fark | 0.0145 σ (P6) | 0.05 σ |
| V3, bugünkü kusur | on dört senaryoda görüldü | en az birinde |
| Reddedilen deneme (P1–P14) | 0 | ≤ %1 |

V2, A2–A4 değişikliklerindeki biçimiyle koştu ([değişiklik kaydı](../../../docs/assurance/amendment-log.md)).

## Kapılar

| Senaryo | Deneme | G1 en büyük NEES/6 (≤ 1.5) | G2 ortalama (≥ 0.5) | G3 BASE oranı / üst sınır (≤ 1.05; P7 ≤ 1.5) | G3 HOT üst sınırı (≤ 1.05) | G4 (≤ 1e-4) | G5 (≥ 0.95) |
|---|---:|---:|---:|---:|---:|---:|---:|
| P1 `range_rate` | 200 | 1.03 | 0.85 | 0.598 / 0.664 | 0.020 | 2.1e-11 | 1.00 |
| P2 `position` | 200 | 1.07 | 0.87 | 0.330 / 0.377 | 0.083 | 1.8e-8 | 1.00 |
| P3 eliptik | 200 | 0.96 | 0.82 | 0.977 / 0.988 | 0.008 | 3.6e-11 | 1.00 |
| P4 `two_way_range` | 200 | 0.98 | 0.85 | 0.293 / 0.343 | 0.033 | 2.9e-8 | 1.00 |
| P5 `global_full` sapma | 200 | 0.99 | 0.85 | 0.484 / 0.546 | 0.010 | 1.7e-11 | 1.00 |
| P6 aykırı ölçüm | 800 | 1.11 | 0.86 | 0.082 / 0.093 | 0.010 | 7.4e-10 | 1.00 |
| P7 28 gün, BLS-LM | 100 | 0.93 | 0.56 | 0.854 / 0.888 | 0.017 | 1.9e-11 | 1.00 |
| P8 200 km (harcanmış) | 200 | 0.96 | 0.84 | 0.778 / 0.825 | 0.004 | 2.0e-11 | 1.00 |
| P9 (harcanmış) | 200 | 1.05 | 0.86 | 0.959 / 0.988 | 0.015 | 8.5e-13 | 1.00 |
| P10 P9 + aykırı ölçüm | 400 | 1.06 | 0.87 | 0.531 / 0.577 | 0.008 | 1.2e-10 | 1.00 |
| P11 `position` + aykırı ölçüm | 400 | 1.20 | 0.89 | 0.124 / 0.139 | 0.042 | 1.6e-8 | 1.00 |
| P12 eliptik + aykırı ölçüm | 200 | 1.01 | 0.83 | 0.616 / 0.679 | 0.006 | 1.6e-10 | 1.00 |
| **P13 saklı yörünge** | 200 | 0.98 | 0.86 | 1.003 / 1.017 | 0.011 | 2.6e-12 | 1.00 |
| **P14 saklı + aykırı ölçüm** | 400 | 1.05 | 0.89 | 0.617 / 0.663 | 0.006 | 2.9e-12 | 1.00 |

Her senaryoda en büyük NEES/6 2. yaydadır. Başarısız deneme 0'dır. Bütün zincirler ortak çözümü kullandı; hiçbiri
WP4.10-I2 yoluna dönmedi. Önsel denetimi P6'da bir, P10'da bir ve P11'de bir denemede önsel düşürdü.

**G6 PASS:** değişmeyen modların 14 karşılaştırması bit bit aynıdır.

**G7 PASS** (`a3847a8`, yerel, `-n 8`): `commit` 1957 test, `pr` 1128 test, `nightly` 3873 test; hata 0. Değişen test
beklentileri [`wp4_10i3_formal_handoff_tests.json`](../results/wp4_10i3_formal_handoff_tests.json) içindedir.

## Tanı (kapı dışı)

| Senaryo | Deneme | Reddedilen | G1 en büyük NEES/6 | G3 BASE üst sınırı |
|---|---:|---:|---:|---:|
| D1 `two_way_range` + aykırı ölçüm | 196 | 4 (iki ağaçta da) | 1.05 | 0.219 |
| D2 sapma + aykırı ölçüm | 200 | 0 | 1.22 | 0.070 |

D1'de ret payı %2'dir. Bu, P senaryolarındaki %1 sınırının üstündedir. D1 ve D2 hükme girmez ve nitelikli değildir;
kod bu iki birleşimde uyarı yazmayı sürdürür.

**NEES/6 değeri 20'yi aşan her deneme-yay (NEW):**

| Senaryo | Deneme | Yay | NEES/6 |
|---|---:|---:|---:|
| P6 | 423 | 2 | 24.9 |
| P6 | 423 | 3 | 38.5 |
| P10 | 393 | 5 | 45.7 |
| P11 | 28 | 2 | 60.2 |

Üç denemenin üçü de aykırı ölçüm içeren senaryolardadır. Aykırı ölçümsüz senaryolarda böyle bir deneme yoktur.
Bu denemelerin nedenini ayrıca tanılamadım.

**Süre:** NEW'in deneme başına ortanca süresi on altı senaryoda BASE'ten kısadır (örnek: P1'de 6.5 s ve 12.8 s; P7'de
35.0 s ve 68.2 s). İşçiler aynı anda koştuğu için bu bir hız ölçümü değildir.

## `main` ile birleştirme

Hüküm `57c1672` commit'i içindir. Birleştirme dalı `main` `166348a` commit'ini içerir. `src/lunar_od/scenarios.py`
dosyasını iki taraf da değiştirdi; git dosyayı elle düzeltme olmadan birleştirdi. `main`'in eki `arc_callback`
parametresidir; koşuyu yalnız izler. Adayın diğer üç modülü birebir aynıdır.

Birleşik kodun aynı sonucu verdiğini şöyle sınadım: on altı senaryonun ilk 20 NEW denemesini ve G6'nın değişmeyen
modlarını birleşik ağaçta yeniden koştum. Süre kaydı
dışında bütün diziler hüküm kaydıyla bit bit aynı çıktı.

Test kademeleri birleşik ağaçta (`4638633`, yerel, sabit `requirements/windows.txt` ortamı):

| Kademe | Geçen | Kalan | Atlanan | Beklenen başarısızlık |
|---|---:|---:|---:|---:|
| `commit` | 2083 | 0 | 13 | 8 |
| `pr` | 1135 | 0 | 8 | 16 |
| `nightly` | 4277 | 0 | 92 | 35 |

Kampanya verisi, Orekit ya da GRGM660PRIM dosyası isteyen testler atlandı.

## Yorum

- WP4.10-I2'yi düşüren P9 kaybı giderildi: üst sınır 1.376'dan 0.988'e indi. Neden, 0.1 m'lik süreç gürültüsüydü.
- Küçük süreç gürültüsünün açtığı P11 kuyruğu ortalamada sınırın altındadır. Ortak çözüm iki yayın ölçümünü birlikte
  kullanır; tek bir kısa yayın yanlış maskeyi seçmesi zorlaşır.
- Saklı P13'te yeni devir konumu iyileştirmedi (oran 1.003). Oradaki kazanç tutarlı kovaryanstır: BASE'in en büyük
  NEES/6 değeri 44.8, NEW'inki 0.98'dir.
- Raporlanan 1. yay bu paketin dışındadır (K1). Kestiricinin kendi sonucudur ve aşırı güvenli olabilir: ortalama NEES/6
  P1'de 10.9, P11'de 6.6'dır. Tutarlı bir ilk yay isteyen kullanıcı 2. yayın raporunu kullanmalıdır.

## Sınırlar

- Adayı harcanmış tohumlarda beş geliştirme turundan sonra seçtim (C2, C2-W, C2-T, C2-TH, C2-TA). Hükmü yalnız yeni
  tohumlar ve saklı P13 ile P14 korur.
- G1 bir deneme ortalamasıdır. Tek bir denemenin güvenli olduğunu göstermez.
- P13, P9 gibi alçak ve dairesel bir yörüngedir. Yüksek yörüngeler ve P3'ten daha basık yörüngeler sınanmadı.
- Gerçek ve kestirimci aynı kuvvet modelini kullanır. Model hatası, renkli gürültü ve gerçek veri kapsam dışıdır.
- LRO verisi ve mühürlü günler okunmadı.
