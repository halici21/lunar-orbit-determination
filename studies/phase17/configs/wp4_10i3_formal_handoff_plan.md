# WP4.10-I3 planı — önselsiz yayın aykırı ölçüm maskesi

Durum: **ONAYLANDI (2026-12-13). D0 maliyeti suçladı; K1 = A gereği aşama 2 sahip kararını bekliyor.** Bu belge bir plandır, ön-kayıt değildir. Ön-kayıt, geliştirme
ölçümlerinden sonra ayrı bir taslak olarak gelir ve ikinci bir sahip onayı ister.
Önceki çalışma: [WP4.10-I2 raporu](../reports/wp4_10i2_formal_handoff.md), hüküm `NOT_QUALIFIED`.

## Amaç

WP4.10-I2 iki ayrı sorun bıraktı:

| Kod | Sorun | Kanıt (harcanmış tohumlar, 41010) |
|---|---|---|
| S1 | Devirdeki 0.1 m konum süreç gürültüsü uzun zincirde doğruluğu sınırlar | P9'da G3 üst sınırı 1.376; 0.01 m / 1e-6 m/s ile 0.987 |
| S2 | Önseli olmayan kısa bir yayın sağlam çözümü bazen aykırı ölçümü tutar ya da iyi bileşen atar. Kovaryans bu hatayı göstermez. 0.1 m bu hatayı örter | P11'de 0.01 m ile 2. yay NEES/6 1.61; 1. yay aykırı ölçümsüz 1.02 |

S1'in onarımı (küçük Q) S2'yi açığa çıkarır. Bu yüzden bu paket ikisini birlikte onarır ve yeni tohumlarla sınar.
Bütün kapılar geçmezse `main` değişmez.

## S2'nin bilinen ayrıntıları

- P11'in ilk yayı 24 bileşendir (8 zaman × 3 bileşen); 6 bilinmeyen vardır. P6'nın ilk yayı 32 bileşendir.
- Önselsiz çözüm iki yerde çalışır: ilk yayın yeniden çözümü (`refit_first_arc`) ve önseli düşürülen yay
  (`_without_contradicted_prior`). İkisi de `arc_outliers.outlier_mask` yerel aramasını kullanır.
- Kod belgesi bu aramayı "yerel arama, küresel en küçüğün kanıtı değil" diye tanımlar.
- 1. yay deseni P6 (NEES/6 ortalaması 7.40), P10 ve P12'de (3.94) de vardır. Mekanizmayı yalnız P11'de sınadım.
- Deneme 79'un nedeni BİLİNMİYOR (NEES/6 5.10, 1. yay temiz).

## Aşama 1 — D0 tanısı (harcanmış tohumlar, tahminler koşudan önce commit edilir)

Soru: Yanlış maske bir **arama** hatası mı, yoksa **maliyetin** kendisi mi yanlış maskeyi seçiyor?

1. P11 ve P6'da (taban 41010) ilk yayın yeniden çözümünü iki maskeyle karşılaştırırım: aramanın bulduğu maske ve
   kehanet maskesi (eklenmiş aykırı ölçümler atılmış). Her ikisinin kesik karesel maliyetini yakınsamış çözümde ölçerim.
2. P6, P10 ve P12'de `CLEAN_ARC1` karşı-olgusalını koşarım. Bu, mekanizmanın genel olup olmadığını gösterir.
3. Deneme 79'un 2. yayını ayrıca incelerim (doğrusallaştırma, atılan bileşenlerin bilgi kaybı).

Karar kuralı (sonuçtan önce yazıldı):

| D0 sonucu | Sonraki aday |
|---|---|
| Kehanet maskesinin maliyeti, yanlış maskeli denemelerin çoğunda bulunan maskeninkinden küçük | **C1** (arama onarımı) |
| Maliyet yanlış maskeyi tercih ediyor | **C2** (ilk devri iki yaya ertele); K1'e göre önce sahibe dönerim |

Tahmini süre: 30–60 dakika.

### D0 sonucu (2026-12-13)

Betik: [`wp4_10i3_d0_diagnosis.py`](../scripts/wp4_10i3_d0_diagnosis.py). Tahminleri ve karar kuralını koşudan önce
`6579d91` commit'inde yazdım. Kayıt: [`wp4_10i3_d0_diagnosis.json`](../results/wp4_10i3_d0_diagnosis.json), kaynak
`6579d91`, temiz ağaç. `AS_RUN` dört senaryoda Q tanısının ilk üç yay NEES değerlerini bit bit yeniden üretti.

"Yanlış çözüm", 1. yay yeniden çözümünün NEES/6 değerinin 5'i aşmasıdır. F, kesik karesel kayıptır.

| Senaryo | Yanlış çözüm | F(kehanet) < F(bulunan): arama hatası | Pay | 1. yay temizken 2. yay NEES/6 (`AS_RUN` → `CLEAN_ARC1`) |
|---|---:|---:|---:|---:|
| P11 `position` | 16 / 200 | 7 | 44 % | 1.611 → 1.019 |
| P6 `range_rate` | 21 / 400 | 6 | 29 % | 1.025 → 0.923 |
| P10 (saklı yörünge) | 44 / 400 | 14 | 32 % | 0.953 → 0.895 |
| P12 eliptik | 15 / 200 | 6 | 40 % | 0.830 → 0.800 |

1. **Karar kuralı C1'i vermedi.** Arama hatası payı P11'de %44, P6'da %29'dur; kural ikisinde de %50'nin üstünü ister.
   Ön-kayıtlı "en az %60 arama hatası" tahmini tutmadı.
2. Yanlış çözümlerin çoğunda bulunan nokta, kehanet noktasından **daha düşük** kayıp verir (fark çoğunlukla 1–8).
   Kayıp, aykırı ölçümü tutan çözümü gerçekten tercih eder. Kısa bir yayda aykırı ölçüm, durumun zayıf gözlenen bir
   yönüne kayabilir. O zaman 6 bilinmeyen onu küçük bir maliyetle emer ve veri iki açıklamayı ayıramaz.
3. Kehanet maskesinin incelenmesi sonucu değiştirmedi: ham ve incelenmiş kehanet hemen hep aynı yöndedir. Kehanet
   çözümlerinin hepsi yakınsadı.
4. Mekanizma geneldir: dört senaryoda da 1. yay temizlenince yeniden çözüm NEES/6 ortalaması 1.15'in altına iner
   (P11 3.08 → 0.97, P6 2.26 → 1.15, P10 4.12 → 1.04, P12 3.39 → 1.03).
5. "1. yay kestirici NEES/6 ≤ 1.2" tahmini P6'da tutmadı: temiz 1. yayda 1.541 (8 deneme 5'in üstünde). Bu,
   devredilen yeniden çözüm değil, kestiricinin kendi raporlanan sonucudur (G1 dışı).
6. Deneme 79: P2'de (aykırı ölçüm yok) 2 200 deneme-yayının 1'i 5'i aşar; χ²(6) beklentisi 0.09'dur. Tek olay bir
   karar vermez. Deneme 79'un nedeni BİLİNMİYOR olarak kalır.

Sonuç: S2'nin büyük kısmı arama onarımıyla (C1) giderilemez. Kısa ve önselsiz bir yayın verisi, bazı aykırı ölçümleri
durum hatasından ayıramaz. K1 = A gereği aşama 2'ye geçmeden önce sahibe döndüm.

### D0'dan sonraki seçenekler (sahip kararı)

| Seçenek | İçerik | Bilinen risk |
|---|---|---|
| **C2** ilk devri ertele | İlk iki yayı tek bir önselsiz çözümde birlikte çözerim; ilk devir 2. yaydan sonradır | Raporlanan 2. yay sonucu değişir (I2 K1 kuralı). Etkisi BİLİNMİYOR; harcanmış tohumlarla ölçülmelidir |
| **C3** maske belirsizliği kovaryansı | Önselsiz çözümde, kaybı en iyiye χ² sınırı içinde yakın olan başka maskelerin çözümlerini kovaryansa eklerim | Kendi tasarımımdır; kaynak bulmadım. Kanıt yükü yüksektir |
| **C4** ilk devirde büyük Q | Önselsiz bir çözümden (1. yay ya da düşürülmüş önsel) sonraki devir 0.1 m / 1e-5 m/s kullanır, diğer devirler 0.01 m / 1e-6 m/s | Hatayı onarmaz, yalnız o devirde örter. P11'de 0.1 m ile 2. yay 1.40 idi; pay dardır |
| **C5** kapsamı daralt | `formal` modlar aykırı ölçüm ayıklamasını hata ile reddeder (I2'deki K2 = B). P6, P10, P11, P12 çıkar; yalnız S1 onarılır | Sağlam ayıklama `formal` modlarda kullanılamaz |

## Aşama 2 — Aday geliştirme (harcanmış tohumlar 41008 ve 41010)

**C1, arama onarımı (önerilen, D0 izin verirse).** Yalnız önselsiz çözümde, `outlier_mask` daha çok başlangıç
maskesinden iner: her tek bileşen silmesi, "en kötüyü at" yolu (bugün yalnız yedek olarak çalışır) ve bileşen
sayısı küçükse her ikili silme. En küçük kesik karesel maliyet kazanır. P11'in ilk yayında ikili silme 276 küçük
doğrusal çözümdür. Maliyet fonksiyonu ve 3σ sınırı değişmez.

**C2, ilk devri ertele (yalnız D0 maliyeti suçlarsa).** İlk iki yayı tek bir önselsiz çözümde birlikte çözerim ve
ilk devri 2. yaydan sonra yaparım. Bileşen sayısı yaklaşık iki katına çıkar. Bu, raporlanan 2. yay sonucunu değiştirir
ve WP4.10-I2 K1 kuralına dokunur.

**Q:** Her aday 0.01 m / 1e-6 m/s (1σ) süreç gürültüsü ile koşar (S1).

Geliştirme ölçüleri: P1–P12 (P7 48 deneme), ilk yaydan sonraki en büyük NEES/6, G3 üst sınırı, ve aykırı ölçümler
bilindiğinde ulaşılabilir sınır. Bu tablo ön-kaydın "Geliştirme ölçümleri" bölümüne girer.

## Aşama 3 — Ön-kayıt taslağı (ikinci sahip onayı)

- Yeni tohum tabanı **41100**, bootstrap tohumu **41101**. 2026-12-13 tarihinde bu iki değer depoda hiçbir dosyada
  geçmiyordu. (41012 ve 41013'ü eledim: `docs/figures/benchmark` onları tohum olarak kullanır.) Ön-kayıtta depoyu
  yeniden tararım.
- Yeni saklı yörüngeler: **P13** (`range_rate`, P8 ve P9'dan farklı bir yörünge) ve **P14** (P13 + %3 aykırı ölçüm).
  P13'te ön-kayıttan önce hiçbir çözüm koşmam. P8 ve P9 yeni tohumlarla gerileme senaryosu olarak kalır.
- Kapılar G1–G7 WP4.10-I2'nin kapılarıdır. Hiçbir sınırı değiştirmem.
- Korunan bir hash değişirse (örneğin `scenarios.py`), ön-kayıt bunu sahibe açıkça sorar.

## Aşama 4 — Üretim, testler, doğrulama

1. `src/lunar_od/arc_outliers.py` (C1) ya da `scenarios.py` (C2), ve devirdeki süreç gürültüsü varsayılanı.
2. L0 testi: bir aykırı ölçümün kısa bir doğrusal yayı "yuttuğu" analitik durum. Arama kehanet maskesini bulmalıdır.
   L1 testi: değişmeyen modlar bit bit aynı.
3. `commit`, `pr`, `nightly` kademeleri; aday commit'in dondurulması.
4. Doğrulama koşusu (tahmini 4–6 saat), rapor, hüküm ve birleştirme kararı için sahibe dönüş.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| K1 D0 maliyeti suçlarsa | Dururum; C2'yi ve başka seçenekleri sahibe sunarım | C2 ile doğrudan devam ederim |
| K2 süreç gürültüsü | Aday 0.01 m / 1e-6 m/s ile gelir (S1 ve S2 birlikte) | Q 0.1 m kalır; yalnız S2 onarılır. P9 benzeri G3 kaybı yine beklenir |
| K3 G3 tanımı | Değişmez | G3 yeniden tanımlanır; bu bir gereksinim kararıdır ve ayrı yazılır |

## Sınırlar

- S2'yi harcanmış tohumlarla ve sonuca bakarak buldum. Hükmü yalnız yeni tohumlar ve saklı P13 ile P14 korur.
- C1 hâlâ bir yerel aramadır; daha geniş bir başlangıç kümesi küresel en küçüğü kanıtlamaz.
- Gerçek ve kestirimci aynı kuvvet modelini kullanır. Yalnız sentetik veri vardır.
- PR #161 taslak kalır; bu paket aynı dalda (`f4/formal-handoff-i`) sürer.

## Sahip onayı

Sahip 2026-12-13 tarihinde planı (`70098d4`) onayladı. Yanıtı "Onayla, D0'ı başlat" idi. Soru, üç karar için A seçeneğini
öneriyordu: K1 = A, K2 = A, K3 = A. Bu onay ön-kaydı kapsamaz; ön-kayıt ayrı bir onay ister.
