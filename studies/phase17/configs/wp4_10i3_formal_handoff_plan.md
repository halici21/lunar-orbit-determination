# WP4.10-I3 planı — önselsiz yayın aykırı ölçüm maskesi

Durum: **ONAYLANDI (2026-12-13). Sahip C2'yi, sonra C2-W'yi, sonra C2-T'yi seçti. C2-T iki destek kuralını da geçti (41010 ve 41008, 2026-12-14). Ön-kayıt taslağı yazıldı (2026-12-14): [wp4_10i3_formal_handoff_predeclaration.md](wp4_10i3_formal_handoff_predeclaration.md); sahip 2026-12-14 tarihinde onayladı (K1–K3 = A).** Bu belge bir plandır, ön-kayıt değildir. Ön-kayıt, geliştirme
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

### C2 geliştirme ölçümü (2026-12-13, taban 41010, harcanmış)

Sahip 2026-12-13 tarihinde "C2'yi ölç" yanıtını verdi. Betik:
[`wp4_10i3_c2_development.py`](../scripts/wp4_10i3_c2_development.py). Tahminleri ve destek kuralını koşudan önce
`8b6498c` commit'inde yazdım. Kayıt: [`wp4_10i3_c2_development.json`](../results/wp4_10i3_c2_development.json), kaynak
`b92dea4`, temiz ağaç.

Prototip: 1. ve 2. yayın ölçümleri değişmeden tek bir ölçüm kümesi olur. Toplu kestirici ve üretimdeki ilk yay yeniden
çözümü bu küme üzerinde önselsiz çalışır. İlk devir 3. yaya gider. 2. yay sonucu, ortak çözümün 2. yayın ilk anına
yayılmış durum ve kovaryansıdır. Sonraki her devir üretimdeki M2 devridir, Q 0.01 m / 1e-6 m/s'dir.

Süreç kaydı (tam koşudan önce, duman denemesinde): İlk sürüm iki yayın satırlarını ve geometrisini olduğu gibi birleştirdi.
Ortak çözüm doğru durumdan başlasa da yakınsamadı (maliyet yaklaşık 1e13). Neden: istasyondan sonraki iki sütun, ölçümün
yayın kendi zaman ızgarasındaki sıra numarası ve yay numarasıdır. Ortak geometriyi bütün pencere üzerinde gürültüsüz ürettim;
bu iki sütunu oradan aldım (`b92dea4`). Bu hatanın teşhisinden önce denediğim "sıcak başlangıç" değişikliğini geri aldım;
tam koşu, üretimdeki gibi soğuk başlangıçla yapıldı. Tahminler değişmedi.

| Senaryo | G1 en büyük NEES/6: I2 0.01 m | C2 | G3 üst sınırı: I2 0.01 m | C2 | Başarısız deneme: I2 | C2 |
|---|---:|---:|---:|---:|---:|---:|
| **P11** `position` + aykırı | **1.611** | **1.061** | 0.148 | 0.137 | 0 | 0 |
| P6 aykırı | 1.097 | 1.292 | 0.118 | 0.113 | 0 | 0 |
| P10 saklı + aykırı | 0.953 | 1.044 | 0.768 | 0.568 | 0 | 0 |
| P12 eliptik + aykırı | 0.956 | 0.992 | 0.962 | 0.634 | 0 | 0 |
| **P9** saklı | 0.953 | 1.004 | **0.987** | **0.988** | 0 | 0 |
| P1 `range_rate` | 0.883 | 0.991 | 0.747 | 0.737 | 0 | 0 |
| P2 `position` | 1.005 | 1.008 | 0.358 | 0.358 | 0 | 0 |
| **P3** eliptik | 0.931 | 0.977 | 0.974 | 0.975 | 0 | **2** |
| P4 `two_way_range` | 1.019 | 1.008 | 0.333 | 0.331 | 0 | 0 |
| P5 sapma | 0.906 | 0.973 | 0.555 | 0.542 | 0 | 0 |
| P8 200 km | 0.944 | 1.006 | 0.876 | 0.870 | 0 | 0 |
| P7 28 gün (G3 sınırı 1.5) | 0.917 | 1.008 | 0.979 | 0.971 | 0 | 0 |

G5 (yakınsayan çözüm oranı) her senaryoda 1.00'dır; başarısız denemeler bu orana girmez.

1. **Destek kuralı tutmadı.** G1, G3 ve G5 on iki senaryonun hepsinde geçer. Ama kural "I2'den fazla başarısız deneme
   yok" der; P3'te C2'nin 2 başarısız denemesi var, I2'nin 0. Kural gereği ikinci geliştirme tabanına (41008) geçmedim.
2. **S2 onarıldı.** P11'de 2. yay NEES/6 ortalaması 1.611'den 1.061'e indi. 5'i aşan deneme sayısı 5'ten 1'e indi.
   Tahmin (≤ 1.2) tuttu.
3. **S1 de onarılı kaldı.** P9'da G3 üst sınırı 0.988'dir (0.01 m'lik Q).
4. **3. yaydan sonra C2 ile I2 hemen aynıdır.** Fark P11 dışında en çok 0.072'dir. P11'de C2 daha iyidir (3. yay
   1.22 → 1.01). Tahmin ("0.1 içinde") tuttu.
5. **2. yay artık önselsiz bir çözümdür ve değeri her senaryoda yaklaşık 1'e çıkar** (I2'de 0.79–0.91 idi). P6'da 2. yay
   ortalaması 1.292'dir. Bunun nedeni tek bir denemedir: NEES/6 106. Bu deneme çıkınca ortalama 1.03 olur. Yeni
   tohumlarla iki böyle deneme P6'da sınırı aşabilir. Bu bir risktir.
6. **P3'teki iki başarısız deneme (39 ve 135):** ortak yeniden çözüm `DampingLimit` ile durdu; ölçüm hatası değildir.
   Sonradan yaptığım bir denetim (tahmine bağlı değil, yalnız bu iki deneme): ortak çözüm 1. yayın tek başına toplu
   kestirimiyle başlarsa ikisi de 2 yinelemede yakınsar. Soğuk başlangıçta çözüm aynı en küçük değere (maliyet yaklaşık
   67) ulaşır, ama durma testi geçmeden sönüm sınırına çarpar.

### C2'den sonraki seçenekler (sahip kararı)

| Seçenek | İçerik |
|---|---|
| **C2-W** (önerilen) | C2 + sıcak başlangıç: ortak çözüm 1. yayın tek başına toplu kestiriminden başlar (önsel değil, yalnız başlangıç noktası). Taban 41010'u yeniden ölçerim, sonra 41008'i. İkisi de geçerse ön-kayıt taslağı gelir |
| C2-D | Sönüm sınırının en küçük değere yakın durumunu `map_fit` içinde onarmak. Daha genel, ama üretimdeki çözücüyü değiştirir ve daha çok kanıt ister |
| Dur | C2 burada kalır; C4 ya da C5'e dönülür |

### C2-W geliştirme ölçümü (2026-12-13, taban 41010, harcanmış)

Sahip 2026-12-13 tarihinde "Evet, C2-W'yi ölç" yanıtını verdi. C2-W, ortak çözümü 1. yayın tek başına toplu
kestiriminden başlatır (önsel değil, yalnız başlangıç noktası). Tahminleri ve iki kuralı (41010, sonra 41008) koşudan
önce `4e493bf` commit'inde yazdım. Kayıt: [`wp4_10i3_c2w_41010.json`](../results/wp4_10i3_c2w_41010.json), kaynak
`4e493bf`, temiz ağaç.

1. **41010 kuralı tutmadı.** G1, G3 ve G5 on iki senaryoda geçti. Ama P3'te 1 ve P5'te 1 başarısız deneme var; I2'de 0.
   Kural gereği 41008 aşamasını koşmadım.
2. Sıcak başlangıç C2'nin iki P3 başarısızlığını giderdi, ama başka iki denemede (P3 deneme 73, P5 deneme 47) yeni
   başarısızlık çıktı. Bu denemeler C2'de yakınsamıştı.
3. Diğer bütün değerler C2'ye çok yakın: G3 üst sınırında en büyük fark 0.005, en büyük NEES/6'da 0.014. Tahmin
   ("0.02 içinde") tuttu. P6'daki tek denemelik 2. yay kuyruğu (NEES/6 106) duruyor. Tahmin tuttu.

**Başarısızlıkların nedeni (sonradan tanı, tahmine bağlı değil).** Üç başarısız ortak çözümü inceledim (C2: P3 deneme 39;
C2-W: P3 deneme 73, P5 deneme 47):

| Durum | Yineleme | Reddedilen adım | Maliyet | Azalma (durma sınırı 0.1) |
|---|---:|---:|---:|---:|
| P3 deneme 73, C2-W (başarısız) | 30 | 28 | 65.591 | 0.165 |
| P3 deneme 73, C2 (yakınsadı) | 5 | 1 | 65.571 | 0.029 |
| P5 deneme 47, C2-W (başarısız) | 26 | 26 | 93.729 | 0.139 |
| P5 deneme 47, C2 (yakınsadı) | 2 | 0 | 93.736 | 0.002 |
| P3 deneme 39, C2 (başarısız) | 28 | 26 | 66.658 | 0.136 |

- Başarısız çözüm, yakınsayan çözümle aynı en küçük değerdedir (maliyet farkı ≤ 0.02).
- Düzeltme yönünde adımın binde biri kadar gidince maliyet 0.13'e kadar değişir, yönü de tutarsızdır. Bu, 8 saatlik ortak
  yayda tümleme gürültüsüdür. Çözücü her adımı reddeder; azalma 0.1 sınırının hemen üstünde kalır, sönüm sınırına çarpar.
- Aynı üç denemeyi devir tümleme toleransları 100 kat sıkı iken (`HANDOFF_RTOL_MAX` 1e-11 → 1e-13,
  `HANDOFF_ATOL_MAX` 1e-12 → 1e-14, betik içinde geçici olarak) yeniden koştum. Maliyet gürültüsü ≤ 1e-4'e indi;
  üçü de 2–3 yinelemede olağan durma testiyle (`DECREMENT`) yakınsadı. Süre deneme başına 7–25 s'dir.

### C2-W'den sonraki seçenekler (sahip kararı)

| Seçenek | İçerik |
|---|---|
| **C2-T** (önerilen) | C2 (soğuk başlangıç) + ortak çözümde 100 kat sıkı devir tümleme toleransı (1e-13 / 1e-14). Taban 41010'u yeniden ölçerim; kural aynı. Geçerse 41008 gelir |
| C2-TA | C2-T gibi, ama sıkı tolerans bütün devirlerde kullanılır. Daha basit bir kural, ama süre artar ve sonraki yayların sonuçları da değişir |
| Dur | C4 ya da C5'e dönülür |

Not: 41010 tabanında bu üçüncü geliştirme ölçümü olur. Harcanmış tohumlara uyum riski artar. Hükmü yalnız yeni tohumlar
(41100/41101) ve saklı P13 ile P14 korur.

### C2-T geliştirme ölçümü (2026-12-13/14, tabanlar 41010 ve 41008, harcanmış)

Sahip 2026-12-13 tarihinde "Evet, C2-T'yi ölç" yanıtını verdi. C2-T, C2'dir (soğuk başlangıç). Yalnız ortak önselsiz yeniden
çözüm (1. ve 2. yay) 100 kat sıkı tümleme toleransıyla koşar: `rtol` 1e-13, `atol` 1e-14. Diğer bütün çözümler ve
yaymalar devir toleranslarını korur. Tahminleri ve iki kuralı koşudan önce `1ce791e` commit'inde yazdım.

Süreç kaydı: 41010 koşusu P10'dan sonra bilgisayarın uyku kipine girmesiyle kesildi (2026-12-13 02:31). Koşuyu senaryo
başına ara kayıtlardan sürdürdüm. Sürdürülen koşu ilk üç senaryonun değerlerini aynen okudu. Kayıtlar:
[`wp4_10i3_c2t_41010.json`](../results/wp4_10i3_c2t_41010.json) (kaynak `1ce791e`, temiz ağaç) ve
[`wp4_10i3_c2t_41008.json`](../results/wp4_10i3_c2t_41008.json) (kaynak `e81b603`, temiz ağaç).

**Taban 41010 (on iki senaryo): kural tuttu.** G1, G3 ve G5 on iki senaryonun hepsinde geçti. Başarısız deneme yok
(I2 0.01 m'de de 0). C2'ye göre en büyük fark G3 üst sınırında 0.0006, en büyük NEES/6'da 0.007. Tahmin tuttu:
P3 deneme 39 ve 73 ile P5 deneme 47 yakınsadı. P6'daki tek denemelik 2. yay kuyruğu (NEES/6 106) duruyor.

**Taban 41008 (altı senaryo, 200'er deneme): kural tuttu.**

| Senaryo | C2-T en büyük NEES/6 | C2-T G3 üst sınırı | C2-T başarısız | I2 0.1 m en büyük NEES/6 | I2 0.1 m G3 üst sınırı | I2 0.1 m başarısız |
|---|---:|---:|---:|---:|---:|---:|
| P11 | 1.269 | 0.167 | 0 | 1.025 | 0.179 | 0 |
| P6 | 1.006 | 0.101 | 0 | 1.193 | 0.128 | 0 |
| P12 | 1.028 | 0.631 | 0 | 1.173 | 0.944 | 0 |
| P3 | 1.015 | 0.962 | 0 | 0.971 | 0.996 | 0 |
| P4 | 1.008 | 0.368 | 0 | 0.927 | 0.377 | 0 |
| P5 | 0.990 | 0.488 | 0 | 1.005 | 0.589 | 0 |

G5 altı senaryoda 1.00'dır. C2-T'nin G3 üst sınırı altı senaryonun hepsinde I2 0.1 m'den küçüktür.

**Bulgular.**

1. P11'in 41008 değeri 1.269, 2. yaydan değil 6. yaydan gelir. Tek bir deneme (deneme 8) 6. yayda NEES/6 70.7 verir.
   Bu deneme olmadan 6. yay ortalaması 0.920'dir. 6. yay ortak çözümün dışındadır: üretimdeki 0.01 m Q devridir. Bu
   kuyruğun nedeni BİLİNMİYOR. 2. yayda NEES/6 > 5 olan tek deneme vardır (deneme 191, 5.1).
2. Diğer beş senaryoda 1. yaydan sonra NEES/6 > 5 olan deneme yoktur (en büyük değer 4.1).
3. İki tabanda da tek denemelik kuyruklar görüldü (41010 P6 2. yay; 41008 P11 6. yay). G1 bir ortalamadır. Az denemeli
   bir saklı senaryoda tek bir kuyruk G1'i bozabilir. Bu, ön-kayıt için açık bir risktir.
4. Bu sonuç bir geliştirme ölçümüdür. Harcanmış tohumlarda üç aday denendi (C2, C2-W, C2-T). Hükmü yalnız yeni tohumlar ve
   saklı P13 ile P14 verir.

## Aşama 3 — Ön-kayıt taslağı (ikinci sahip onayı)

Taslak: [wp4_10i3_formal_handoff_predeclaration.md](wp4_10i3_formal_handoff_predeclaration.md) (2026-12-14). Taslak bu
bölümü uygular; saklı P13 yörüngesi 120 km dairesel, 15° eğimdir.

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

### V2 sonucu (2026-12-14, geliştirme, harcanmış tohumlar): V2 (b) P3'te başarısız

Üretim kodu `f044695`, sürücü `eeaf38f`; A1 ve A2 değişiklikleri sonuçtan önce
[değişiklik günlüğüne](../../../docs/assurance/amendment-log.md) yazıldı. V2 koşusu
`wp4_10i3_formal_handoff.py run development --parity-only` ile yapıldı. Sınır 0,05 σ.

| Karşılaştırma | En büyük fark (σ) | Sonuç |
|---|---:|---|
| V2 (a) WP4.10-R S1 / S2 / S3, 3. yaydan sonra | 0,0008 / 0,0002 / 0,030 | geçti |
| V2 (b) C2-T kaydı P5 / P6 / P11 | 0,013 / 0,022 / 0,001 | geçti |
| V2 (b) C2-T kaydı P3 | 0,179 (3. yay; 20 denemenin 14'ü sınırın üstünde) | **başarısız** |

Ön-kayda göre doğrulama koşusu başlamaz; karar sahibindir. 41100 ve 41101 tohumlarıyla hiçbir koşu yapılmadı.

Tanı ([betik](../scripts/wp4_10i3_v2_diagnosis.py),
[sonuç](../results/wp4_10i3_v2_diagnosis.json); P3'ün 4, 6, 9 ve 20. denemeleri):

* Üretim ile C2-T yolu aynı satırları, ağırlıkları ve tasarımı kullanır (tasarım farkı 1e-11 bağıl).
  Aynı başlangıçtan aynı ortak çözümü verirler.
* İki yol farklı noktadan başlar (1. yayın tahmini ya da birleşik pencerenin tahmini). Ortak çözümleri
  1. yay anında yine aynıdır: Mahalanobis farkı 0,0005–0,0009.
* Fark, çözüm devir toleransıyla (rtol 1e-11, atol 1e-12) ileri yayılınca doğar: 2. yayda 0,04–0,33,
  3. yayda 0,54–1,99 (Mahalanobis). 1e-13 / 1e-14 toleransla aynı fark en çok 0,011'dir.
* Aynı çözümün 1e-11 ile 1e-13 yayılımı arasındaki fark 3. yayda 0,37–0,72 Mahalanobis'tir (14–40 mm).
  P3'ün eliptik yörüngesinde ortak çözümün kovaryansı çok incedir. Devir yayılımının tümleme hatası
  bu ince yönün σ'sıyla aynı büyüklüktedir.

Sonuç: aday, devir yayılımında kendi kesinliğinden büyük bir tümleme hatası taşır. Bu bir V2 kusuru değil,
adayın sayısal bir kusurudur. 3. yayın öncül ortalaması denemeye göre 0,4–0,7 σ kayar.

### A3 ve C2-TH yeniden ölçümü (2026-12-14, harcanmış tohumlar)

Sahip 2026-12-14 tarihinde A seçeneğini onayladı ("Evet, sıkılaştır"). Değişikliği sonuçtan önce
[A3](../../../docs/assurance/amendment-log.md) olarak yazdım (`34d3fa9`). Üretim değişikliği `ef23d29`: ortak çözümün
iki yayılımı (2. yay raporu, 3. yay öncülü) 1e-13 / 1e-14 ile tümlenir. Geliştirme betiği C2-TH değişkenini aynı
commit'te aldı; tahminleri koşudan önce yazdım.

C2-TH, C2-T'nin aynısıdır; yalnız devir yayılımı sıkıdır. Kayıtlar:
[`wp4_10i3_c2th_41010.json`](../results/wp4_10i3_c2th_41010.json) ve
[`wp4_10i3_c2th_41008.json`](../results/wp4_10i3_c2th_41008.json) (kaynak `ef23d29`, temiz ağaç; 41010 48 dakika,
41008 24 dakika, 14 işçi).

| Taban | Kural | Başarısız deneme | C2-T'ye göre en büyük değişim (G1, G3 üst sınırı, NEES/6 ortalaması) |
|---|---|---:|---:|
| 41010 (on iki senaryo) | tuttu | 0 | 0,020 |
| 41008 (altı senaryo, 200'er deneme) | tuttu | 0 | 0,014 |

Tahminler tuttu. P3'te 3. yayın NEES/6 ortalaması 0,919'dan 0,910'a indi. P6 (41010, 2. yay) ve P11 (41008,
6. yay, deneme 8) kuyrukları duruyor: 41008 P11 en büyük NEES/6 yine 1,269'dur. Bu kuyruklar devir yayılımından
gelmez.


### V2, A3'ten sonra (2026-12-14, aday `2c62f22`): V2 (b) P3'te yine başarısız

V2 (a) S1 / S2 / S3: 0,0006 / 0,0002 / 0,0082 σ. V2 (b) P5 / P6 / P11: 0,0031 / 0,0292 / 0,0024 σ. V2 (b) P3:
**0,0601 σ** (12. yay, deneme 19; 20 denemenin 2'si sınırın üstünde). 2. ve 3. yaydaki fark 0,0025 σ'ya indi; kalan
fark zincir boyunca büyür. Doğrulama koşusu başlamadı; karar sahibindir.

Keşif (harcanmış tohumlar, P3 deneme 8 ve 19, iki zincirde aynı ayar): bütün devir tümlemeleri 1e-13 ile en büyük
fark 0,0007 / 0,0010 σ; yalnız öncül yayılımları 1e-13 ile 0,0005 / 0,0010 σ; yalnız yay çözümleri 1e-13 ile
0,010 / 0,028 σ; durdurma sınırı 1e-4 σ ile 0,046 / 0,022 σ. Neden: 4. yaydan sonraki öncül yayılımlarının 1e-11
tümleme hatası. [WP3.3](../reports/wp3_3_integrator_certification.md) bunu destekler: DOP853 1e-11 ile eliptik
yörüngede 10 turda 5,6 cm, 1e-13 ile 0,36 mm kapanış hatası verir. 20 denemelik ölçüm betiği:
[`wp4_10i3_v2_late_arcs.py`](../scripts/wp4_10i3_v2_late_arcs.py) (henüz koşmadı).

Kademeler (`2c62f22`, `-n 6`): `commit` geçti (1956), `pr` geçti (1128). `nightly`: 3867 geçti, 5 başarısız. Beşi de
`tests/test_scenarios.py` içindeki yavaş testlerdir ve 2. yayda bir devir öncülü bekler. K1 = A ile 2. yay öncülsüzdür;
bu testler odaklı koşularda yavaş oldukları için atlanmıştı. Testlere üçüncü bir yay ekledim ve devir denetimini 3. yaya
taşıdım (eşik değişmedi); beşi de geçti. Değişen testler G7 kaydında listelenecek.

### A4 ve C2-TA yeniden ölçümü (2026-12-14, harcanmış tohumlar)

Sahip 2026-12-14 tarihinde onayladı ("Evet, hepsini sıkılaştır"). Değişikliği sonuçtan önce
[A4](../../../docs/assurance/amendment-log.md) olarak yazdım (`6bb3531`). Üretim `1e7106d`: zincirdeki her öncül
yayılımı 1e-13 / 1e-14 ile tümlenir; yay çözümleri devir toleranslarını korur. C2-TA, C2-TH'dir; her devir yayılımı
sıkıdır. Kayıtlar: [`wp4_10i3_c2ta_41010.json`](../results/wp4_10i3_c2ta_41010.json),
[`wp4_10i3_c2ta_41008.json`](../results/wp4_10i3_c2ta_41008.json) (kaynak `1e7106d`, temiz ağaç).

| Taban | Kural | Başarısız deneme | C2-TH'ye göre en büyük değişim |
|---|---|---:|---:|
| 41010 (on iki senaryo) | tuttu | 0 | 0,0009 |
| 41008 (altı senaryo, 200'er deneme) | tuttu | 0 | 0,0027 |

Duman denetimi: P3 deneme 19'da üretim ile C2-TA arasındaki en büyük fark 0,060 σ'dan 0,001 σ'ya indi.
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
