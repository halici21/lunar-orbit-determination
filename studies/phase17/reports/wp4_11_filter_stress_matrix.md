# WP4.11 — filtre zorlama matrisi, gerçek Dünya–Ay geometrisi

Tarih: 2026-12-11. Dal: `f4/wp4-11-stress-matrix`.
Ön-kayıt: [`wp4_11_filter_stress_matrix_predeclaration.md`](../configs/wp4_11_filter_stress_matrix_predeclaration.md)
(taslak `bbe1536`, sahip onayı `3328b74`: K1–K4 = A; değişiklik A1 `e493ce5`, koşudan önce).

## Özet

- Çalışma hükmü, hesaplandığı gibi: **`MATRIX_COMPLETE`**. 15 hücrenin 15'i geçerlidir. Tek bir "filtre PASS" hükmü yoktur.
- Öncül 20 m iken ve model doğruyken 4 saatlik yaylarda bütün temel kestiriciler TUTARLI çıktı. Saklı O2 yörüngesi bunu doğruladı.
- SR-UKF 200 m öncülde bile İYİMSER çıktı (r = 3.9). 2 km'de r = 761 oldu. IEKS aynı hücrelerde TUTARLI kaldı.
- Ortalama NIS bu iyimserliği göstermedi. SR-UKF'nin NIS'i C1, C6 ve C14'te 0.99–1.04 aralığındaydı.
- Renkli gürültü ve aykırı değer bütün temel kestiricileri İYİMSER yaptı (r = 10.5 ve 8.5). Student-t seçeneği r'yi 1.29'a indirdi.
- D1, D2 ve D3 "destekler" çıktı. D4 ve D5 "kararsız" kaldı. H2 hipotezi yanlış çıktı.
- Üretim kodu değişmedi.

## Koşu

Koşu `298028f` commit'inde, temiz ağaçtan, 42002 tabanıyla ve hücre başına 300 denemeyle yapıldı. Tek parça hâlinde bitti:
11:53–15:17, 8 süreç, 3 saat 24 dakika. Kayıt:
[`wp4_11_filter_stress_matrix_confirmation.json`](../results/wp4_11_filter_stress_matrix_confirmation.json) ve aynı adlı `.npz`.
85 etiketin hepsini (70 kestirici çifti ve 15 REF) `.npz` dizilerinden ayrı bir hesapla doğruladım. Fark yoktur.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır | Durum |
|---|---|---|---|
| V0, REF uyumlu hücrelerde | 11 hücrenin 11'inde TUTARLI; r 0.95–1.02 | TUTARLI | PASS |
| V1, REF'in son adımı | her hücrede denemelerin %100'ü ≤ 0.05 σ | ≥ %99 | PASS |
| V2, C9'da doğrusal kuram | NEES 62.87 ± 2.08; beklenen 62.81 | ≤ 3 standart hata | PASS |
| V3, C11'de J2 bilinirse | r = 0.949 (20 deneme) | [0.5, 1.7] | PASS |
| V4, model kimliği | O1 4 sa 4.6e-5 σ; O2 8e-4 σ; 24 sa 8.9e-3 σ | ≤ 0.01 σ | PASS; 24 sa hücresi sınıra yakındır |
| V5, tekrar | bit bit aynı | bit bit | PASS |

V1, REF'in iki başlangıcının aynı yere vardığını sınamaz. Bu oran C3'te 0.51, C14'te 0.70, diğer hücrelerde ≥ 0.997'dir.
REF, C3 ve C14'te gerçek durumdan başlayan çözüme dayanır. Bu yüzden REF bir kestirici değildir.

## Etiketler

Hücredeki sayı r̄'dir (yörünge çerçevesi NEES / 6, beklenen 1). **T** TUTARLI, **İ** İYİMSER, **K** KÖTÜMSER, **Ç** ÇÖZÜLMEDİ,
**S** SAĞLAM DEĞİL (parantezde 300 denemedeki başarısız sayısı). S satırında r̄ yalnız yakınsayan denemelerden gelir.

| Hücre | REF | SRUKF | EKF | IEKS | BLS_LM | NIELSEN | ROBUST | DMC |
|---|---|---|---|---|---|---|---|---|
| C0 merkez, 20 m | 0.95 | T 0.96 | T 0.97 | T 0.95 | T 0.95 | – | T 0.96 | **K 0.43** |
| C1 öncül 200 m | 0.96 | **İ 3.9** | **İ 102** | T 0.96 | T 0.97 | – | – | – |
| C2 öncül 2 km | 0.96 | **İ 761** | **İ 1.3e5** | T 0.96 | **S (237)** 0.97 | **S (102)** 0.98 | – | – |
| C3 öncül 20 km | 0.96 | **İ 2.0e4** | **İ 5.9e8** | **S (63)** 0.97 | **S (283)** 0.77 | **S (279)** 1.11 | – | – |
| C4 konum | 0.96 | T 0.96 | T 0.97 | T 0.96 | T 0.96 | – | – | – |
| C5 konum, 2 km | 0.96 | **İ 1.47** | **İ 12** | T 0.96 | **S (206)** 0.92 | **S (47)** 0.97 | – | – |
| C6 yay 24 sa | 1.01 | **İ 5.4** | T 1.01 | **S (71)** 0.99 | T 1.01 | – | – | – |
| C7 boşluk | 1.00 | T 0.99 | T 1.02 | T 1.00 | T 1.00 | – | – | – |
| C8 boşluk, 2 km | 1.01 | **İ 22** | **İ 1.2e5** | T 1.01 | **S (227)** 1.07 | **S (100)** 1.04 | – | – |
| C9 renkli gürültü | 10.5 | **İ 10.6** | **İ 10.5** | **İ 10.5** | **İ 10.5** | – | – | – |
| C10 aykırı değer | 8.5 | **İ 8.7** | **İ 8.7** | **İ 8.5** | **İ 8.5** | – | **Ç 1.29** | – |
| C11 J2'nin %1'i eksik | 1.7e5 | **İ 1.6e5** | **İ 1.7e5** | **İ 1.7e5** | **İ 1.7e5** | – | – | **İ 6.1** |
| C12 SRP eksik | 467 | **İ 462** | **İ 464** | **İ 467** | **İ 467** | – | – | **K 0.43** |
| C13 merkez, O2 | 1.02 | T 1.03 | T 1.02 | T 1.02 | T 1.02 | – | – | – |
| C14 2 km, O2 | 1.02 | **İ 5.8** | **İ 487** | T 1.02 | **S (122)** 0.98 | T 1.02 | – | – |

Kullanım bölgesi (TUTARLI etiketli hücreler):

| Kestirici | Kullanım bölgesi |
|---|---|
| SR-UKF (α = 0.35) | C0, C4, C7, C13: yalnız 20 m öncül, 4 saatlik yay |
| EKF | C0, C4, C6, C7, C13: 20 m öncül; 24 saatlik yay dâhil |
| IEKS | C0, C1, C2, C4, C5, C7, C8, C13, C14: 2 km'ye kadar öncül |
| BLS-LM `fixed` | C0, C1, C4, C6, C7, C13: 200 m'ye kadar öncül |
| BLS-LM `nielsen` | C14 (C2, C3, C5 ve C8'de SAĞLAM DEĞİL) |
| SR-UKF, Student-t | C0 |
| SR-UKF, DMC (σ = 2e-6 m/s²) | yok |

## Konum hatası

Medyan konum hatası (m) ve REF'e göre eşli oran (geometrik ortalama, %95 bootstrap aralığı). Yalnız farkın görüldüğü hücreler:

| Hücre | REF | SR-UKF | SR-UKF oranı | EKF | EKF oranı |
|---|---:|---:|---|---:|---|
| C1 | 1.83 | 2.62 | 1.42 [1.25, 1.62] | 3.16 | 1.84 [1.60, 2.13] |
| C2 | 1.84 | 3.77 | 2.52 [2.14, 2.99] | 44.1 | 25.5 [20.8, 31.3] |
| C3 | 1.85 | 4.50 | 3.79 [3.11, 4.65] | 1170 | 621 [504, 764] |
| C5 | 79.0 | 101 | 1.15 [1.04, 1.28] | 129 | 1.53 [1.33, 1.76] |
| C8 | 2.48 | 2.84 | 1.12 [1.04, 1.21] | 5.30 | 2.50 [2.14, 2.93] |
| C14 | 10.4 | 16.1 | 1.57 [1.34, 1.85] | 62.9 | 7.07 [5.86, 8.53] |

- C2'de SR-UKF'nin medyanı 3.8 m'dir, ama %95 değeri 33 m ve en büyüğü 122 m'dir. C3'te en büyük hata 837 m'dir.
- Yakınsayan IEKS ve BLS-LM koşuları REF ile aynı konumu verir (oran 0.99–1.00).
- Student-t, C10'da konum hatasını REF'e göre 0.44 katına [0.38, 0.52] indirdi. C0'da kayıp görülmedi: 0.99 [0.91, 1.08].
- DMC, doğru modelde konum hatasını 2.9 kat [2.5, 3.3] büyüttü. 24 saat sonraki medyan konum hatası 91 m'dir; DMC'siz 7 m'dir.

## Kararlar ve hipotezler

| Madde | Sonuç | Neden |
|---|---|---|
| D1 büyük öncül işi (inceleme 7.3) | **destekler** | SR-UKF; C1, C2 ve C14'ün üçünde İYİMSER |
| D2 renkli gürültü işi (7.2) | **destekler** | SR-UKF ve EKF, C9'da İYİMSER |
| D3 fiziksel Q / uyarlamalı DMC (7.4) | **destekler** | SRUKF_DMC üç hücrenin hiçbirinde TUTARLI değil |
| D4 gürbüz güncelleme varsayılanı | **kararsız** | C10'da ÇÖZÜLMEDİ: r̄ 1.29, sınırlar 1.02–1.57 |
| D5 BLS-LM sönümleme varsayılanı | **kararsız** | `nielsen` de C2'de SAĞLAM DEĞİL (102/300) |
| H1 yineleme büyük öncülü çözer | doğru | C2: REF ve IEKS TUTARLI, SR-UKF ve EKF İYİMSER |
| H2 NIS, C9'da [0.9, 1.1] içinde | **yanlış** | range-rate NIS 0.67; diğer bileşenler 0.94–0.99 |
| H3 Ljung–Box, C9'da ≥ %90 ret | doğru | %99.3 |
| H4 tek DMC ayarı C11 ve C12'ye yetmez | doğru | C11 İYİMSER, C12 KÖTÜMSER |

H2 yanlış çıktı, ama sonuç daha da olumsuzdur. Renkli gürültüde range-rate NIS'i **küçülür**; kovaryans ise 10 kat iyimserdir.
NIS'i 1'e getirmek için R'yi küçülten bir ayar burada yanlış yöne gider.

## Yenilik ölçütleri neyi görür?

| Hücre | SR-UKF r̄ | NIS (bileşen aralığı) | Ljung–Box ret oranı (%1) |
|---|---:|---|---:|
| C0 | 0.96 | 0.99–1.01 | 0.017 |
| C1 | 3.9 | 0.99–1.01 | 0.023 |
| C6 | 5.4 | 1.00–1.00 | 0.020 |
| C14 | 5.8 | 1.00–1.04 | 0.007 |
| C2 | 761 | 1.01–1.71 | 0.023 |
| C9 | 10.6 | 0.67–0.99 | 0.993 |
| C10 | 8.7 | 8.5–9.0 | 0.067 |
| C12 | 462 | 1.00–1.41 | 0.547 |

Ljung–Box renkli gürültüyü yakalar. NIS aykırı değeri yakalar. İkisi de C1, C6 ve C14'teki iyimserliği yakalamaz.
Gerçek veride gerçek durum bilinmez. Bu yüzden büyük öncülle başlayan bir SR-UKF koşusu sağlıklı görünebilir.

## Keşifsel tanı (sonuçtan sonra, hiçbir etiketi değiştirmez)

Betik: [`posthoc_wp4_11_failures.py`](../scripts/posthoc_wp4_11_failures.py), çıktı:
[`wp4_11_posthoc_failures.json`](../results/wp4_11_posthoc_failures.json). Girdi, yerel ara kayıtlardır; kovaryansları büyük oldukları için
commit edilmediler.

**1. "Yakınsamadı" iki ayrı olayı örter.** Başarısız koşunun REF'e uzaklığı (REF σ'sı cinsinden):

| Çift | Başarısız | ≤ 0.05 σ (çözümde) | 0.05–1 σ | > 1 σ (gerçek başarısızlık) |
|---|---:|---:|---:|---:|
| BLS_LM, C1 | 13 | 13 | 0 | 0 |
| BLS_LM, C2 | 237 | 44 | 0 | 193 |
| NIELSEN, C2 | 102 | 76 | 4 | 22 |
| BLS_LM, C5 | 206 | 15 | 12 | 179 |
| NIELSEN, C5 | 47 | 29 | 9 | 9 |
| BLS_LM, C8 | 227 | 45 | 0 | 182 |
| NIELSEN, C8 | 100 | 70 | 3 | 27 |
| BLS_LM, C14 | 122 | 105 | 0 | 17 |
| NIELSEN, C3 | 279 | 17 | 1 | 261 |
| IEKS, C3 | 63 | 5 | 1 | 57 |
| IEKS, C6 | 71 | 1 | 70 | 0 |

- `nielsen`, 2 km öncülde gerçek başarısızlığı en az 6 kat azaltır (C2, C5, C8). 20 km'de yararı yoktur. 2 km'de kalan başarısızlıkların çoğu yanlış alarmdır: çözüm doğrudur, durum bilgisi yanlıştır.
- Yani BLS-LM'de iki ayrı sorun vardır: sönümleme ve yakınsama testi. Yalnız varsayılanı değiştirmek ikincisini çözmez.
- IEKS'in C6'daki 71 başarısızlığının hiçbiri REF'ten 0.60 σ'dan uzak değildir. Yakınsayan koşularda da en büyük uzaklık 0.53 σ'dır.
  300 denemenin hepsiyle r̄ = 1.00 ± 0.03 olur. Bu koşular en çok 6 yinelemede durdu. Yineleme sınırı 20 olduğu için durumları
  `NoDescent`'tir. Olası neden, A1'de ölçülen maliyet yuvarlama hatasıdır; bunu ayrıca sınamadım.
- IEKS'in 20 km öncüldeki 57 başarısızlığı gerçektir.

**2. SR-UKF 24 saatlik yayda neden iyimser?** İyimserlik yalnız kovaryansın en dar iki yönündedir. Gerçek varyans bu yönlerde bildirilenin
13.7 ve 4.1 katıdır; diğer dört yönde 0.87–1.27 katıdır. En dar yönde gerçek hata, REF'in hatasından 7.9 kat büyüktür.
Konum hatası ise REF ile aynıdır (0.53 m ve 0.54 m). EKF'de bu bozulma yoktur. Nedeni BİLİNMİYOR.

**3. 24 saat sonrasına öngörü, C6.** REF'in öngörü NEES ortalaması 8.7, yay sonu NEES ortalaması 6.1'dir. EKF ve BLS-LM'de de benzer fark vardır.
Diğer uyumlu hücrelerde yoktur. Nedeni BİLİNMİYOR.

## Yorum

1. **Filtreyi büyük öncülle başlatma.** 200 m öncül, gerçek geometride ve 4 saatlik range-rate yayında SR-UKF için zaten büyüktür.
   IEKS bu hatayı 2 km'ye kadar ölçülen her hücrede giderdi. İnceleme 7.3'teki (a) adayı, yani kısa bir IEKS çözümüyle başlatma,
   en güçlü adaydır. Bu sıralama bir öneridir; aday ayrıca sınanmadı.
2. **EKF büyük öncülde SR-UKF'den kötüdür, 24 saatlik yayda daha iyidir.** "UKF her zaman daha güvenlidir" sonucu çıkmaz.
3. **Aynı modeli kullanan kestiriciler model hatasında birlikte yanılır.** C9–C12'de toplu çözüm, EKF ve SR-UKF'nin r̄ değerleri yaklaşık %2 içinde aynıdır. Kestirici
   değiştirmek çözüm değildir; gürültü ya da dinamik modeli değişmelidir.
4. **Sabit DMC ayarı bir yöne sapar.** Aynı ayar J2 hatasında iyimser, doğru modelde ve SRP hatasında kötümserdir.
5. **Student-t umut verir, ama kanıt yetmez.** C10'da r̄'nin kesin yeri [1.02, 1.57] içindedir. Ayrı ve daha çok denemeli bir çalışma gerekir.

## Sınırlar

Ön-kayıttaki sınırlar geçerlidir: tek dönem, iki yörünge, tek istasyon ağı, altı durum, sentetik veri. Ek olarak:

- Hücreler aynı rastgele sayıları kullanır. O1 hücrelerinde REF'in r̄'si bu yüzden birlikte 0.95–0.96'dır; bunlar bağımsız kanıt değildir.
- C11 ve C12'de hata denemeler arasında neredeyse aynıdır. Dar güven sınırları yalnız bu yörünge ve bu uyaran içindir.
- Başarısız koşular r̄'ye girmez. S etiketli satırlardaki r̄, yakınsayan kolay denemelere yanlı olabilir.
- Uyaran büyüklükleri gerçekçi hata bütçesi değildir.
- Geliştirmede bir denemede IEKS, pozitif tanımlı olmayan kovaryansla `Converged` bildirmişti. Doğrulama koşusunda bu olay görülmedi.
  `src/lunar_od/ekf.py` içindeki `gn_decrement <= stationarity_chi2` testinde işaret denetimi hâlâ yoktur.
