# WP4.11 ön-kaydı — filtre zorlama matrisi, gerçek geometri

Durum: **ONAYLANDI (2026-12-11).** Doğrulama koşusu bu onaydan sonra başlar.
Makine kaydı: [wp4_11_filter_stress_matrix_predeclaration.json](wp4_11_filter_stress_matrix_predeclaration.json).
Dayanak: [filtre incelemesi](../../../docs/estimation/filter-review-2026-12.md), madde 7.1.
İş paketi [vv-program.md](../../../docs/plans/active/vv-program.md) tablosundadır.

## Soru

Her kestirici hangi koşulda güvenilir bir kovaryans verir? "Güvenilir", gerçek hatanın formal σ ile uyumlu olmasıdır.
Çalışma bir kullanım bölgesi haritası üretir. Üretim kodunu değiştirmez.

## Neden gerçek geometri?

F4, α, M2, M5, D3 ve D5 çalışmaları aynı sentetik yayı kullandı. O yayda Dünya, Ay'ın merkezindedir
([test_ekf_smoother.py](../../../tests/test_ekf_smoother.py), `earth_pos_mci_m = 0`).

| Büyüklük | Sentetik yay | Gerçek Dünya–Ay |
|---|---:|---:|
| İstasyon–uydu menzili | 4 527–8 217 km | ~405 000 km |
| 2 km öncülde menzil eğriliği, p²/2ρ | 0.44 m | 0.0025 m |
| Uydunun Ay arkasında kalması | yok | var (48–49 dakika) |

Bu çalışma WP4.10'un kurulumunu kullanır: DE440 efemerisi, üç DSN istasyonu ve İTÜ, görünürlük ve örtülme.
Gürültü istasyon tanımlarından gelir. DSN için menzil 5 m, range-rate 1e-4 m/s, açı 0.001°'dir.

## Önceden bilinenler (geliştirme)

Geliştirme tabanı 42001'dir. Hücre başına 8 deneme koştum; 24 saatlik hücrede 3 deneme. Betik commit edilmedi.
**Bu sayılar kanıt değildir.** Hücreleri ve merkezi seçtiler. Yörünge çerçevesi NEES ortalaması (beklenen 6):

| Hücre (range-rate, 4 sa) | REF | SR-UKF | EKF | BLS-LM | IEKS |
|---|---:|---:|---:|---:|---:|
| öncül 20 m | 6.7 | 6.7 | 6.6 | 6.7 | 6.7 |
| öncül 200 m | 6.6 | 32 | 668 | 6.6 | 6.6 |
| öncül 2 km | 6.5 | 2.1e4 | 2.9e6 | 2.5e5 (0/8 yakınsadı) | 6.5 |
| öncül 20 km | 6.5 | 3.5e4 | 3.4e9 | 1.6e10 (0/8 yakınsadı) | 5.6e6 (6/8 yakınsadı) |
| 20 m, renkli gürültü 600 s | 69 | 71 | 71 | – | – |
| 20 m, aykırı değer | 54 | 54 | 54 | – | – |
| 20 m, veri boşluğu | 6.6 | 6.7 | 6.8 | – | – |
| 20 m, J2'nin %1'i eksik | 9.9e5 | 9.7e5 | 9.9e5 | – | – |
| 20 m, SRP eksik (K = 0.02) | 1.1e4 | 1.1e4 | 1.1e4 | – | – |
| 20 m, 24 sa (3 deneme) | 8.4 | 35 | 7.9 | – | – |

Bu yüzden birçok sonuç **beklenir**. Yeni bilgi şuralardadır: etiketlerin denetimli hata oranı, 200 m ve 24 sa
hücreleri, etkileşim hücreleri ve saklı O2 yörüngesi. Üç bulgu tasarımı değiştirdi:

1. **Kartezyen NEES ölçüt olamaz.** 1 sa, 2 km hücresinde REF'in Kartezyen NEES medyanı 121, yörünge çerçevesinde 6.1'dir.
   WP4.10 aynı etkiyi ölçtü.
2. **IEKS tek başına referans olamaz.** 24 saatlik bir yayda `Converged` bildirdi; kovaryansı pozitif tanımlı değildi.
3. **200 m merkez hücre olamaz.** SR-UKF orada zaten iyimserdir. Tek-etken tasarımı bütün kestiricilerin tutarlı olduğu
   bir merkez ister.

## Kestiriciler

| Kod | Ayar | Hücreler |
|---|---|---|
| REF | MAP çözümü, adım denetimli, iki başlangıç (öncül ortalaması ve gerçek durum), düşük maliyetli olan | hepsi; denetim |
| SRUKF | üretim varsayılanı, α = 0.35, Q = 0 | hepsi |
| EKF | üretim varsayılanı, Q = 0 | hepsi |
| IEKS | `run_lunar_iterated_smoother`, üretim varsayılanı | hepsi |
| BLS_LM | `fixed` sönümleme, en çok 60 yineleme, aynı öncül | hepsi |
| BLS_LM_NIELSEN | `nielsen` sönümleme | C2, C3, C5, C8, C14 |
| SRUKF_ROBUST | Student-t, ν = 5 | C0, C10 |
| SRUKF_DMC | σ = 2e-6 m/s², τ = 1800 s (D5-R ayarı) | C0, C11, C12 |

REF, gerçek durumu bildiği için bir kestirici değil ölçü aracıdır. CKF5 matriste yoktur. M5 onda doğruluk kazancı
bulmadı. Sahip isterse K1-B ile eklenir.

## Hücreler

Merkez C0: range-rate, 4 sa, 60 s adım, öncül 20 m ve 0.02 m/s, O1 yörüngesi, doğru model, beyaz gürültü.
Diğer hücreler yalnız yazılan etkeni değiştirir. Öncül hız σ'sı her zaman konum σ'sının binde biridir (1/s).

| Hücre | Değişen | Tür |
|---|---|---|
| C0 | merkez | uyumlu |
| C1 | öncül 200 m | uyumlu |
| C2 | öncül 2 km | uyumlu |
| C3 | öncül 20 km | uyumlu |
| C4 | ölçüm konum (menzil, azimut, yükseliş) | uyumlu |
| C5 | ölçüm konum, öncül 2 km | uyumlu, etkileşim |
| C6 | yay 24 sa | uyumlu |
| C7 | yayın orta yarısında veri yok | uyumlu |
| C8 | C7 + öncül 2 km | uyumlu, etkileşim |
| C9 | renkli gürültü: istasyon ve bileşen başına Gauss–Markov, τ = 600 s, aynı σ | gürültü uyumsuz |
| C10 | her skaler ölçümde %2 olasılıkla ±20σ ek hata | gürültü uyumsuz |
| C11 | gerçekte J2 = 2.03e-6 (Ay J2'sinin %1'i); kestiricide yok | dinamik uyumsuz |
| C12 | gerçekte SRP, K = 0.01 m²/kg; kestiricide yok | dinamik uyumsuz |
| C13 | C0, saklı O2 yörüngesi | uyumlu, saklı |
| C14 | C2, saklı O2 yörüngesi | uyumlu, saklı |

O1: 100 km dairesel kutupsal ([spice_snapshots.json](../../../fixtures/spice_snapshots.json)). O2: 50 × 300 km, 30° eğim (WP4.10-R S3).
O2'de yalnız gözlem sayısına (157) ve yarıçap aralığına baktım. Hiçbir çözüm koşmadım.

Range-rate satırı menzil, anlık range-rate, azimut ve yükseliş taşır. Sayımlı Doppler bu matriste yoktur.
Uyumsuz hücrelerin büyüklükleri gerçekçi hata bütçesi değildir. Onlar bilinen büyüklükte birer uyarandır.

## Deneme planı

- Deney birimi bir tohumlu denemedir. Hücre başına **300 deneme** vardır.
- Tohum: `SeedSequence([42002, deneme]).spawn(3)`: gürültü, ilk hata, zorlama.
- Aynı deneme numarası her hücrede ve kestiricide aynı normal sayıları kullanır. Kıyaslar eşlidir.
- Bütün kestiriciler aynı ölçümü, öncülü ve öncül kovaryansını alır. Toleranslar 1e-12, 1e-12'dir.
- Bütün kestirimleri **yayın son gözlem epokunda** kıyaslıyoruz. Toplu çözümü ve kovaryansını o epoka taşıyoruz.

## Ana ölçüt ve etiketler

r = yörünge çerçevesi NEES / 6, deneme başına. r̄ ve standart hatası 300 denemeden gelir. Her sınır tek yanlıdır;
güven düzeyi 1 − 0.05/70'tir (70 kestirici–hücre çifti, Bonferroni, t dağılımı).
p₉₅ = NEES'i χ²₆'nın %95 noktasını (12.59) aşan deneme oranı; Clopper–Pearson sınırı, aynı düzey.

| Etiket | Kural (yukarıdan aşağı ilk uyan) |
|---|---|
| SAĞLAM DEĞİL | koşuların %5'inden fazlası başarısız: istisna, sonlu olmayan sonuç, pozitif tanımlı olmayan kovaryans ya da yakınsamama |
| İYİMSER | r̄ alt sınırı > 1.25 **ya da** p₉₅ alt sınırı > 0.1216 |
| KÖTÜMSER | r̄ üst sınırı < 0.80 |
| TUTARLI | r̄ sınırlarının ikisi de [0.80, 1.25] içinde |
| ÇÖZÜLMEDİ | diğer |

- **[0.80, 1.25]**, σ'da yaklaşık ±%12 demektir. 0.1216, varyansı tam 1.25 kat iyimser bir filtrenin aşma oranıdır.
- p₉₅ yolu gereklidir. Birkaç ıraksayan deneme r̄'nin standart hatasını büyütür ve iyimserliği gizler.
- Başarısız koşular NEES ortalamasına girmez. Sayıları her tabloda yazılır.

Kuralın benzetimle bulunan davranışı (40 000 tekrar, N = 300, çift başına; gerçek dağılım ölçekli χ²₆):

| Gerçek r | TUTARLI | İYİMSER | KÖTÜMSER | ÇÖZÜLMEDİ |
|---:|---:|---:|---:|---:|
| 1.00 | 0.999 | 0 | 0 | 0.001 |
| 1.10 | 0.784 | 0 | 0 | 0.216 |
| 1.25 | 0.0015 | 0.0006 | 0 | 0.998 |
| 1.50 | 0 | 0.980 | 0 | 0.020 |
| 0.80 | 0.0002 | 0 | 0.0014 | 0.998 |
| 0.60 | 0 | 0 | 1.000 | 0 |
| denemelerin %25'i 1000 kat | 0 | 1.000 | 0 | 0 |

Sınırdaki yanlış etiket oranı 0.0015'tir; hedef 0.0007'dir. Nedeni χ² dağılımının çarpıklığıdır. N = 100'de aynı kural
doğru bir filtreyi yalnız 0.42 olasılıkla TUTARLI bulur. Bu yüzden 100 deneme yetmez.

## Geçerlilik kontrolleri

| Kontrol | Kural | Geçmezse |
|---|---|---|
| V0 referans | REF, uyumlu hücrede TUTARLI | o hücre `GEÇERSİZ` |
| V1 çözücü | REF çözümlerinin ≥ %99'unda son adım ≤ 0.05 σ | o hücre `GEÇERSİZ` |
| V2 bilinen yanıt | C9'da REF NEES ortalaması, doğrusal kuramın değerinden ≤ 3 standart hata uzakta | C9 `GEÇERSİZ` |
| V3 uyaran | C11'de J2 verilen SR-UKF'nin r̄'si [0.5, 1.7] içinde (ilk 20 deneme) | C11 `GEÇERSİZ` |
| V4 model kimliği | gürültüsüz ölçümde, gerçek durumda beyazlatılmış artık ≤ 0.01 σ (uyumlu hücreler) | bütün çalışma `INVALID_SETUP` |
| V5 tekrar | C0'ın ilk 3 denemesi ikinci koşuda bit bit aynı | bütün çalışma `INVALID_SETUP` |

V2 için doğrusal kuram: P⁻¹ = HᵀWH + P₀⁻¹ ve M = HᵀWCWH + P₀⁻¹ ile beklenen NEES = iz(P M). C, gerçek renkli
kovaryanstır. Geliştirme hesabı O1 merkezinde 62.8 verdi.
V3'ün geliştirme değeri 1.17 ± 0.24'tür (6 deneme). V4'ün geliştirme değeri 4.6e-5 σ'dır.
C0 `GEÇERSİZ` olursa tek-etken kıyası düşer ve hüküm `INVALID_SETUP` olur.

## Hüküm ve önceden yazılan sonuçlar

Çalışma hükmü `MATRIX_COMPLETE` ya da `INVALID_SETUP`'tır. Tek bir "filtre PASS" hükmü yoktur. Her kestiricinin
**kullanım bölgesi**, TUTARLI etiketli geçerli hücrelerin listesidir.

| Karar | Destekler | Düşürür |
|---|---|---|
| D1: büyük öncül işi (inceleme 7.3) | SRUKF, C1, C2 ya da C14'te İYİMSER | SRUKF, C1, C2, C3, C5 ve C14'te TUTARLI |
| D2: renkli gürültü işi (7.2) | SRUKF ve EKF, C9'da İYİMSER | ikisi de TUTARLI |
| D3: fiziksel Q / uyarlamalı DMC (7.4) | SRUKF_DMC; C0, C11, C12'nin en az ikisinde TUTARLI değil | üçünde de TUTARLI |
| D4: gürbüz güncelleme varsayılanı için ayrı çalışma | SRUKF_ROBUST, C0 ve C10'da TUTARLI; SRUKF, C10'da İYİMSER | SRUKF_ROBUST, C0'da TUTARLI değil |
| D5: BLS-LM sönümleme varsayılanı için ayrı çalışma | BLS_LM, C2'de SAĞLAM DEĞİL; NIELSEN, C2'de TUTARLI | BLS_LM, C2'de TUTARLI |

Arada kalan sonuç "kararsız" yazılır. Karar yalnız bir iş paketi önerir; işi sahip başlatır.

Hesaptan önceki hipotezler (hükmü değiştirmez):

- **H1:** Yineleme yapan çözüm (REF, IEKS) C2'de tutarlıdır; tek geçişli filtre (SRUKF, EKF) değildir.
- **H2:** SRUKF'nin ortalama NIS'i C9'da [0.9, 1.1] içinde kalır. Yani NIS, renkli gürültünün yol açtığı iyimserliği görmez.
- **H3:** SRUKF yenilikleri üzerinde Ljung–Box testi C9'da denemelerin en az %90'ında reddeder (%1 düzeyi, range-rate, en uzun istasyon geçişi).
- **H4:** Tek sabit DMC ayarı C11 ve C12'nin ikisinde birden TUTARLI olmaz.

## Yalnız raporlanan ölçütler

- konum ve hız hatası: medyan, %95, en büyük; R, T, N ayrı
- REF'e göre eşli konum hatası oranı (geometrik ortalama, %95 bootstrap aralığı)
- REF kovaryansının gerçek durumdaki izine göre verim (PCRLB oranı; yalnız uyumlu hücreler)
- epok başına NEES (filtreler), Kartezyen NEES
- NCI, logaritmik puan (NLL), enerji puanı
- bileşen başına NIS ve Ljung–Box
- 24 sa sonrasına taşınan durumun NEES'i ve konum hatası
- koşu süresi, yineleme sayısı, uyarılar

## Uygulama ve maliyet

1. Sahip onayını bu dosyaya ve JSON'a işle.
2. Sürücüyü ve ölçüt çekirdeğini `studies/phase17/scripts/` altında yaz. `src/` altında değişiklik yapma.
3. Ölçüt çekirdeğine testler yaz: bilinen χ² örnekleri, ölçeklenmiş kovaryans, pozitif tanımlı olmayan kovaryans.
4. Sürücüyü 42001 tabanında dene. Sonra ağacı commit et ve 42002 tabanını bir kez koş.
5. Her hücreden sonra ara kayıt yaz. Koşu kesilirse kalan hücreden devam et.

Geliştirme süreleri (3 süreç, başka işlerle yüklü makine), deneme başına: 4 sa'lik hücrede REF 0.4 s, EKF 0.6 s,
IEKS 1.8 s, BLS-LM 4 s, SRUKF 5 s, SRUKF_DMC 24 s. Toplam **tahmin ~30 CPU-saattir**. 8 süreçle 4–6 saat eder.
Koşu, GRAIL fitleri bittikten sonra başlar. Makine şebekeye bağlı olmalıdır.

## Sahip kararları

| Karar | A (önerilen) | B |
|---|---|---|
| K1 kestirici listesi | yukarıdaki 8 satır | CKF5'i C0–C3'e ekle (+4 çift, ~+10 CPU-saat tahmin) |
| K2 deneme sayısı | 300 | 200: doğru filtre için TUTARLI gücü 0.97, r = 1.1'de 0.56; süre üçte bir azalır |
| K3 tutarlılık sınırı | [0.80, 1.25], σ'da ±%12 | [0.85, 1.15] (WP4.10-R V0); aynı güç için ~2 kat deneme ister (tahmin) |
| K4 uyaran büyüklüğü | J2'nin %1'i, K = 0.01 m²/kg | WP4.9'un 100×100 / 20×20 gravite farkını bekle |

## Sınırlar

- Tek dönem, iki yörünge, tek istasyon ağı. Hücre etiketi yalnız o koşul için geçerlidir.
- Dinamik uyumsuz hücrelerde hata, denemeler arasında neredeyse aynıdır (geliştirmede REF NEES 9.94e5–9.97e5).
  300 deneme orada 300 bağımsız kanıt değildir. Etiket yalnız bu yörünge ve bu uyaran içindir.
- Tek-etken tasarımı, yalnız C5, C8 ve C14'teki etkileşimleri görür.
- Ana ölçütün koordinatları WP4.10'un seçimidir. Kartezyen değer de raporlanır.
- Yalnız sentetik ölçüm kullanılır. LRO verisi ve mühürlü günler okunmaz.
- Matris WP4.9'u değiştirmez. WP4.9, consider kovaryansını yüksek dereceli gravitede sınar.

## Değişiklik kuralı

Onaydan sonraki her tasarım değişikliği önce [amendment-log.md](../../../docs/assurance/amendment-log.md) dosyasına yazılır.
Sonuç görüldükten sonra değişen ölçüt, o hücreyi keşifsel yapar. Başarısız sonuç hesaplandığı gibi yazılır.

**A1 (2026-12-11, doğrulama koşusundan önce):** REF iki başlangıçtan iki çözüm üretir. Maliyetleri 0.5'ten az ayrılırsa
son adımı küçük olan tutulur; daha büyük farkta düşük maliyetli olan tutulur. Tutulan çözüm yakınsamadıysa, sönümsüz bir
Gauss–Newton adımından sonra yeniden başlatılır (en çok 3 kez). Neden: 24 sa'lik yayda yuvarlama hatası maliyeti
0.007–0.043 oynatır, oysa çözümler 0.01 σ içinde aynıdır (42001 tabanı, 12 deneme). Hiçbir eşik değişmedi.

## Sahip onayı

Sahip 2026-12-11 tarihinde taslağı (`bbe1536`) onayladı. Yanıtı "Onayla, K1–K4 = A" idi. Eşikler ve tasarım taslaktaki ile aynıdır.
