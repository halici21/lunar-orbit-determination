# WP4.12 ön-kaydı — filtreyi IEKS çözümüyle başlatma

Durum: **ONAYLANDI (2026-12-11).** Doğrulama koşusu bu onaydan sonra başlar.
Makine kaydı: [wp4_12_ieks_start_predeclaration.json](wp4_12_ieks_start_predeclaration.json).
Dayanak: [WP4.11 raporu](../reports/wp4_11_filter_stress_matrix.md), D1 kararı; [filtre incelemesi](../../../docs/estimation/filter-review-2026-12.md), madde 7.3 (a).

## Soru

Öncül büyükken ilk veriyi IEKS ile çözüp sonra filtreye geçmek, filtrenin kovaryansını güvenilir yapar mı?
Çalışma üretim kodunu değiştirmez.

## Geliştirmede öğrenilenler

Geliştirme tabanı 43001'dir. Hücre başına 14–28 deneme koştum. Betikler commit edilmedi. **Bu sayılar kanıt değildir.**
r = yörünge çerçevesi NEES / 6; beklenen değer 1'dir.

1. **Sabit kısa pencere yetmez.** 4 saatlik yayda 10–120 dakikalık IEKS penceresinden sonra SR-UKF'nin ortalama r'si 200 m öncülde 3.5–12,
   2 km öncülde 120–690 oldu. Devir anında çözüm tutarlıydı (r ≈ 1). Bozulma devirden sonra başladı.
2. **Neden:** Devirdeki kovaryans yörünge boyunca uzundur. Filtre onu düz bir Gauss olarak taşır; gerçek dağılım eğridir.
3. **Devrin zamanını veri belirlemeli.** Aşağıdaki ν ölçüsü iyi ve kötü devirleri ayırdı: iyi devirlerde ≤ 0.17, reddedilen son pencerelerde ≥ 0.56.
4. **İlk iki kural biçimi başarısız oldu ve değişti.** Dört saatlik bir ufuk veri boşluğunun ötesini görmedi (EKF r = 4763). Yalnız `Converged`
   durumuna güvenmek 20 km öncülde yanlış çözümleri geçirdi (r ≈ 1e9). Bu yüzden ufuk gözlem sayısıyla tanımlıdır ve bir maliyet sınırı vardır.

Son kuralın geliştirme sonucu (12 saatlik yay, 28 deneme, ortalama r):

| Hücre | Devir (dk) | REF | SR-UKF doğrudan | EKF doğrudan | IEKS → SR-UKF | IEKS → EKF |
|---|---|---:|---:|---:|---:|---:|
| öncül 20 m | 30 | 1.08 | 1.47 | 1.10 | 1.40 | 1.10 |
| öncül 200 m | 240 * | 1.07 | 1.54 | 71 | 1.34 | 1.08 |
| öncül 2 km | 240 | 1.07 | 66 | 1.2e5 | 1.42 | 1.08 |
| öncül 20 km | 240–390; 1/28 devir yok | 1.07 | 1.5e4 | 2.0e9 | 1.34 | 1.03 |
| konum ölçümü, 2 km | 390 | 0.81 | 1.39 | 27 | 0.81 | 0.81 |
| orta yarıda boşluk, 2 km | 570 | 0.98 | 103 | 1.0e6 | 1.01 | 0.98 |

\* 200 m satırı önceki kural biçimiyle koştu. Son kuralla yinelenmedi.

**Beklenti:** IEKS → EKF geçer. IEKS → SR-UKF büyük olasılıkla geçmez, çünkü SR-UKF 12 saatlik range-rate yayında 20 m öncülle bile
iyimserdir (r ≈ 1.5). WP4.11 aynı kusuru 24 saatlik yayda ölçtü (r = 5.4). Nedeni BİLİNMİYOR. Çalışma bu kusuru onarmaz.

## Devir kuralı

1. IEKS'i (`run_lunar_iterated_smoother`, üretim varsayılanları) ilk gözlemden başlayan bir pencerede, asıl öncülle koş.
2. Pencereyi 30 dakikada bir büyüt. Yeni gözlem yoksa o adımı atla.
3. Şu dört koşul birlikte sağlanınca devret:
   - durum `Converged`;
   - MAP maliyeti ≤ χ²'nin 1 − 1e-6 noktası (serbestlik derecesi = penceredeki skaler ölçüm sayısı);
   - pencere sonundaki kovaryans pozitif tanımlı;
   - ν ≤ 0.3.
4. Pencere sonundaki durumu ve kovaryansı filtreye ver. Filtre yalnız sonraki gözlemleri işler. Hiçbir gözlem iki kez kullanılmaz.
5. Devirden sonra en az 60 gözlem kalmalıdır. Kalmazsa ya da hiç devir olmazsa deneme **başarısız** sayılır.

**ν ölçüsü.** Devirden sonraki ilk 150 gözlemin takvimini kullanır; gözlem değerlerini ve gerçek durumu kullanmaz. Takvim daha kısaysa kalanını kullanır.

- d_i: devir kovaryansının altı asal yönü (birim köşegenli biçimde), 1 σ uzunlukta.
- z(d): durumu d kadar kaydırınca beyazlatılmış öngörülen ölçüm.
- s_i = ½[z(d_i) + z(−d_i)] − z(0): doğrusallaştırmanın atladığı ikinci derece terim.
- Q₁: [H; P^(−1/2)] matrisinin ince QR çarpanında H satırları.
- ν = max_i ‖Q₁ᵀ s_i‖: bu terimin doğrusal güncellemede bırakacağı yanlılık, sonsal σ biriminde.

Fikir, doğrusal olmama eğriliğidir [bates1980]. Bu biçim bizim uyarlamamızdır; eşik geliştirmede seçildi.
Ölçü temkinlidir: 20 m öncülde doğrudan başlatmayı gereksiz yere reddeder. Bunun bedeli 30 dakikalık bir IEKS çözümüdür.

## Kestiriciler

| Kod | İçerik | Rol |
|---|---|---|
| REF | WP4.11'in MAP referansı (A1 ile) | denetim |
| WARM_EKF | devir kuralı, sonra EKF | aday |
| WARM_SRUKF | devir kuralı, sonra SR-UKF (α = 0.35, Q = 0) | aday |
| SRUKF, EKF | doğrudan başlatma | karşılaştırma |
| SHORT_SRUKF | sabit 60 dakikalık IEKS penceresi, sonra SR-UKF | karşılaştırma: ilk öneri |

## Hücreler

Yay 12 saat, adım 60 s, doğru model, beyaz gürültü. Öncül hız σ'sı konum σ'sının binde biridir (1/s).

| Hücre | Öncül | Ölçüm | Diğer | Hükme girer mi? |
|---|---|---|---|---|
| W0 | 20 m | range-rate | O1 | evet |
| W1 | 200 m | range-rate | O1 | evet |
| W2 | 2 km | range-rate | O1 | evet |
| W3 | 20 km | range-rate | O1 | hayır; bölgeyi genişletir (K4) |
| W4 | 2 km | konum | O1 | evet |
| W5 | 2 km | range-rate | yayın orta yarısında veri yok | evet |
| W6 | 2 km | range-rate | O3, saklı | evet |
| W7 | 2 km | konum | O3, saklı | evet |

O3 yeni bir saklı yörüngedir: 60 × 500 km, 75° eğim. Yalnız gözlem sayısına (772), boşluklara (34–38 dk), yarıçap aralığına ve
gürültüsüz model artığına baktım. Üzerinde hiçbir kestirim koşmadım. O2 artık saklı değildir; WP4.11 sonuçlarını açtı.

## Deneme planı

- Hücre başına **300 deneme**. Tohum: `SeedSequence([43002, deneme]).spawn(3)`. Geliştirme tabanı 43001.
- Ortak rastgele sayılar, toleranslar (1e-12) ve kıyas epoku (son gözlem) WP4.11 ile aynıdır.

## Etiket, kapılar ve hüküm

Etiketler WP4.11'in kuralıdır: SAĞLAM DEĞİL, İYİMSER, KÖTÜMSER, TUTARLI, ÇÖZÜLMEDİ. Tutarlılık bölgesi [0.80, 1.25]'tir.
Düzey, sınır başına tek yanlı 0.05/16'dır (2 aday × 8 hücre).

Her aday için, hükme giren yedi hücrenin **hepsinde**:

| Kapı | Kural |
|---|---|
| G1 sağlamlık ve tutarlılık | etiket TUTARLI (başarısız deneme ≤ %5 dâhil) |
| G2 doğruluk | RMS konum hatasının REF'e oranı: eşli bootstrap %97.5 üst sınırı ≤ 1.10 |

| Hüküm | Koşul |
|---|---|
| `QUALIFIED_BOTH` | iki aday da bütün kapıları geçer |
| `QUALIFIED_EKF` | yalnız WARM_EKF geçer |
| `QUALIFIED_SRUKF` | yalnız WARM_SRUKF geçer |
| `NOT_QUALIFIED` | hiçbiri geçmez |
| `INVALID_SETUP` | bir geçerlilik kontrolü geçmez |

Etiket kuralının benzetimle bulunan davranışı (40 000 tekrar, χ²₆ dağılımı, aday–hücre başına):

| Gerçek r | TUTARLI, N = 300 | İYİMSER, N = 300 | TUTARLI, N = 200 |
|---:|---:|---:|---:|
| 1.00 | 0.9999 | 0 | 0.991 |
| 1.05 | 0.996 | 0 | 0.953 |
| 1.10 | 0.889 | 0 | 0.705 |
| 1.25 | 0.005 | 0.003 | 0.006 |
| 1.40 | 0 | 0.715 | 0 |
| 1.50 | 0 | 0.995 | 0 |

G2'nin geliştirme değeri (28 deneme, W0 ve W2): EKF üst sınırı 1.004–1.012, SR-UKF üst sınırı 1.054–1.058.

## Geçerlilik kontrolleri

Biri geçmezse hüküm `INVALID_SETUP` olur. W3 yalnız kendi hücresini geçersiz yapar.

| Kontrol | Kural | Geliştirme değeri |
|---|---|---|
| V0 referans | REF her hücrede TUTARLI | 0.81–1.08 |
| V1 çözücü | REF çözümlerinin ≥ %99'unda son adım ≤ 0.05 σ | ölçülmedi (WP4.11: %100) |
| V2 yeniden başlatma | EKF'yi devir epokunda kesip aynı durumla sürdürmek, kesintisiz EKF'den en çok 1e-6 σ ayrılır (W0, W2; ilk 3 deneme) | 0 |
| V3 sorun gerçekten var | SRUKF, W2'de İYİMSER | r = 66 |
| V4 model kimliği | gürültüsüz artık gerçek durumda ≤ 0.01 σ | en çok 1.2e-3 σ |
| V5 tekrar | W0'ın ilk 3 denemesi bit bit aynı | ölçülmedi |

## Önceden yazılan sonuçlar

| Sonuç | Ne yapılır |
|---|---|
| `QUALIFIED_EKF` ya da `QUALIFIED_BOTH` | İsteğe bağlı bir "IEKS ile başlat" işlevi için ayrı üretim iş paketi önerilir. Varsayılan değişmez. |
| WARM_SRUKF geçmez | SR-UKF'nin uzun yay iyimserliği için ayrı tanı işi önerilir. SR-UKF büyük öncülde önerilmez. |
| `NOT_QUALIFIED` | 7.3'ün diğer adaylarına (özyinelemeli güncelleme, alt ağırlıklandırma) dönülür. Kural bu veriyle yeniden ayarlanmaz. |
| W3 | WARM_EKF, W3'te iki kapıyı da geçerse bölge 20 km'ye genişler. Geçmezse bölge 2 km'de kalır. |

Hipotezler (hükmü değiştirmez):

- **H1:** WARM_EKF yedi hücrenin hepsinde iki kapıyı da geçer.
- **H2:** WARM_SRUKF en az bir range-rate hücresinde TUTARLI olmaz.
- **H3:** SHORT_SRUKF, W2'de İYİMSER olur.

## Yalnız raporlanan ölçütler

Devir zamanının dağılımı, her penceredeki ν ve IEKS durumu, devirdeki r, epok başına r, konum hatası, NIS, Ljung–Box, 24 saat öngörüsü, süre.
Maliyet sınırının reddettiği `Converged` çözümlerin sayısı da raporlanır.

## Üretimde bulunan ilgili hata

`run_lunar_iterated_smoother` yanlış çözümde `Converged` diyebilir. `src/lunar_od/ekf.py` içindeki `gn_decrement <= stationarity_chi2`
testi negatif değeri de kabul eder. Geliştirmede (20 km öncül, 390 dakikalık pencere) 28 denemenin 6'sında görüldü. Azalma değerleri −1.2e7 ile −5e16 arasındaydı.
Devir kuralının maliyet sınırı bu çözümlerin hepsini reddetti: maliyet, sınırın en az 3 800 katıydı. Düzeltme bu işin parçası değildir.

## Uygulama ve maliyet

1. Sahip onayını bu dosyaya ve JSON'a işle, commit et.
2. Sürücüyü ve ν işlevini `studies/phase17/scripts/` altında yaz. `src/` altında değişiklik yapma.
3. Testler yaz: doğrusal modelde ν = 0, bilinen ikinci derece modelde analitik ν, birim değişiminden bağımsızlık, devir koşullarının her biri.
4. 43001 tabanında dene. Ağacı commit et. 43002 tabanını bir kez koş.
5. Her hücreden sonra ara kayıt yaz.

Tahmini maliyet, geliştirme sürelerinden: deneme başına 25–100 s, toplam ~30 CPU-saat. 8 süreçle 4–5 saat eder. Makine şebekeye bağlı olmalıdır.

## Sahip kararları

Sahip 2026-12-11 tarihinde `6501375` taslağını "Onayla, K1–K4 = A" yanıtıyla onayladı.

| Karar | A (önerilen) | B |
|---|---|---|
| K1 devir hedefi | EKF ve SR-UKF birlikte | yalnız SR-UKF: süre yaklaşık aynı kalır, beklenen geçer aday sınanmaz |
| K2 deneme sayısı | 300 | 200: süre üçte bir azalır; r = 1.05'te TUTARLI gücü 0.953 olur |
| K3 ν sınırı | 0.3 | 0.2: daha geç devir, daha çok güvenlik payı (geliştirmede devirdeki medyan ν 0.009–0.163'tür) |
| K4 20 km hücresi | hükme girmez, yalnız bölgeyi genişletir | hükme girer |

## Sınırlar

- Tek dönem, iki yörünge, tek istasyon ağı, altı durum, yalnız sentetik ölçüm. LRO verisi ve mühürlü günler okunmaz.
- Model ve gürültü doğrudur. Renkli gürültü, aykırı değer ve kuvvet hatası sınanmaz. Aykırı değerde maliyet sınırı devri engeller; gerçek veri için sınır
  ayrıca tasarlanmalıdır.
- ν sınırı, 150 gözlem ve 30 dakika O1 yörüngesinde seçildi. Genelleme kanıtı yalnız O3'ten gelir.
- Hücreler aynı rastgele sayıları kullanır; bağımsız kanıt değildirler.
- Devir 4–9.5 saat sürebilir. Bu süre boyunca filtre değil, IEKS çözümü geçerlidir.

## Değişiklik kuralı

Onaydan sonraki her tasarım değişikliği önce [amendment-log.md](../../../docs/assurance/amendment-log.md) dosyasına yazılır. Başarısız sonuç
hesaplandığı gibi raporlanır.

**A1 (2026-12-11, doğrulama koşusundan önce):** Yalnız geliştirme sayıları düzeltildi. Kural, sınırlar, hücreler, kapılar ve tohumlar aynıdır.

- Hata: Geliştirme betiği ν'yü her gözlemin kendi istasyon geometrisiyle değil, yay başındaki geometriyle hesapladı. Filtre sonuçları bu geometriyi kullanmadı.
- Doğru medyan ν: W0 0.163, W1 0.029, W2 0.030, W3 0.030, W4 0.027, W5 0.009. Reddedilen pencerelerdeki en küçük ν 0.59'dur (önce 0.56 yazıldı).
- Etki: Çalışma sürücüsü W0–W5'te 28'er geliştirme denemesinde aynı devir zamanlarını ve aynı ortalama r'yi verdi.
- Son kuralla koşulan W1 (200 m) yukarıdaki tablo satırını doğruladı.
- Süre tahmini 4–5 saat yerine 6–10 saattir.
