# WP4.12 — filtreyi IEKS çözümüyle başlatma

Tarih: 2026-12-12. Dal: `f4/wp4-12-ieks-start`.
Ön-kayıt: [`wp4_12_ieks_start_predeclaration.md`](../configs/wp4_12_ieks_start_predeclaration.md)
(taslak `6501375`, sahip onayı `f5d0612`: K1–K4 = A; değişiklik A1 `f760899`, koşudan önce).

## Özet

- Çalışma hükmü, hesaplandığı gibi: **`NOT_QUALIFIED`**. Sekiz hücrenin sekizi geçerlidir.
- IEKS → EKF, hükme giren yedi hücrenin altısında iki kapıyı da geçti. W7'de (saklı O3 yörüngesi, konum ölçümü) etiketi ÇÖZÜLMEDİ oldu:
  r = 1.140, aralık [1.020, 1.261]. Üst sınır 1.25'i 0.011 aştı.
- IEKS → SR-UKF yalnız W4, W5 ve W7'de geçti. Range-rate hücrelerinin hepsinde r = 1.28–1.33 oldu. Bu değer, 20 m öncülle doğrudan
  başlayan SR-UKF'nin değeriyle aynıdır (W0'da 1.34). Bu iyimserlik öncülden değil, uzun range-rate yayından gelir. Nedeni BİLİNMİYOR.
- Devir kuralı büyük öncül sorununu giderdi. 2 km öncülde ortalama r, doğrudan EKF'de 1.1e5, IEKS → EKF'de 1.07 oldu.
  Konum hatası REF ile aynı kaldı: G2 oranı her hücrede ≤ 1.010.
- Hipotezler: H1 yanlış, H2 doğru, H3 doğru.
- Üretim kodu değişmedi.

## Koşu

Koşu `f760899` commit'inde, temiz ağaçtan, 43002 tabanıyla ve hücre başına 300 denemeyle yapıldı. Kaynak kimliği
`7d17fe08d4f9…` idi. Kayıt: [`wp4_12_ieks_start_confirmation.json`](../results/wp4_12_ieks_start_confirmation.json) ve aynı adlı `.npz`.

**Kesinti.** Koşu 2026-12-11 19:43'te başladı. W0, W1 ve W2 bitti. 2026-12-12 01:36'da bilgisayar uykuya geçti ve süreç durdu
(çıkış kodu 4). W3 için yarım dosya kalmadı. Koşuyu 2026-12-12 14:47'de aynı komutla sürdürdüm. Ağaç temizdi, commit ve kaynak kimliği
aynıydı. Sürücü bitmiş üç hücreyi kayıttan okudu. Kod, tohumlar ve deneme sayısı değişmedi. Koşu 21:29'da bitti. Bilgisayar pil
ile çalışıyordu ve başka bir 8 süreçli koşu da sürüyordu; bu yüzden hücre süreleri 28–158 dakika oldu.

48 etiketin hepsini ve 16 RMS oranının hepsini `.npz` dizilerinden ayrı bir hesapla doğruladım. Fark yoktur.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır | Durum |
|---|---|---|---|
| V0, REF | 8 hücrenin 8'inde TUTARLI; r 1.007–1.067 | TUTARLI | PASS |
| V1, REF'in son adımı | her hücrede denemelerin %100'ü ≤ 0.05 σ | ≥ %99 | PASS |
| V2, yeniden başlatma (W0, W2) | en çok 0 σ (bit düzeyinde aynı) | ≤ 1e-6 σ | PASS |
| V3, sorun gerçek (W2) | doğrudan SR-UKF İYİMSER, r = 3616 | İYİMSER | PASS |
| V4, model kimliği | en çok 1.2e-3 σ | ≤ 0.01 σ | PASS |
| V5, tekrar (W0) | 3 deneme bit düzeyinde aynı | aynı | PASS |

## Sonuçlar

Ortalama r (beklenen 1) ve etiket. T: TUTARLI, Ç: ÇÖZÜLMEDİ, İ: İYİMSER. Kalın satırlar adaylardır.

| Hücre | Devir (dk) | REF | **IEKS → EKF** | **IEKS → SR-UKF** | SR-UKF doğrudan | EKF doğrudan | 60 dk IEKS → SR-UKF |
|---|---|---|---|---|---|---|---|
| W0, 20 m | 30 | 1.07 T | **1.11 T** | **1.33 Ç** | 1.34 Ç | 1.11 T | 1.33 Ç |
| W1, 200 m | 240 | 1.07 T | **1.07 T** | **1.28 Ç** | 2.21 İ | 124 İ | 2.35 İ |
| W2, 2 km | 240 | 1.07 T | **1.07 T** | **1.30 Ç** | 3616 İ | 1.1e5 İ | 160 İ |
| W3, 20 km (hükme girmez) | 240–450 | 1.07 T | **1.07 T** | **1.28 Ç** | 6.7e4 İ | 4.0e18 İ | 2.2e6 İ |
| W4, konum, 2 km | 390 | 1.01 T | **1.03 T** | **1.03 T** | 2.65 İ | 45.8 İ | 2.25 İ |
| W5, boşluk, 2 km | 570 | 1.03 T | **1.03 T** | **1.05 T** | 262 İ | 9.2e5 İ | 126 İ |
| W6, O3, 2 km | 150 | 1.01 T | **1.01 T** | **1.28 Ç** | 1.37 Ç | 15.1 İ | 2.82 İ |
| W7, O3, konum, 2 km | 210 | 1.02 T | **1.14 Ç** | **1.09 T** | 1.17 Ç | 2.10 İ | 1.39 Ç |

**G2, doğruluk.** RMS konum hatasının REF'e oranı, eşli bootstrap %97.5 üst sınırı: IEKS → EKF 1.000–1.010,
IEKS → SR-UKF 1.001–1.021. Sınır 1.10'dur. Bütün hücrelerde geçti.

**W3, 20 km.** 300 denemenin 15'inde devir olmadı (%5.0; sınır ≤ %5). IEKS → EKF, W3'te iki kapıyı da geçti.
Hüküm `NOT_QUALIFIED` olduğu için bu sonuç bir öneri bölgesini genişletmez.

**Devir kuralı.** Devir anında ortalama r 0.97–1.05 oldu. Devirde ν en çok 0.165 oldu. Bir pencereyi durduran en küçük ν 0.45 idi (W6).
Maliyet sınırı, `Converged` durumundaki pencereleri reddetti: W2'de 78 denemede 102 pencere, W3'te 35 denemede 120 pencere,
W5'te 76 denemede 99 pencere. W3'te 641 pencere yakınsamadı.

## W7'nin okunuşu (keşifsel, hükmü değiştirmez)

W7'de devir 210. dakikada, ν = 0.098 ile oldu; devir anında r = 1.05 idi. Filtre sonraki 634 güncellemede r'yi 1.05'ten 1.14'e
çıkardı; en yüksek değer 1.23 oldu. Aynı devirden başlayan SR-UKF 1.09'da kaldı. Doğrudan EKF 2.10 oldu. EKF'nin
doğrusallaştırması devirden sonra küçük bir iyimserlik ekliyor. ν bu etkiyi 0.3 sınırının altında gösterdi. Bu fark
istatistik olarak sınırdadır. Kuralı bu veriyle yeniden ayarlamıyorum (ön-kayıt).

## Hipotezler

| Hipotez | Sonuç |
|---|---|
| H1: IEKS → EKF yedi hücrenin hepsinde iki kapıyı geçer | yanlış (W7) |
| H2: IEKS → SR-UKF en az bir range-rate hücresinde TUTARLI olmaz | doğru (W0, W1, W2, W6) |
| H3: 60 dk IEKS → SR-UKF, W2'de İYİMSER olur | doğru (r = 160) |

## Önceden yazılan sonuç

Hüküm `NOT_QUALIFIED`. Ön-kayda göre:

1. Filtre incelemesinin 7.3 bölümündeki diğer adaylara dönülür: özyinelemeli güncelleme, sönümlü IPLF ve alt ağırlıklandırma.
2. Kural bu veriyle yeniden ayarlanmaz.
3. IEKS → SR-UKF geçmediği için SR-UKF'nin uzun yay iyimserliği için ayrı bir tanı işi önerilir. SR-UKF büyük öncülde önerilmez.

## Sınırlar

- Tek dönem, iki yörünge, tek istasyon ağı, altı durum, yalnız sentetik ölçüm. Model ve gürültü doğrudur.
- Hücreler aynı rastgele sayıları kullanır; bağımsız kanıt değildirler.
- **IEKS durma testi.** Koordinasyon oturumu `run_lunar_iterated_smoother` için iki kusur buldu. Bu sayıları ben ölçmedim:
  - Belirsiz ilk epok kovaryansında negatif Gauss–Newton azalması `Converged` sayılıyordu. 20 km öncülde, 390 dakikalık
    pencerede 28 geliştirme denemesinin 10'unda görüldü. Düzeltme [PR #169](https://github.com/halici21/lunar-orbit-determination/pull/169)'dadır.
  - `change < tol_sigma` testi, azalması hâlâ 115–786 χ² birimi olan adımları kabul ediyor. 2 km öncüldeki reddedilen pencerelerin
    nedeni budur. Maliyet sınırının altında da aynı test 240. dakikada 2.35'e, 210. dakikada 75'e kadar azalma bırakıyor.
    Bu yüzden kuralın kabul ettiği bir devri de etkileyebilir. PR #169 bu testi değiştirmez.
- Gerçek veride aykırı değer olursa maliyet sınırı devri engeller. Gerçek veri için sınır ayrıca tasarlanmalıdır.

## Dosyalar

- Sürücü: [`wp4_12_ieks_start.py`](../scripts/wp4_12_ieks_start.py); çekirdek: [`wp4_12_handover_core.py`](../scripts/wp4_12_handover_core.py);
  değerlendirme: [`wp4_12_start_evaluation.py`](../scripts/wp4_12_start_evaluation.py).
- Testler: `tests/test_wp4_12_handover_core.py` (L0, 33 test).
- Kayıt: [`wp4_12_ieks_start_confirmation.json`](../results/wp4_12_ieks_start_confirmation.json), `.npz`.
