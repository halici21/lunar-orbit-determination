# EU M7 (aşama 1): Kalman koşusunda yuvarlama kaybı izleyicisi — sonuçlar (2026-12-11)

Ön-kayıt: [`eu_m7_kalman_conditioning_predeclaration.json`](../../studies/phase17/configs/eu_m7_kalman_conditioning_predeclaration.json)
(taslak `05535bb`, sahip onayı `8af8f37`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m7_kalman_conditioning.py`. Değerler:
[`eu_m7_kalman_conditioning.json`](../../studies/phase17/results/eu_m7_kalman_conditioning.json)
(provenance: `4ceb3d9`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M7. Ölçüm değeri ve LRO verisi okunmadı.

## Özet

Soru 1: İzleyici, kovaryansında önemli basamak kaybı olan her koşuyu yanlış alarm vermeden işaretler mi?
Soru 2: EKF ve SR-UKF, projenin öncülleri ve ölçüm gürültüsüyle basamak kaybeder mi?

D, bir durumun 183 güncellemesinde ve bütün yönlerde en büyük göreli varyans hatasıdır. Referans, aynı
özyinelemenin 100 basamaklı ondalık hesabıdır.

| Kapı | Sonuç | EKF | SR-UKF | Sınır |
|---|---|---|---|---|
| G1 kaçırılan kayıp (D > 1e-3) | **PASS** | 0 / 49 | 0 / 167 | 0 |
| G2 yanlış alarm (D < 1e-6) | **FAIL** | **2 / 371** | 0 / 222 | 0 |
| G3 proje aralığı, 100 durum | **PASS** | D ≤ 1.2e-8, işaret yok | D ≤ 1.3e-5, işaret yok | D < 1e-3, işaret yok |

**Hüküm: FAIL.** Neden yalnız G2'dir. Geçerlilik koşulu sağlandı (her sınıfta en az 136 ve 49 durum; sınır 20).

Soru 2'nin yanıtı: 20 km'ye kadar konum öncülünde iki filtre de önemli basamak kaybetmez.

## Yanlış alarmlar

| Durum | Öncül konum σ | R çarpanı | D (EKF) | `prediction_loss` | eps·ρ |
|---|---|---|---|---|---|
| wide_022 (konum) | 147 km | 4.5e-7 | 4.8e-7 | 1.9e-6 | 82 |
| wide_338 (konum) | 61 km | 2.6e-7 | 3.8e-7 | 2.1e-7 | 25 |

İki durumda da alarmı tek bir kural üretti: eps·ρ ≥ 1 olunca EKF kayıp tahmini sonsuz olur. S, R'yi artık taşımaz;
ancak bu iki durumda kovaryans hatası yine küçük kaldı.

**Kapı sonrası çözümleme (keşif; hükmü değiştirmez).** Aynı 500 durumda kuralın etkisi:

| EKF tahmini | İşaretlenen | Kaçırılan | Yanlış alarm |
|---|---|---|---|
| onaylı tanım | 79 | 0 | 2 |
| kural olmadan, yalnız `prediction_loss` | 71 | 0 | 0 |
| yalnız kural | 62 | 4 | 2 |

Kural tek başına sekiz durumu işaretledi; bu durumlarda D 3.8e-7 ile 9.3e-5 arasındadır. Kuralın çıkarılması yeni bir
ön-kayıt ve yeni tohum ister; aynı durumlarda yeniden hüküm verilemez.

**Ek (2026-12-11, keşif):** Kuralı yalnız çıkarmak yetmez. Yukarıdaki tablo yalnız yayın sonuna bakar. Koşu daha erken
biterse kuralsız tahmin, 500 durumun 25'inde kaybı kaçırır. Güncellenmiş kovaryans P⁺ da okununca hem kaçırma hem yanlış
alarm sıfırdır. Bu tanımı EU M7b sınar
([`eu_m7b_kalman_conditioning_predeclaration.json`](../../studies/phase17/configs/eu_m7b_kalman_conditioning_predeclaration.json)).

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: QR güncellemesinin D değeri SR-UKF'ninkinin en çok 0.01 katıdır | **SUPPORTED** | 212 durum; en büyük oran 1.1e-4, medyan 6.3e-6 |
| H2: bilgi formunun medyan D değeri Joseph formununkinden küçük değildir | **SUPPORTED** | 8.6e-10 ve 4.4e-10 (484 durum); bilgi formu 16 durumda hiç sonuç vermedi |

## Yalnız raporlanan kalemler

R çarpanı 1 iken en büyük D (iki katmanın birleşimi, öncül konum σ onluğuna göre):

| Öncül konum σ | EKF, konum | SR-UKF, konum | EKF, menzil hızı | SR-UKF, menzil hızı | QR, menzil hızı |
|---|---|---|---|---|---|
| 100 m – 1 km | 3.0e-12 | 5.3e-9 | 6.5e-12 | 3.8e-7 | 2.2e-11 |
| 1 – 10 km | 9.2e-10 | 5.7e-7 | 4.3e-10 | 5.7e-5 | 4.0e-10 |
| 10 – 100 km | 2.9e-8 | 4.5e-5 | 1.4e-8 | 9.1e-4 | 2.9e-9 |
| 100 – 1000 km | 7.0e-6 | 4.7e-3 | 5.9e-6 | **0.11** | 1.9e-6 |
| 1000 – 10 000 km | 3.4e-3 | 0.068 | 5.9e-4 | **21** | 3.1e-4 |

- D / tahmin oranı (tahmin 1e-12 ile 1e-2 arasında): EKF 0.14 – 2.9, medyan 0.73; SR-UKF 0.051 – 8.3, medyan 1.8.
- İşaretlenmeyen durumlarda en büyük D: EKF 1.4e-4, SR-UKF 1.9e-4.
- SR-UKF'nin en az bir güncellemesini yeniden çarpanlara ayırdığı durum sayısı: 46 / 500.
- Gerçek doğrusal olmayan koşular (EU M2 yayı, görülmüş bir deneme): tahmin EKF'de en çok 2.0e-11, SR-UKF'de en çok
  6.8e-9; işaret yok.

## Yorum

SR-UKF'nin kaybı eps·ρ'yu izler; ρ, bir güncellemenin varyansı küçülttüğü en büyük çarpandır. Aynı öngörüyü kullanan QR
güncellemesi bu kaybı göstermez. Bu nedenle kaybın kaynağı Cholesky azaltma adımıdır. Kayıp, 100 km'nin üstündeki
öncülle yapılan bir soğuk başlangıçta önem kazanır.

## Sınırlar

- İzleyici yalnız kovaryanstaki yuvarlama hatasını görür. Model hatasını, doğrusallaştırma hatasını ya da yanlış Q ve
  R'yi görmez.
- EKF tahmini, bir güncellemenin kaybını sonraki P⁻ içinde görür. Son güncelleme bu nedenle kapsam dışıdır. Bunu bir
  test gösterdi (iki durumlu model, hata 3e-4). Pilottaki 17 568 ay güncellemesinde böyle bir kaçırma yoktu.
- Altı durumlu filtre ve doğrusal kovaryans özyinelemesi sınandı. Sapma durumları, DMC ve K_SRP sınanmadı.
- Phase 17-R1M'deki K_SRP σ kusuru yığın kestiricinin normal matrisindeydi; bu izleyici o matrisi okumaz.

## Değişmeyenler

`filters.py`, `ekf.py`, korumalı dosyalar ve senaryo varsayılanları değişmedi. Sonuç görüldükten sonra hiçbir ölçüt, eşik
ya da tohum değişmedi. Modülün tanımı da onaylandığı gibidir; koşudan sonra yalnız docstring'e bulunan kusur eklendi.
