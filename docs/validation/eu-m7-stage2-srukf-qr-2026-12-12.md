# EU M7 aşama 2: SR-UKF ölçüm güncellemesinde seçimli QR kovaryans güncellemesi (2026-12-12)

Program: [ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M7 aşama 2. Sahip bu kalemi 2026-12-12'de
seçti ("SR-UKF QR güncellemesi"). Sahip korumalı `filters.py` dosyasının yalnız bu değişiklik için yeniden
dondurulmasına izin verdi. Önceki bulgu: [EU M7](eu-m7-kalman-conditioning-2026-12-11.md), H1.
Modül: `src/lunar_od/sqrt_update.py`. Betik: `studies/phase17/scripts/eu_m7_stage2_qr_replay.py`. Değerler:
[`eu_m7_stage2_qr_replay.json`](../../studies/phase17/results/eu_m7_stage2_qr_replay.json) (provenance: `1f413dd`,
çalışma ağacı koşunun başında ve sonunda temiz). Bu çalışma kapı değildir; ön-kayıt yoktur. Ölçüm değeri ve LRO verisi
okunmadı.

## Özet

- `UnscentedTransformConfig.covariance_update` alanı eklendi. Varsayılan `"downdate"` değişmedi. Seçimli `"qr"`,
  SR-UKF sonrası kovaryans çarpanını tek bir QR ile kurar.
- Varsayılan yol bit bit eskisiyle aynıdır. Test, eski fonksiyonun kelimesi kelimesine kopyasıyla 400 rastgele durumu
  karşılaştırır.
- EU M7'nin 212 H1 durumunda QR hatası, Cholesky azaltma (downdate) hatasının en çok 1.2e-4 katıdır. Medyan oran
  6.4e-6'dır. M7 ön-kayıt ölçütü 0.01'dir; hiçbir durum bu sınırı aşmaz.
- `"qr"` yolu bir ara matris pozitif tanımlı değilse hata verir. Yeniden çarpanlara ayırma ve taban değeri yoktur.

## Tasarım

Seçilen biçim: sigma noktası dizisi. Ortak matris `J = [[S, Pzx], [Pxz, Pxx]]` için ön-dizi sütunları
`[[R^1/2, sqrt(wc_i) dz_i], [0, sqrt(wc_i) dx_i]]` olur. Bir QR, `J`'nin alt üçgen çarpanını verir. Sağ alt blok
`B`, `S`'nin Schur tümleyeninin çarpanıdır: `B B^T = Pxx - Pxz S^-1 Pzx`. Negatif ağırlıklı sütunlar
`I - V diag(s^2) V^T` matrisinin simetrik kökü ile çıkar. Bu kök, birbirine yakın iki sayıyı çıkarmaz. Kaynak: Park &
Kailath 1995 dizi biçimi (`park1995`); SR-UKF: Van der Merwe & Wan 2001 (`vandermerwe2001`). Arasaratnam & Haykin 2009
(`arasaratnam2009`) makalesindeki dizinin tam biçimi doğrulanmadı (UNVERIFIED).

Özdeşlik (`W = Σ wc_i w_i w_i^T`, `w_i = L^-1 dx_i`, `P- = L L^T`):

    B B^T = P- - K S K^T + L (W - I) L^T

`W = I` nokta kuralının ikinci moment koşuludur. `L`'den üretilen noktalarda (unscented, cubature3, cubature5) bu
koşul tam olarak sağlanır. O zaman `B B^T = P- - K S K^T` olur. Bu, downdate yolunun sonucudur. `S` ve kazanç `K`
aynıdır. Testler bu özdeşliği `W ≠ I` olan noktalarla da sınar.

Reddedilen biçim: istatistiksel doğrusallaştırma, `[[F, A^T], [0, L]]`, `A = L^-1 Pxz`. Görevin önerdiği bu biçimi
önce kurdum ve ölçtüm. Bu biçim sigma noktalarının yuvarlamasını ölçüm matrisine yükler. Sonrası kovaryans bu hataya
yaklaşık `sqrt(rho)` çarpanıyla duyarlıdır. Seçilen biçim aynı yuvarlamayı öncüle yükler. Doğrusal durumda öncüldeki
göreli hata sonrasına en çok aynı oranda geçer (bilgi biçimi). Aynı 212 durumda ölçülen oranlar:

| Biçim | En büyük QR / downdate oranı | Medyan oran | 0.01'i aşan durum |
|---|---|---|---|
| istatistiksel doğrusallaştırma | 2.3e-2 | 2.3e-4 | 3 / 212 |
| **sigma noktası dizisi (seçilen)** | **1.2e-4** | **6.4e-6** | **0 / 212** |
| M7 prototipi (EU M7 raporu) | 1.1e-4 | 6.3e-6 | 0 / 212 |

## Ölçülen değerler

500 M7 kapı durumunda yeniden koşu (tohum 20261215, aynı yay, 100 basamaklı referans, aynı D ölçütü):

| Kalem | downdate | QR |
|---|---|---|
| proje aralığı, 100 durum, en büyük D | 1.3e-5 | 2.1e-10 |
| QR hatası downdate hatasından büyük değil | — | 498 / 500 |
| tamamlanmayan özyineleme | 0 | 0 |

QR hatasının downdate hatasından büyük olduğu iki durum: wide_080 (8.0e-14 ve 1.0e-13) ve wide_388 (6.6e-14 ve
8.3e-14). İki durumda da hata yuvarlama düzeyindedir.

Testler (`tests/test_sqrt_update.py`, L0; `tests/test_sqrt_update_contract.py`, L7):

| Test | Sonuç |
|---|---|
| Doğrusal Gauss modeli, `Fraction` ile tam Kalman güncellemesi, 4 kural × 4 durum | QR ve downdate D < 1e-12 |
| Schur tümleyeni özdeşliği, 4 kural × 20 durum, `W - I` yaklaşık 1e-4 | sapma < 1e-12 × en büyük öğe |
| Hiperbolik adımın kökü, Pisagor üçlüleriyle tam aritmetik | tam eşitlik |
| M7 kapı durumları wide_155, wide_189, wide_039, wide_194, project_035 (2026-12-14'e kadar wide_250 ve project_043; [amendment-log](../assurance/amendment-log.md)) | QR ≤ 0.01 × downdate, hepsi PASS |
| Doğrusal olmayan menzil ve menzil hızı, 4 kural × 5 ayar × 4 öncül | fark ≤ 10 (eps + ‖W − I‖) ρ |
| Varsayılan yol, eski fonksiyonun kopyasına karşı 400 durum | bit bit aynı |
| Ret yolları: sonlu olmayan girdi, üçgen olmayan çarpan, R, moment, belirsiz `J`, şekil | hepsi hata verir |

Doğrusal olmayan testte ölçülen en büyük fark / `(eps + ‖W − I‖) ρ` oranı 2.1'dir (80 güncelleme). Test sınırı
10'dur. Sınırın kaynağı: downdate için EU M7'de ölçülen en büyük hata / tahmin oranı 8.3'tür.

Bit bit kanıtının kapsamı: unscented α = 0.35 ve 1e-3, cubature3, cubature5; uyarlamalı R, Student-t, Huber, R'ye
göre dayanıklı ağırlık, iki bileşen kapısı, NIS kapısı; sarılan açı artığı; kabul, kısmi kabul ve ret; downdate'in
başarısız olup yeniden çarpanlara ayırdığı dal. Ayrıca `config` verilmeyen çağrı da aynıdır.

Moment yuvarlaması `‖W − I‖₂` (|r| = 1.9e6 m, köşegen öncül 1 m – 100 km): α = 0.35 için 1.4e-15 – 1.7e-11,
α = 1e-3 için 4.2e-13 – 6.4e-8, cubature3 için 2.2e-16 – 4.3e-11, cubature5 için 1.1e-16 – 6.3e-11. Geliştirme
sırasında ilişkili bir öncülde (10 m, cubature5) 1.4e-6 ölçtüm; bu değer betikte kayıtlı değildir (keşif). Ret sınırı
`SIGMA_POINT_MOMENT_TOLERANCE = 1e-3`'tür.

## Sınırlar

- QR biçimi depolama sınırını kaldırmaz. Saklanan bir kovaryansın göreli hatası yaklaşık `eps max_i P_ii (P^-1)_ii`
  kadardır. Downdate hatası 1'i aşan 66 durumda QR hatasının medyanı 2.1e-4, en büyüğü 1.4e3'tür. QR hatası 27
  durumda 1e-3'ü aşar. Bu durumların hepsi geniş katmandadır (öncül 1e4 m – 1e7 m, çoğunda küçük R çarpanı).
- Saklanan sigma noktalarının yuvarlaması (|x|'in ulp'si / yayılım) bir girdi hatasıdır. QR biçimi bu hatayı öncüle
  yükler; büyütmez, ama kaldırmaz.
- Büyük negatif ağırlık (α = 1e-3, `wc0` yaklaşık -1e6) pozitif sütunlarla `J` içinde birbirini götürür. Filtrenin
  kendi `S^1/2` hesabı da aynı kaybı yaşar. Doğrusal olmayan ölçümde `J` pozitif tanımlı olmazsa `"qr"` hata verir;
  downdate yolu ise yeniden çarpanlara ayırır.
- Sınanan model: altı durumlu doğrusal kovaryans özyinelemesi (M7 yayı) ve tek adımlı doğrusal olmayan menzil /
  menzil hızı. DMC, K_SRP, sapma durumları ve tam `run_lunar_ukf` koşusu `"qr"` ile sınanmadı.
- `kalman_conditioning.ukf_conditioning` sonuçtan güncelleme biçimini okuyamaz. `"qr"` ile koşan bir çalışmada
  downdate kaybı tahmini gerçek kayıptan büyük olur.
- `ukf_update` (standart biçim) `"qr"` değerini reddeder.

## Yeniden dondurma (REQ-SW-007)

`src/lunar_od/filters.py`: `2115361d…` → `53f6955e1f7b6de3e09759368c6218ba98e80f0a9d0ebdd8ff0a36d51c12fe16`
(filtrelenmiş checkout, CRLF). Yeni eklemeli tablo: `EU_M7_SRUKF_QR_REFROZEN_CURRENT_TREE_SHA256`
(`examples/r2_measurement_fidelity_validation.py`). Eski kimlik `docs/development/path-migration.json` içinde
`refrozen_history_sha256` listesinde kalır.

## Değişmeyenler

`estimators.py`, `diagnostics.py`, `q_tuning.py`, `adaptive_tuning.py` değişmedi. Hiçbir varsayılan değişmedi.
Hiçbir tolerans gevşemedi; hiçbir test atlanmadı ya da silinmedi; hiçbir golden kayıt değişmedi.
