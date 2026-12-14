# EU M7 izleme: QR güncellemesi için yuvarlama kaybı tahmini (2026-12-13)

Program: [ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M7. Sahip bu işi 2026-12-13'te istedi
("ukf_conditioning için QR desteğini ekle"). Önceki bulgular: [EU M7b](eu-m7b-kalman-conditioning-2026-12-11.md)
(izleyici, PASS) ve [EU M7 aşama 2](eu-m7-stage2-srukf-qr-2026-12-12.md) (seçimli QR güncellemesi). Aşama 2 raporu şu
sınırı kaydetti: `ukf_conditioning` güncelleme biçimini okuyamaz ve `"qr"` ile koşan bir çalışmanın kaybını büyük
gösterir. Bu iş o sınırı kaldırır.

Modül: `src/lunar_od/kalman_conditioning.py`. Betik: `studies/phase17/scripts/eu_m7_qr_conditioning_replay.py`.
Değerler: [`eu_m7_qr_conditioning_replay.json`](../../studies/phase17/results/eu_m7_qr_conditioning_replay.json)
(provenance: `a4cbf29`, çalışma ağacı koşunun başında ve sonunda temiz, 8 işçi, 44 s). Bu çalışma kapı değildir;
ön-kayıt yoktur. Kural aynı durumlar üzerinde seçildi. Ölçüm değeri ve LRO verisi okunmadı. `filters.py` değişmedi.

## Özet

- `kalman_conditioning` yeni `covariance_update` anahtarını alır: `"downdate"` (varsayılan, değişmedi) ya da `"qr"`.
- `"qr"` tahmini, `max(prediction_loss(P+), eps sqrt(rho))` değerinin koşan en büyüğüdür. Yalnız saklanan `P+`
  kullanılır; `P-` ve yeniden tahmin gerekmez.
- `ukf_conditioning` çalışmanın `UnscentedTransformConfig` nesnesini alır ve biçimi oradan okur.
- EU M7b'nin 700 durumunda, her güncellemeden sonra değerlendirildiğinde: yeni tahmin 0 kaçırma ve 0 yanlış alarm
  verir. Eski davranış (downdate kuralı) aynı QR çalışmalarında 173 yanlış alarm verir.

## Tasarım

QR biçimi `K S K^T` terimini `P-`'den çıkarmaz. Bu nedenle downdate yolunun `eps rho` kaybını yaşamaz. İki kayıp kalır:

1. Saklanan `P+`'nın depolama kaybı: `prediction_loss(P+) = eps max_i P_ii (P^-1)_ii` (EU M7 modül belgesi).
2. Ön-dizinin yuvarlaması: bir kare kök çarpanı, kovaryansın koşul sayısının karekökünü taşır (Kaminski, Bryson &
   Schmidt 1971, `kaminski1971`; kanıtın bölümü UNVERIFIED). Ölçülen kayıp `eps sqrt(rho)` ile orantılıdır.

İncelenen ve reddedilen seçenekler (aynı 700 durum):

- Yalnız `P+`: kaçırma ve yanlış alarm yok. Ama 111 durumda hata tahminin 10 katından büyük; en büyük oran 7.9e6.
  Bu durumların hepsinde öncül büyük (0.4 – 7 bin km) ve `R` çarpanı küçüktür (1e-6 – 3e-5). Hata `eps sqrt(rho)`
  düzeyindedir (oran 1 – 3).
- `P-` ve `P+` (Joseph kuralı): 33 yanlış alarm. `P-`'nin kaybı güncellemeden sonra `P+`'ya geçmez.
- Downdate kuralı `eps rho`: 173 yanlış alarm. En küçük işaretli hata 1.5e-10'dur.

## Ölçülen değerler

EU M7b durumları (tohum 20261216; geniş 400, yalnız menzil 200, proje 100). Her güncellemede `D_k` (o ana kadarki en
büyük göreli varyans hatası) ve işaret karşılaştırılır. Kaçırma: `D_k > 1e-3` ve işaret yok. Yanlış alarm:
`D_k < 1e-6` ve işaret var. Eşik 1e-4'tür (M7b ile aynı).

| Tahmin | Kaçırılan durum | Yanlış alarm | İşaretsiz en büyük D | İşaretli en küçük D | D / tahmin (son güncelleme): en küçük – medyan – en büyük | 10'u aşan |
|---|---|---|---|---|---|---|
| **modül, `"qr"`** | **0** | **0** | **1.55e-4** | **1.54e-5** | **0.043 – 0.82 – 7.3 (530 durum)** | **0** |
| yalnız `P+` | 0 | 0 | 1.55e-4 | 1.54e-5 | 0.043 – 0.87 – 7.9e6 (501) | 111 |
| `P-` ve `P+` | 0 | 33 | 1.55e-4 | 1.2e-9 | 1.9e-6 – 0.43 – 72 (518) | 1 |
| downdate kuralı (eski) | 0 | 173 | 8.4e-7 | 1.5e-10 | 1.7e-7 – 4.6e-4 – 0.19 (492) | 0 |

Son güncellemede QR hatası: geniş katmanda 25 durum 1e-3'ün üstünde, 334 durum 1e-6'nın altında. Yalnız menzil
katmanında 23 ve 144. Proje katmanında en büyük hata 1.0e-9'dur. Tamamlanmayan özyineleme yoktur.

Pay: işaretsiz en büyük hata 1e-3 sınırının 6.5 kat altındadır. İşaretli en küçük hata 1e-6 sınırının 15 kat
üstündedir. M7b kapı koşusunda SR-UKF downdate payları 4.0 ve 16 idi (`eu_m7b_kalman_conditioning.json`).

## Testler

`tests/test_kalman_conditioning.py` (L0), dört yeni test:

| Test | Sonuç |
|---|---|
| Kapalı biçim: `rho = 1e20`, iyi `P+` | tahmin `eps 1e10 = 2.2e-6`, işaret yok; downdate kuralı işaretler |
| Kötü koşullu `P+` (kayıp 1e-3) bir güncellemede | o güncellemeden sonra işaretli |
| Reddedilen güncelleme | `update_loss = eps`; koşan en büyük korunur |
| Ret yolları | `P-` verilirse, `P+` verilmezse, uzunluk farklıysa, bilinmeyen biçimde hata |
| Üretim QR ve downdate güncellemesi, `Fraction` ile tam Kalman güncellemesi, altı durum, `rho` 1e6 – 1e34 | QR hatası tahminin 0.52 – 3.1 katı (sınır 1/30 – 30); `rho > 1e10` olan dört durumda downdate hatası QR hatasının 1e3 katından büyük |
| Bağdaştırıcı, `run_lunar_ukf` konum ve menzil hızı, `covariance_update="qr"` | biçim `"qr"`, `updated_loss = prediction_loss(result.covariances)`; config verilmezse `"downdate"` |

Sınırın kaynağı: dosyadaki downdate testi de 30 katı kullanır. EU M7'de downdate için ölçülen en büyük hata / tahmin
oranı 8.3'tür; bu çalışmada QR için 7.3'tür.

## Sınırlar

- Kural bu 700 durum üzerinde seçildi. Sonuç bir keşiftir; kapı değildir. Kapı için yeni tohumla bir ön-kayıt ve
  sahip onayı gerekir.
- Tahmin, sigma noktası momentinin yuvarlamasını (`W - I`) içermez. Aşama 2 bu değeri en çok 6.4e-8 ölçtü
  (unscented, α = 1e-3, 1 m öncül). Bu değer 1e-4 eşiğinin çok altındadır.
- Çağıran, çalışmanın config nesnesini yeniden vermelidir. Sonuç güncelleme biçimini saklamaz. Config verilmezse
  tahmin downdate kuralıyla yapılır; bu yön kaybı büyük gösterir, kaçırmaz.
- Sınanan model: altı durumlu doğrusal kovaryans özyinelemesi (M7 yayı) ve kısa bir ay yayında `run_lunar_ukf`.
  DMC, K_SRP ve sapma durumları sınanmadı. `covariance_form="standard"` kapsam dışıdır.
