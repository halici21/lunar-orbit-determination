# EU M8: bilgi spektrumu, kuyruk doğruluğu ve koruma dalları — sonuçlar (2026-12-12)

Ön-kayıt: [`eu_m8_information_spectrum_predeclaration.json`](../../studies/phase17/configs/eu_m8_information_spectrum_predeclaration.json)
(taslak `4019525`, sahip onayı `21f2cb4`, kapsam A; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m8_information_spectrum.py`. Değerler:
[`eu_m8_information_spectrum.json`](../../studies/phase17/results/eu_m8_information_spectrum.json)
(provenance: `f7981da`, çalışma ağacı koşunun başında ve sonunda temiz; 29.5 s). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M8.

## Özet

**Hüküm: PASS.** G1, G2 ve G3 ön-kayıttaki sınırların içinde kaldı. G4 kaydı pilotta kaydedilen sınıfları verdi.
İki hipotez de desteklendi.

Üç soru vardı:

1. K_SRP probleminde veri hangi yönleri öncülden iyi belirliyor? K sonsalının ne kadarı öncülden geliyor?
2. Projenin kullandığı kuyruk olasılıkları ve eşikler uçta doğru mu?
3. Dört koruma fonksiyonu sınır girdilerinde ne yapıyor?

| Kapı | Ölçülen | Sınır | Sonuç |
|---|---|---|---|
| G1 spektrum sonsalı ile kesin rasyonel kovaryans (6 durum) | en çok 2.34e-13 | eps·κ(M): 1.39e-12 … 2.29e-9 | PASS |
| G2 birim değişiminde tekil değerler (6 durum × 3 birim) | en çok 1.1e-14 | 10·n·eps = 1.55e-14 | PASS |
| G3 `chi2.sf` (referans ≥ 1e-300) | 6.9e-14 göreli | 1e-13 | PASS |
| G3 `chi2_log_sf` (451 nokta) | 5.8e-11 mutlak | 1e-10 | PASS |
| G3 `chi2_quantile_from_sigma` (σ 1–20, 429 nokta) | 1.2e-14 göreli | 1e-13 | PASS |
| G4 koruma kaydı | 17 geçti, 8 strict xfail (D1–D6) | sınıflar pilotla aynı | kayıt |

## Yöntem

Öncülle beyazlatılmış tasarım `M = W^1/2 H L` ile kurulur (`P0 = L Lᵀ`). Tekil değerler σ_i, verinin bilgisini
öncülün bilgisiyle karşılaştırır. σ_i > 1 olan yönde veri öncülden baskındır. Sonsal kovaryans SVD ile
hesaplanır: `P = L V diag(1/(1+σ²)) Vᵀ Lᵀ`. Normal matris kurulmaz.

Fikstür D25 test fikstürüdür:

- iki yönlü menzil, 1 istasyon, 12 000 s, 120 s adım, 100 ölçüm, σ = 5 m;
- GL1800F 8×8 alan, SRP K_TRUE = 0.01 m²/kg;
- tasarım `[H_x0, H_K]`, gerçek durumda.

Kâhin `phase17_r1cov_core.exact_covariance` fonksiyonudur (Fraction aritmetiği, R1COV).

## Spektrum sonuçları (D25, 7 parametre)

| Durum öncülü | K öncül σ [m²/kg] | κ(M) | Veri baskın yön | K sonsal/öncül σ | K sonsal σ [m²/kg] | K yönünün σ_i |
|---|---|---|---|---|---|---|
| 1 km, 1 m/s | 1.0 | 6.28e3 | 7 | 0.0264 | 0.0265 | 39.4 |
| 1 km, 1 m/s | 0.01 | 9.73e4 | 6 | 0.935 | 0.00935 | 0.377 |
| 1 km, 1 m/s | 0.001 | 9.73e5 | 6 | 0.999 | 0.000999 | 0.0378 |
| 15 km, 5 m/s | 1.0 | 1.06e4 | 7 | 0.0265 | 0.0265 | 36.8 |
| 15 km, 5 m/s | 0.01 | 1.03e6 | 6 | 0.936 | 0.00936 | 0.378 |
| 15 km, 5 m/s | 0.001 | 1.03e7 | 6 | 0.999 | 0.000999 | 0.0378 |

Okuma:

- K öncülü K_TRUE kadar olunca, öncülün baskın olduğu tek yön K yönüdür (K bileşeni 0.9998). Veri K belirsizliğini
  yalnız %6.5 azaltır.
- Geniş öncülde (1.0 m²/kg) veri K'yi baskılar. Ama sonsal σ 0.0265 m²/kg'dır, yani K_TRUE'nun 2.65 katıdır.
  K seviyesi bu yayda **ZAYIF** kalır. Bu sonuç Phase 17-KP1 ve R1M bulgusuyla uyuşur.
- Durum öncülü (1 km ya da 15 km) K sonucunu değiştirmez. Fark 0.0002'den küçüktür.

## Hipotezler

| Hipotez | Ölçülen | Sonuç |
|---|---|---|
| H1: K σ = K_TRUE iken veri baskın yön sayısı 6, K oranı ≥ 0.9 (iki durum öncülü) | 6 ve 6; 0.9354 ve 0.9356 | desteklendi |
| H2: `chi_square_nis_gate` ilk reddi 8.2–8.4 σ arasında (boyut 1, 2, 3, 6) | dört boyutta 8.26 σ | desteklendi |

## Kuyruk bulguları (rapor için)

`chi_square_nis_gate` göreli hatası (boyut 3; referans mpmath, 60 basamak):

| σ | 3 | 4.5 | 5 | 6.5 | 7 | 7.5 | 8 |
|---|---|---|---|---|---|---|---|
| hata | 8.9e-16 | 2.0e-13 | 2.5e-12 | 2.0e-8 | 8.2e-8 | 9.9e-6 | 5.2e-4 |

Neden: fonksiyon önce `1 − q = erf(σ/√2)` değerini kurar. q küçülünce bu değer 1'e yuvarlanır. 8.26 σ'dan sonra
fonksiyon var olan eşiği reddeder. Yeni `chi2_quantile_from_sigma` q'yu doğrudan `erfc` ile kurar. Hatası 20 σ'ya
kadar en çok 1.2e-14'tür. `filters.py` korumalı dosyadır. Bu yüzden düzeltme ayrı bir sahip kararıdır.

`ljung_box_test` p değerleri (tohum 20261219, AR(1) seriler, 10 gecikme):

| Seri | Q | p (mevcut) | `chi2.logsf` | `chi2_log_sf` |
|---|---|---|---|---|
| n 200, φ 0 | 13.2 | 0.211 | −1.556 | −1.556 |
| n 200, φ 0.9 | 703 | 1.33e-144 | −331.3 | −331.3 |
| n 2000, φ 0.99 | 1.82e4 | 0 | −inf | −9059.6 |
| n 20000, φ 0.999 | 1.98e5 | 0 | −inf | −99022.8 |

Karar (beyaz değil) her durumda doğrudur. Ama p = 0 değeri temsil edilemez. `scipy.stats.chi2.logsf` de −inf
verir, çünkü `log(sf)` hesaplar. Gate ızgarasındaki 451 noktanın 163'ünde `chi2.sf` sıfıra düşer.

## Koruma dalları (G4 kaydı)

| Fonksiyon | Doğru | Açık hata | Tasarım gereği | Sessiz yanlış |
|---|---|---|---|---|
| `_cholupdate_lower` | güncelleme, azaltma, sıfır vektör, ölçek 1e±150 | tekil sonuca azaltma | — | D1–D5 |
| `_ensure_psd` | PD girdi, ölçek 1e±150 | NaN, inf | sıfır matris → 1e-12·I; taban eşitlenmiş matriste | — |
| `_refactorize_signed_covariance` | PD sonuç | NaN | belirsiz sonuç uyarıyla tabanlanır | — |
| `_equilibrated_condition` | normal matris 1e160 ve 1e-170, sıfır sütun (inf, 3), NaN (inf, 0) | — | — | D6 |

Kusurlar:

- **D1:** ölçek ≥ 1e154: kareler taşar, sonuç inf olur.
- **D2:** ölçek 1e-160: kareler alt-normal olur, göreli hata 2.1e-5.
- **D3:** ölçek 1e-170: pozitif tanımlı bir güncelleme reddedilir.
- **D4:** çarpanda sıfır köşegen: sıfıra bölme, yanlış sonlu değerler.
- **D5:** vektörde ya da çarpanda NaN/inf: hata vermeden yayılır.
- **D6:** tasarım matrisi 1e200 ölçekte: sütun normları taşar, κ = 31 olan matris için (inf, 0) döner.

Etki: Bu projenin kovaryans çarpanları SI biriminde 1e-6 ile 1e6 arasındadır. Güvenli aralık yaklaşık 1e-154 ile
1e153'tür. D1–D6 hiçbir raporlu sonucu etkilemez. D5 sonradan `assess_ukf_operational_stability` (sonluluk denetimi)
tarafından yakalanır.

## Kullanım

```python
from lunar_od.information_spectrum import information_spectrum
from lunar_od.tail_probability import chi2_log_sf, chi2_quantile_from_sigma

spectrum = information_spectrum(design, weights, prior_root)   # P0 = prior_root @ prior_root.T
spectrum.data_dominant_count, spectrum.posterior_to_prior_sd
chi2_log_sf(18185.8, 10)              # -9059.6; scipy.stats.chi2.logsf gives -inf
chi2_quantile_from_sigma(3, 9.0)      # chi_square_nis_gate refuses from 8.26 sigma
```

## Ön-kayıttan sapma

Yok. Kapı ızgaraları, sınırlar ve hüküm kuralı ön-kayıttaki gibidir.

Testlerde üç oracle düzelttim. Bunlar kapı sınırı değildir:

- `_ensure_psd` tabanı girdinin köşegeniyle denetlenir. Çıktının köşegeniyle yeniden eşitleme en küçük özdeğeri
  1e-5 göreli kaydırır.
- Aynı denetimde yeniden kurma hatası mutlaktır (yaklaşık 4e-16), bu yüzden sınır mutlak yazıldı.
- x = 2000 değerindeki elle tahmin yanlıştı. Beklenen değeri mpmath'tan aldım.

Referans fikstüründe x değerleri, en yakın double değerin kendisinde hesaplandı. İlk üretimde mpmath geometrik
noktayı kullandı. Bu, x = 1e6'da 5.5e-11 kadar bir girdi yuvarlama farkı ekliyordu.

## Sınırlar

- Bilgi tek bir doğrusallaştırma noktasındadır; doğrusalsızlık yoktur.
- Tek fikstür, tek istasyon ve 3.3 saatlik yay kullanıldı. K sonucu genel değildir.
- Koruma kaydı yalnız dört fonksiyonu kapsar.

## Değişmeyenler

`filters.py`, `estimators.py`, `diagnostics.py`, `noise_mle.py` ve senaryo varsayılanları değişmedi. mpmath proje
bağımlılığı olmadı. Fikstürü `uv run --no-project --with mpmath==1.3.0 python tools/make_tail_reference.py`
komutu bir kez üretti.

## Sahipte bekleyen kararlar

1. `chi_square_nis_gate` içinde `chi2.isf(erfc(σ/√2))` kullanımı (korumalı `filters.py`, re-freeze gerekir).
2. D1–D6 düzeltmeleri (`filters.py`, `estimators.py`).
3. `ljung_box_test` sonucuna log p değeri eklenmesi (`diagnostics.py`, hash'li).
