# EU M7b: düzeltilmiş yuvarlama kaybı izleyicisi — sonuçlar (2026-12-11)

Ön-kayıt: [`eu_m7b_kalman_conditioning_predeclaration.json`](../../studies/phase17/configs/eu_m7b_kalman_conditioning_predeclaration.json)
(taslak `101ad0e`, sahip onayı `3e36937`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m7b_kalman_conditioning.py`. Değerler:
[`eu_m7b_kalman_conditioning.json`](../../studies/phase17/results/eu_m7b_kalman_conditioning.json)
(provenance: `2a72c26`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M7 aşama 1. Ölçüm değeri ve LRO verisi okunmadı.

## Özet

Soru: Düzeltilmiş izleyici, koşu nerede biterse bitsin, önemli basamak kaybını yanlış alarm vermeden işaretler mi?

[EU M7](eu-m7-kalman-conditioning-2026-12-11.md) iki yanlış alarm nedeniyle FAIL aldı; o hüküm değişmez. M7b, EKF
tahminini değiştirir: sonsuz kayıp kuralı kalkar ve tahmin P⁻ yanında güncellenmiş kovaryans P⁺'yı da okur. SR-UKF
tahmini aynıdır. D, bütün yönlerde ve o güncellemeye kadar en büyük göreli varyans hatasıdır. Referans 100 basamaklı
hesaptır.

| Kapı (700 yeni durum) | Sonuç | EKF | SR-UKF | Sınır |
|---|---|---|---|---|
| G1 kaçırılan kayıp (D > 1e-3), her güncellemede | **PASS** | 0 durum | 0 durum | 0 |
| G2 yanlış alarm (D < 1e-6), her güncellemede | **PASS** | 0 durum | 0 durum | 0 |
| G3 proje aralığı, 100 durum | **PASS** | D ≤ 1.3e-9, işaret yok | D ≤ 1.1e-4, işaret yok | D < 1e-3, işaret yok |

**Hüküm: PASS.** Geçerlilik koşulu sağlandı (sınır her hücrede 20 durum):

| Katman | EKF D > 1e-3 | EKF D < 1e-6 | SR-UKF D > 1e-3 | SR-UKF D < 1e-6 |
|---|---|---|---|---|
| geniş, 400 durum | 50 | 262 | 171 | 130 |
| yalnız menzil, 200 durum | 26 | 138 | 57 | 96 |

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: eski EKF tahmini geniş katmanda en az bir yanlış alarm verir | **SUPPORTED** | 25 durum |
| H2: yalnız kural çıkarılırsa en az bir kayıp kaçar | **SUPPORTED** | 41 durum |

Aynı 700 durumda üç EKF tahmini:

| EKF tahmini | Kaçırma olan durum | Yanlış alarm olan durum |
|---|---|---|
| EU M7 | 0 | 25 |
| yalnız kural çıkarılmış | 41 | 0 |
| **M7b (modüldeki)** | **0** | **0** |

Bu kaçırmaların ve yanlış alarmların hepsi ilk güncellemede başlar. Büyük öncül orada bir adımda küçülür.

## Yalnız raporlanan kalemler

| Kalem | EKF | SR-UKF |
|---|---|---|
| D / tahmin: en küçük, medyan, en büyük | 0.071, 0.86, 4.0 (518 durum) | 0.055, 1.9, 7.0 (492 durum) |
| işaretlenmeyen en büyük D (sınır 1e-3) | 1.6e-4 | 2.5e-4 |
| işaretlenen en küçük D (sınır 1e-6) | 3.0e-5 | 1.6e-5 |
| tamamlanmayan özyineleme | 0 | 0 |

Yalnız son güncellemeye bakılınca da kaçırma ve yanlış alarm sıfırdır.

Proje aralığında SR-UKF'nin en büyük hatası 1.1e-4'tür (menzil hızı; öncül 19 km ve 37 m/s, süreç gürültüsü yok). EU
M7'de bu değer 1.3e-5 idi. Fark yeni çekilişten gelir: hata öncülle hızla büyür ve bu durum aralığın üst ucundadır.
1.1e-4 varyans hatası, sigmanın %0.006'sıdır.

## Ön-kayıttan sapma ve koşudan önce bulunan kusur

- Ön-kayıttan sapma yoktur.
- Betiğin puanlaması, kapı koşusundan önce görülmüş durumlarla sınandı. Sınama bir kusur buldu: ilk güncellemedeki
  (indeks 0) bir kaçırma sayılmıyordu. Kusur `2a72c26` içinde, kapı tohumu koşmadan önce düzeldi.

## Sınırlar

- İzleyici yalnız kovaryanstaki yuvarlama hatasını görür. Model hatasını, doğrusallaştırma hatasını ya da yanlış Q ve
  R'yi görmez.
- Tahmin bir üst sınır değildir; gerçek hata tahminin 7 katına kadar çıktı.
- Tek yayın doğrusal kovaryans özyinelemesi ve altı durumlu filtre sınandı. Sapma durumları, DMC ve K_SRP sınanmadı.
- Uyarlamalı ya da dayanıklı R kullanan koşuları izleyici reddeder.

## Değişmeyenler

`filters.py`, `ekf.py`, korumalı dosyalar ve senaryo varsayılanları değişmedi. Sonuç görüldükten sonra hiçbir ölçüt, eşik
ya da tohum değişmedi.
