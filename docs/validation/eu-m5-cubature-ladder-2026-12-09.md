# EU M5 kübatür merdiveni — sonuçlar (2026-12-09)

Ön-kayıt: [`eu_m5_cubature_ladder_predeclaration.json`](../../studies/phase17/configs/eu_m5_cubature_ladder_predeclaration.json)
(taslak `a32fd80`, sahip onayı `72e43e8`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m5_cubature_ladder.py`. Değerler:
[`studies/phase17/results/eu_m5_cubature_ladder.json`](../../studies/phase17/results/eu_m5_cubature_ladder.json)
(provenance: `72e43e8`, çalışma ağacı temiz). Program: [ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M5.
Yalnız sentetik Level-0 veri kullanıldı; LRO verisi okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen |
|---|---|---|
| G1 sağlamlık | **PASS** | CKF3 ve CKF5: 100 denemede 0 istisna, 0 sonlu olmayan durum, tüm güncellemeler kabul, 0 downdate geri dönüş uyarısı |
| G2 ki-kare tutarlılığı | **PASS** | CKF3 ANEES 6.694, ANIS 1.0002; CKF5 ANEES 6.714, ANIS 1.0011; dördü de %99 aralığında |

**Hüküm: PASS.** Ön-kayıtlı kural: G1 ve iki CKF varyantında G2 geçerse PASS.

Problem: F4 G3 problemi, yeni tohum 20261209. 100 km ay yörüngesi, 3 istasyon, menzil/azimut/yükseliş
60 s arayla (61 epok), P0 diag(200 m, 0.2 m/s)², 1 saatlik yay. Dört varyant aynı 100 ölçüm
gerçekleşmesini ve aynı soğuk başlangıcı kullandı.

## Tüm varyantlar

ANEES: son epokta NEES ortalaması, 6 sd/deneme, 100 deneme. %99 aralığı [5.145, 6.930]; %95 aralığı
[5.340, 6.698]. ANIS: ölçüm bileşeni başına NIS ortalaması; %99 aralığı [0.9845, 1.0156].

| Varyant | Nokta | ANEES | %99 | %95 | ANIS | Konum hatası medyan / p95 (m) | Süre (s) |
|---|---|---|---|---|---|---|---|
| UT α = 1e-3 (varsayılan) | 13 | **8.518** | **dışında** | dışında | 1.0098 | 0.407 / 1.124 | 139 |
| UT α = 0.35 | 13 | **6.949** | **dışında** (sınırın %0.3 üstü) | dışında | 1.0033 | 0.358 / 0.868 | 160 |
| CKF3 | 12 | 6.694 | içinde | içinde | 1.0002 | 0.360 / 0.771 | 144 |
| CKF5 | 73 | 6.714 | içinde | dışında | 1.0011 | 0.374 / 0.795 | 814 |

UT satırları ön-kayıtta yalnız raporlanır; kapıya girmez. Süreler ölçülmüştür; makine aynı anda commit
kademesini koşuyordu.

## Beşinci derecenin düzeltmesi (ön-kayıtlı rapor kalemi)

Son durum farkı, CKF5 son kovaryansında Mahalanobis uzunluğu olarak (denemeye göre eşli):

| Fark | Medyan | p95 | En büyük |
|---|---|---|---|
| CKF5 − CKF3 | 0.069 σ | 0.315 σ | 0.465 σ |
| CKF5 − UT α = 0.35 | 0.170 σ | 0.765 σ | 1.128 σ |

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: CKF3, UT α = 0.35 gibi davranır; CKF3 G2'yi geçer | **NOT SUPPORTED** | İkinci kısım doğru (CKF3 içinde). Birinci kısım tutmadı: UT α = 0.35 bu tohumda %99 sınırının hemen üstünde kaldı ve CKF5'e uzaklığı CKF3'ünkünün 2.5 katı (medyan 0.170 σ ile 0.069 σ) |
| H2: CKF5 − CKF3 farkı 1 σ'dan çok küçük; CKF5 G2'yi geçer | **SUPPORTED** | medyan 0.069 σ, en büyük 0.465 σ; CKF5 içinde |
| H3: α = 1e-3 iyimserliği yeni tohumda da çıkar | **SUPPORTED** | ANEES 8.518 > 6.930 (F4'te 7.957) |

## Keşifsel ek (ön-kayıtta yok)

Aşağıdaki değerler sonuç görüldükten sonra aynı ham dosyadan hesaplandı. Kanıt değeri taşımazlar; yalnız
yön gösterirler. Eşli NEES farkı (deneme başına, 100 deneme; ± standart hata):

| Fark | Ortalama ± SH | Medyan |
|---|---|---|
| UT α = 1e-3 − CKF3 | 1.825 ± 0.634 | 0.409 |
| UT α = 0.35 − CKF3 | 0.255 ± 0.115 | 0.048 |
| CKF5 − CKF3 | 0.020 ± 0.031 | 0.003 |

Yorum:

1. CKF5 ile CKF3 arasındaki NEES farkı sıfırdan ayırt edilemiyor. Bu problemde üçüncü dereceden yüksek
   doğrusalsızlık terimleri ölçülebilir bir etki yapmıyor.
2. Bu nedenle α = 1e-3'teki iyimserlik eksik yüksek-mertebe terimlerden gelmiyor. Nokta yayılımının
   küçüklüğünden ve büyük negatif merkez ağırlığından (Wm0 ≈ −1e6) gelen sayısal hassasiyet kaybı
   açıklamayla uyumlu (WP4.4 notu, `UnscentedTransformConfig` docstring). Bu neden burada sınanmadı (BİLİNMİYOR).
3. CKF3'ün 2n noktası, α = 1 ve κ = 0 olan UT'nin merkez dışı noktalarıyla aynıdır. O UT'de merkezin
   ortalama ağırlığı 0'dır, kovaryans ağırlığı β'dır; CKF3'te merkez noktası yoktur. UT α = 0.35 ile CKF3
   arasındaki küçük fark (2.2 SH) yayılımdan ve merkez ağırlıklarından gelebilir; bu ayrım sınanmadı.
4. CKF5'in maliyeti CKF3'ün 5.6 katı (814 s / 144 s); bu problemde karşılığında doğruluk kazancı yok.

## Sınırlar

- Tek problem: 1 saatlik yay, 200 m önsel hata. Daha uzun yaylarda ya da büyük başlangıç hatasında
  doğrusalsızlık büyür; sonuç oraya genellenmez.
- Süreç gürültüsü yok (Q = 0); gerçek dinamik model hatası yok.
- 100 deneme. %99 sınırına yakın değerler (UT α = 0.35: 6.949) tohum değişince sınırın iki yanına düşebilir;
  F4'te aynı ayar 5.756 verdi.

## Değişmeyenler

Hiçbir varsayılan değişmedi: `UnscentedTransformConfig()` hâlâ UT α = 1e-3 kullanır. Varsayılan nokta
kuralı ya da α kararı sahiptedir. Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.
