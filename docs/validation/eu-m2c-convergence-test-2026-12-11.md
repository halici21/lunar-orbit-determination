# EU M2c: gürültü MLE'sinde yakınsama testi — sonuçlar (2026-12-11)

Ön-kayıt: [`eu_m2c_convergence_test_predeclaration.json`](../../studies/phase17/configs/eu_m2c_convergence_test_predeclaration.json)
(taslak `f7ae2d5`, sahip onayı `b085978`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m2c_convergence_test.py`. Değerler:
[`eu_m2c_convergence_test.json`](../../studies/phase17/results/eu_m2c_convergence_test.json)
(provenance: `555d155`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M2. Önceki çalışma:
[EU M2b](eu-m2b-noise-marginal-2026-12-10.md) (FAIL; hükmü değişmez). Yalnız sentetik Level-0 veri kullanıldı;
LRO verisi okunmadı.

## Özet

Soru: `NoiseMLEResult.converged`, kestirimin optimuma uzaklığı hakkında doğru bir ifade midir?

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 iki başlangıçtan gelen uydurmalar yakınsama bildirir | **PASS** | 200 / 200 | 200 / 200 |
| G2 iki başlangıç aynı kestirime ulaşır | **PASS** | 100 / 100; en büyük fark 0.0006 σ | her denemede ≤ 0.04 σ |
| G3 0.1 σ kaydırılmış noktalar reddedilir | **PASS** | 400 / 400 | 400 / 400 |

**Hüküm: PASS.** Kapsam: bu problem, tek gerçek q (1e-8 m²/s³) ve tek gerçek `r_scale` (1).

Yöntem: `converged` artık L-BFGS-B bayrağından gelmez. Üç koşul gerekir: kestirim sınırda değildir, log θ'daki
gözlenen bilgi pozitif tanımlıdır ve kalan Newton adımı her parametrede en çok 0.02 σ'dır. Problem EU M2 ile aynıdır.
Tohum yenidir (20261213, 100 deneme). Başlangıç A: `r_scale` 0.5, q 1e-10. Başlangıç B: `r_scale` 2.0, q 1e-6.

## Hipotez

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: optimizer bayrağı tek başına 200 uydurmanın 1–10'unda yanlış alarm verir | **SUPPORTED** | 4 / 200 `ABNORMAL` (deneme 88 B, 91 B, 95 A, 99 A); dördünde de Newton adımı ≤ 2.9e-4 σ |

Kapı koşusu bu nedenle değişikliğin hedef aldığı durumu içerir.

## Yalnız raporlanan kalemler

- Kalan Newton adımı, 200 uydurma: en büyük 4.1e-4 σ. Bağımsız 1e-2 gradyan adımıyla en büyük 5.6e-4 σ.
- Kaydırılmış noktalarda Newton adımı: 0.084 – 0.118 σ. Bilgi matrisi hepsinde pozitif tanımlıdır.
- %95 Wald kapsaması (başlangıç A): `r_scale` 97, q 95 / 100.
- Uydurma başına filtre koşusu: medyan 73, en çok 223. Uydurma süresi: medyan 102 s, en çok 292 s (8 süreç birlikte).

## Koşunun yürütülmesi

Koşu iki parçadır. İlk parça 01:41 – 02:21 arasında 60 denemeyi kaydetti; bilgisayar kapatılınca durdu (Windows
olayı 1074, Başlat menüsü). İkinci parça aynı commit ve aynı komutla 11:50 – 12:18 arasında kalan 40 denemeyi koştu.
Her deneme kendi tohum akışını kullanır; bölünme sonucu değiştirmez. Kapı değerlerine koşu bitmeden bakılmadı.

## Uygulama sırasında bulunan kusurlar (kapı koşusundan önce)

1. **Tekil bilgi matrisi:** Olabilirliğin yok saydığı bir parametrede `eigvalsh > 0` testi yuvarlama hatasıyla
   geçebiliyordu. Test artık `numpy.linalg.matrix_rank` toleransını kullanır. Bu, ön-kayıttaki "pozitif tanımlı"
   koşulunun sayısal karşılığıdır.
2. **Wald aralığında taşma:** Neredeyse düz bir yönde σ(log q) yaklaşık 1000'dir ve `exp` taşar. Aralık artık `inf`
   ile biter.
3. **Değişen test:** `test_identifiability_labels` içindeki tek yanlı durum varsayılan `ftol` ile sınıra varmadan durdu.
   Test artık `ftol=1e-12` verir; karşılaştırma toleransları değişmedi. Sınıra varmadan durma durumu için ayrı bir test
   eklendi.

## Sınırlar

- **`converged`, parametrenin belirlendiği anlamına gelmez.** Uzaklık σ biriminde ölçülür. Neredeyse düz bir
  olabilirlikte σ çok büyüktür ve test geçer. Bu soru için `profile_likelihood` kullanılır.
- 100 denemede 0 hata, deneme başına hata oranını %95 güvenle %3.0'ın altında sınırlar; sıfır olduğunu göstermez.
- Birden çok maksimumu olan bir olabilirlik sınanmadı.

## Değişmeyenler

Filtre kodu, korumalı dosyalar ve senaryo varsayılanları değişmedi. EU M2 ve EU M2b'nin FAIL hükümleri ve kayıtlı
değerleri değişmez. Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.
