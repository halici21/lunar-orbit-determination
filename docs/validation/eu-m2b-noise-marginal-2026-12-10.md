# EU M2b: süreç gürültüsü belirsizliğini filtreye katmak — sonuçlar (2026-12-10)

Ön-kayıt: [`eu_m2b_noise_marginal_predeclaration.json`](../../studies/phase17/configs/eu_m2b_noise_marginal_predeclaration.json)
(taslak `05c3fa8`, sahip onayı `e9cc2fa`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m2b_noise_marginal.py`. Değerler:
[`eu_m2b_noise_marginal.json`](../../studies/phase17/results/eu_m2b_noise_marginal.json)
(provenance: `46eb0d6`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M2. Önceki çalışma:
[EU M2](eu-m2-noise-mle-2026-12-10.md) (FAIL; hükmü değişmez). Yalnız sentetik Level-0 veri kullanıldı;
LRO verisi okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1a optimizer yakınsaması | **FAIL** | 96 / 100 | 100 / 100 |
| G1b kalan Newton adımı ≤ 0.02 σ | PASS | 100 / 100; en büyük 0.0013 σ | 100 / 100 |
| G2 %95 aralık kapsaması | **PASS** | `r_scale` 98, q 97 / 100 | [89, 100] |
| G3 ortalama çözümün tutarlılığı | **PASS** | ANEES 5.760 | [5.145, 6.930] |
| G4 büyük hata sayısı (NEES > 16.812) | **PASS** | 2 / 100 | [0, 4] |

**Hüküm: FAIL.** Ön-kayıtlı kural dört kapının da geçmesini ister. G1'in ilk ölçütü geçmedi.

Yöntem: filtre 25 sabit q değeriyle koşar (1e-12 … 1e-6 m²/s³). Çözümler q'nun sonsal olasılığıyla ortalanır.
Öncül √q üzerinde düzdür (Gelman 2006). Ortalama ve kovaryans karışım momentleridir (Magill 1965).
Problem EU M2 ile aynıdır: 1 saatlik ay yayı, gerçek q = 1e-8 m²/s³, 100 deneme. Tohum yenidir (20261212).

## Yalnız raporlanan kalemler

| Çözüm | ANEES | NEES medyanı | En büyük NEES | NEES > 16.812 |
|---|---|---|---|---|
| q üzerinde ortalama (kapı) | 5.760 | 5.219 | 19.4 | 2 |
| MLE nokta kestirimi | 6.779 | 6.333 | 24.6 | 3 |
| Gerçek q ve `r_scale` | 6.251 | 5.750 | 21.8 | 2 |
| Ortalama, log q üzerinde düz öncül | 6.187 | 5.832 | 21.4 | 3 |

- Eşli NEES farkı: ortalama − MLE = −1.018 ± 0.109 (SH). Ortalama − gerçek değerler = −0.490 ± 0.172.
- Medyan kestirim: `r_scale` 0.999, q 9.99e-9 m²/s³. Hiçbir kestirim sınıra dayanmadı. q Wald kapsaması 97 / 100.
- Izgara: uçlardaki en büyük ağırlık 2.5e-6 ve 4.3e-11. Nokta sayısını yarıya indirmek bir denemenin NEES'ini en çok
  0.41 değiştirir.
- Uydurma başına filtre koşusu: medyan 69, en çok 224 (EU M2'de medyan 249).
- Süre: 1 524 s, 8 süreç, AC güç. Deneme kayıtları kesintisizdir (23:14 – 23:39); uyku ya da yeniden başlatma yok.

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: bütün uydurmalar daha az hesapla yakınsar | **NOT SUPPORTED** | Hesap sayısı azaldı (249 → 69), ama 4 uydurma yakınsama bildirmedi |
| H2: ortalamanın ANEES'i MLE'ninkinden küçüktür | **SUPPORTED** | 5.760 < 6.779, eşli fark −1.018 ± 0.109 |
| H3: ortalama tipik denemede biraz kötümserdir | **SUPPORTED** | NEES medyanı 5.219, χ²₆ medyanı 5.348 |

## G3 sonucu nasıl okunmalı

1. Bu tohumda MLE nokta kestiriminin ANEES'i de aralığın içindedir (6.779). EU M2'de 7.897 ile dışındaydı.
   EU M2'nin değerini tek bir uç deneme taşıyordu (q̂ 61 kat küçük). Bu tohumdaki en uç q̂ 13.5 kat küçüktür.
2. Bu nedenle G3 PASS, ortalamanın tutarlı olduğunu gösterir. Nokta kestiriminin bu tohumda yetersiz olduğunu göstermez.
3. Ortalamanın yararını eşli fark gösterir. Bu yarar q̂'nın küçük çıktığı denemelerde en büyüktür (keşifsel tablo).

## Keşifsel ek (ön-kayıtta yok)

Aşağıdaki değerler sonuç görüldükten sonra hesaplandı. Hükmü değiştirmezler.

### G1 neden geçmedi

**Düzeltme (2026-12-11):** Bu bölümün ilk hali tek neden olarak gradyan adımını gösterdi. Bu yanlıştı. Sabit adımla
koşulan 150 görülmüş denemenin (tohum 20261210 ve 20261212) 4'ü yine `ABNORMAL` bitti. Asıl neden aşağıda, madde 4'tedir.

Katkı yapan bir kusur, gradyanın sonlu fark adımıdır. SciPy'nin `3-point` adımı görelidir: h ≈ 6e-6·|u|, u = log θ.
Gerçek `r_scale` 1 olduğundan u = log(`r_scale`) sıfıra yakındır ve h çok küçülür.

| Büyüklük (4 yakınsamayan deneme: 3, 47, 51, 55) | Değer |
|---|---|
| `r_scale` yönündeki adım h | 6.8e-8 – 4.0e-7 |
| Log-olabilirliğin hesap gürültüsü | 2.5e-8 – 4.8e-8 |
| Optimumda yeniden hesaplanan gradyan (aynı h) | 0.11 – 0.59 (mutlak) |
| Aynı gradyan, h = 1e-2 ile | 0.003 – 0.009 (mutlak) |
| Kalan Newton adımı | ≤ 5.5e-4 σ |

1. Gradyan bu yönde gürültüdür. Bu, çizgi aramasını zorlaştırır.
2. Düzeltme denemesi: log θ'da sabit 1e-3 adımlı merkezi fark. 4 deneme ve |log `r_scale`| değeri en küçük olan
   12 yakınsamış deneme yeniden koşuldu. 16 / 16 yakınsadı. Kestirimler en çok 7.6e-4 σ değişti. 4 denemede hesap
   sayısı 214–224'ten 69–79'a indi.
3. EU M2 raporu 50 yakınsamayan uydurmayı yalnız `ftol` ile açıkladı. Bu açıklama eksikti. Pilot 8 denemede 8 yakınsama
   verdiği için kusuru göstermedi.
4. Asıl neden: son kabul edilen adım log-olabilirliği `ftol` eşiğinden (3.4e-6) biraz fazla iyileştirir, bu yüzden
   optimizer durmaz. Kalan iyileşme ise hesap gürültüsünden (yaklaşık 1e-7) küçüktür. Çizgi araması iniş bulamaz ve
   `ABNORMAL` döner. İzlenen 4 denemede son kazanç 5.1e-6 – 2.6e-4 idi; sonraki deneme noktalarının puan farkı
   2e-7'nin altındaydı. `ftol` ya da gradyan adımı bunu tam gideremez: bayrak, optimuma uzaklığı ölçmez.

### q̂ hatasına göre NEES

| log q hatası | Deneme | Ortalama | MLE | Gerçek q |
|---|---|---|---|---|
| < −1 | 8 | 7.54 | 10.15 | 5.08 |
| −1 … 0 | 42 | 6.01 | 7.21 | 6.00 |
| ≥ 0 | 50 | 5.26 | 5.87 | 6.65 |

Ortalama, 100 denemenin 99'unda MLE'den küçük NEES verdi.

## Sonuç

1. Q üzerinde ortalama alan çözüm bu problemde tutarlıdır ve aralıkları kalibredir (G2, G3, G4 PASS).
2. Kestirimler optimumdadır (G1b), ama `converged` bayrağı hâlâ güvenilir değildir (G1a FAIL).
3. `noise_mle` yakınsamayı optimizer bayrağıyla bildirir ve göreli bir gradyan adımı kullanır. İkisi de kusurdur. Bu PR
   onları düzeltmez; düzeltme sonuçtan sonra gelirdi.

## Önerilen sonraki adım (sahip kararı)

Yakınsamayı kalan Newton adımıyla (G1b ölçütü) tanımla ve gradyanı log θ'da sabit adımlı merkezi farka çevir. Yeni
tohum ve kısa bir ön-kayıtla (M2c) yalnız yakınsamayı sına.
Bu raporun FAIL hükmü değişmez.

## Sınırlar

- Tek problem, tek gerçek q ve doğru kurulmuş filtre modeli. Daha küçük q sınanmadı; √q üzerinde düz öncül orada
  kovaryansı kötümser yapabilir.
- Karışım tam Gauss değildir; χ² aralığı onun için yaklaşıktır.
- Öncül, EU M2 verisine bakılarak seçildi; kapı tohumu yenidir.

## Değişmeyenler

Filtre kodu, korumalı dosyalar ve senaryo varsayılanları değişmedi. `noise_mle` durma toleransı 1e-12 yerine 1e-9'dur;
EU M2 betiği 1e-12'yi açıkça verir. Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.
