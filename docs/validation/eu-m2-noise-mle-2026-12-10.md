# EU M2 gürültü parametrelerinin MLE kestirimi — sonuçlar (2026-12-10)

Ön-kayıt: [`eu_m2_noise_mle_predeclaration.json`](../../studies/phase17/configs/eu_m2_noise_mle_predeclaration.json)
(taslak `73433ef`, sahip onayı `04f7653`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m2_noise_mle.py`. Değerler:
[`studies/phase17/results/eu_m2_noise_mle.json`](../../studies/phase17/results/eu_m2_noise_mle.json)
(provenance: `1725904`, çalışma ağacı koşunun başında ve sonunda temiz). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M2. Kod: `src/lunar_od/noise_mle.py`.
Yalnız sentetik Level-0 veri kullanıldı; LRO verisi okunmadı.

## Özet

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 yakınsama | **FAIL** | 100 uydurmanın 50'si optimizer yakınsaması bildirdi | 100 / 100 |
| G2 Wald kapsaması | **PASS** | `r_scale` 93 / 100; `snc_psd_m2_s3` 95 / 100 | [89, 100] |
| G3 MLE ile ayarlı filtrenin tutarlılığı | **FAIL** | ANEES 7.897 | [5.145, 6.930] |

**Hüküm: FAIL.** Ön-kayıtlı kural: G1, G2 ve G3 geçerse PASS, aksi halde FAIL.

Problem: F4 G3 yayı (100 km ay yörüngesi, 3 istasyon, menzil/azimut/yükseliş 60 s arayla, 61 epok,
P0 diag(200 m, 0.2 m/s)²). Gerçek yörüngeye her 60 s adımda bilinen süreç gürültüsü eklendi:
q = 1e-8 m²/s³. Ölçüm gürültüsü istasyon sigmasıdır (`r_scale` = 1). Filtre CKF3 nokta kuralıyla çalıştı.

## Kestirim sonuçları

| Parametre | Gerçek | Medyan kestirim | log hata ortalama / SS | Wald σ(log) medyan |
|---|---|---|---|---|
| `r_scale` | 1 | 1.001 | 0.005 / 0.063 | 0.062 |
| `snc_psd_m2_s3` (m²/s³) | 1e-8 | 9.99e-9 | −0.164 / 0.693 | 0.515 |

Hiçbir kestirim sınıra dayanmadı. log q hatalarının dağılımı sola çarpıktır: medyan −0.001, en uç deneme −4.11
(deneme 99, q̂ = 1.64e-10, gerçeğin 1/61'i).

## Yalnız raporlanan kalemler

| Filtre | ANEES | %99 aralığı [5.145, 6.930] |
|---|---|---|
| Gerçek q ve `r_scale` | 5.977 | içinde |
| MLE | 7.897 | dışında |
| `q_tuning` 4'lü ızgarasının en olası seçimi | 71.501 | dışında |

- Izgara seçimi: Qmedium 67, Qsmall 33 deneme. Hiçbir denemede ızgaranın olabilirliği MLE'ninkini geçmedi.
- q profil olabilirliği (deneme 0–9): 10 / 10 `identified`; olabilirlik-oranı aralığı gerçeği 9 / 10 denemede kapsadı.
- Uydurma başına filtre koşusu: medyan 249, en çok 589. Uydurma süresi: medyan 459 s, en çok 1 145 s
  (8 süreç; makine ilk bölümde başka bir çalışmayı da koşuyordu). Toplam süre 10 274 s.

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: log q Wald kapsaması nominalin altında | **NOT SUPPORTED** | 95 / 100; nominal değerin kendisi |
| H2: `r_scale` iyi belirlenir, kapsaması nominal | **SUPPORTED** | σ(log) 0.062; 93 / 100 kabul bölgesinde |
| H3: ızgara seçimi MLE'den büyük ANEES verir | **SUPPORTED** | 71.5 > 7.9. Ön-kayıttaki neden (ızgarada sürekli beyaz ivme modeli yok) ayrıca sınanmadı |

## Keşifsel ek (ön-kayıtta yok)

Aşağıdaki değerler sonuç görüldükten sonra hesaplandı. Kanıt değeri taşımazlar ve hükmü değiştirmezler.

### G1 neden geçmedi

Kapı kayıtları optimizer mesajını içermiyor; bu bir betik eksiğidir. Bu nedenle tanı, kapı dışı tohum 1'in 6
denemesinde yapıldı (q = 1e-8):

| Büyüklük | "yakınsadı" (4 deneme) | "ABNORMAL" (2 deneme) |
|---|---|---|
| Log-olabilirliğin hesap gürültüsü | 2.9e-8 – 1.6e-7 | 3.0e-8 – 3.8e-8 |
| Kalan Newton adımı (en büyük, σ biriminde) | 2.6e-4 | 3.2e-4 |
| Optimuma kalan log-olabilirlik farkı | ≤ 5.5e-8 | ≤ 5.2e-8 |

1. `ftol` = 1e-12, |l| ≈ 3 400 ile 3.4e-9'luk bir iyileşme ister. Filtrenin hesap gürültüsü bunun yaklaşık
   9–47 katıdır. Çizgi araması bu düzeyde iyileşme bulamayınca L-BFGS-B `ABNORMAL` döndürür.
2. Tohum 1'de iki grup da optimuma aynı derecede yakındır (< 0.001 σ). Yani bayrak, kestirimin kalitesini değil,
   fazla sıkı durma ölçütünü gösterir.
3. Kapı tohumunun yakınsamayan 50 denemesinde Newton adımı ölçülmedi. Dolaylı gösterge: bu denemelerde log q
   hatasının SS'si 0.530, yakınsayanlarda 0.830; medyan Wald σ'ları 0.522 ve 0.513.

### G3 neden geçmedi

1. ANEES'i tek bir deneme taşıyor: deneme 99'un NEES'i 120.1. Bu deneme çıkarılırsa ANEES 6.763 olur.
   Aynı denemede gerçek q ile NEES 9.5'tir.
2. Etki, q̂'nın çok küçük çıktığı denemelerde toplanıyor:

| log q hatası | Deneme | NEES ortalaması (MLE) | NEES ortalaması (gerçek q) |
|---|---|---|---|
| < −1 | 5 | 38.13 | 7.75 |
| −1 … 0 | 46 | 7.52 | 5.99 |
| ≥ 0 | 49 | 5.17 | 5.78 |

3. Yorum: filtre q̂'yı kesin bilinen değer gibi kullanır. 61 epokta log q belirsizliği yaklaşık 0.5'tir.
   q̂ küçük çıkınca filtre kendine gereğinden çok güvenir. Filtre modeli doğrudur: gerçek q ile ANEES aralığın
   içindedir. Eşli fark (MLE − gerçek) 1.92 ± 1.13 (SH) olduğu için ortalama etki bu veriyle kesin değildir.
   NEES'in medyanı 5.93'tür (χ²₆ medyanı 5.35).

## Sonuç

1. MLE, gerçek değerleri medyanda doğru buluyor ve %95 Wald aralıkları bu problemde kalibre (G2 PASS).
2. MLE'nin nokta kestirimini filtreye doğrudan vermek, kısa yayda seyrek ama büyük iyimserlik üretebiliyor (G3 FAIL).
3. MLE, 4'lü ızgaradan çok daha tutarlı (ANEES 7.9'a karşı 71.5). Bu, yalnız raporlanan bir karşılaştırmadır.
4. `converged` bayrağı bugünkü `ftol` ile güvenilir bir kalite göstergesi değildir (G1 FAIL).

## Önerilen sonraki adımlar (sahip kararı)

1. `ftol` değerini hesap gürültüsünün üstüne çıkar ve deneme kayıtlarına optimizer mesajını ekle.
2. q belirsizliğini filtreye taşı. Seçenekler: log q'ya öncül ekleyen MAP kestirimi ya da q aralığı üzerinde ortalama.
3. Yeni tohum ve yeni ön-kayıtla M2b kapısını koş. Bu raporun FAIL hükmü değişmez.

## Yürütme kaydı

İlk kapı koşusu (`04f7653`, 2026-12-09 15:41, tek süreç) kayboldu: Windows güncellemesi bilgisayarı 2026-12-10
03:40'ta yeniden başlattı. Betik ara sonuç yazmıyordu; hiçbir sonuç kalmadı ve görülmedi. Ön-kayda sonuçtan önce
yürütme notu eklendi (`1725904`): paralel süreçler ve deneme başına kayıt. Bu, onaylanan bütçe metnindeki
"tek süreç" ifadesinden ayrılır. Veri, tohum, kestirici, kapılar ve hüküm kuralı değişmedi. İkinci koşu
2026-12-10 14:11 – 17:02 arasında kesintisiz tamamlandı.

## Sınırlar

- Tek problem: 1 saatlik yay, tek gerçek q. Daha küçük q'da belirlenebilirlik zayıftır (pilot: 1e-10'da σ(log q) 0.95).
- Filtre modeli doğru kurulmuştur. Gerçek veride model hatası olur ve q bu hatayı da emer.
- 100 denemede G2'nin üst ucu 100'dür; aşırı geniş aralıklar bu kapıyla ayırt edilemez.

## Değişmeyenler

Hiçbir varsayılan değişmedi. Sonuç görüldükten sonra hiçbir ölçüt, eşik ya da tohum değişmedi.
