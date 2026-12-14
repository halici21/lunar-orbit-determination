# WP5.5 ikinci gerçek veri seti — ön-kayıt ve plan (sahip onaylı 2026-12-09)

Makine okunur kayıt: [`wp5_5_second_dataset_predeclaration.json`](wp5_5_second_dataset_predeclaration.json).
Konu: `origin/main` `dfb24c1`. Dal: `f5/wp5-5-second-dataset`.

Taslağı `6756959` ile yazdım. O anda hiçbir veri dosyasını indirmemiş ve açmamıştım.
Okuyucu kodu yoktu. Bu çalışmanın hiçbir sayısını hesaplamamıştım.

**Sahip onayı (2026-12-09, üst oturum sözcüğü sözcüğüne aktardı): "Approve download + plan".**
Onay şunları kapsar: indirme listesi yazıldığı gibi; ön-kayıt ve plan yazıldığı gibi;
GRAIL seçimi, 2012-062 / 2012-100 günleri (yedek 2012-122) ve GL1800F derece 300.
Gerçek veri parçasını fixture olarak commit etmek ayrı sahip onayı ister.
Onayı indirmeden ve hiçbir veri değerini okumadan önce bu commit ile kaydettim.

## 1. Görev

[V&V programı](../../../docs/plans/active/vv-program.md) F5 tablosu, WP5.5:
GRAIL veya LRO DSN TRK-2-34 okuyucusu, JPL yeniden yapılandırılmış SPK ile karşılaştırma,
`test_grail_real_doppler_residual_rms` (L5; RMS < 0.1 mm/s, Ljung–Box p > 0.01). Kabul: ≥ 2 bağımsız gerçek yay.

## 2. Önceden bilinenler

- Depoda TRK-2-34 kodu yok. UTDF okuyucusu `src/lunar_od/utdf.py` var (WP5.6, A1 dedektörü).
- Üretim kodu DSN sayılan Doppler'i destekler: `barycentric_dsn_media`, `UplinkRamp`, `dsn_stations`.
- `lunar_od.diagnostics.ljung_box_test` var (WP4.6).
- Diskteki gerçek takip verisi yalnız LRO UTDF'dir: `lro_data/trk/lro_no_01/` altında 2009260–2009263 ve 2009285 günleri. Hold-out günlerinin dosyaları diskte yok. Bu çalışma onları okumaz.
- Diskteki SPK: LRO SPK'ları (`lro_data/spk/`). GRAIL verisi ve GRAIL SPK'sı diskte yok.
- Çekirdekler `~/Documents/mice/kernels` altında: DE440, `earth_000101_270128_261102.bpc` (2012'yi kapsar), `naif0012.tls`, Ay PA DE440 çifti.
- Web'de yalnız dizin listelerini, PDS etiketlerini, MD5 listelerini, HTTP HEAD boyutlarını ve TRK-2-34 belge metnini okudum.

## 3. Veri seti seçimi: GRAIL

- **LRO TRK-2-34 yok.** LRO radyo bilim arşivi (SIS: `lro_data/doc/lrors_arch_sis.htm`) USN/White Sands UTDF, hava, küçük kuvvet, lazer menzil ve SPK dosyaları içerir. SIS'e göre DSN yalnız devreye almada kullanıldı. Arşivde TRK-2-34 ürünü yok.
- **GRAIL RSS EDR (`GRAIL-L-RSS-2-EDR-V1.0`, cilt `grail_0201`)** DSN TNF dosyalarını içerir. TNF biçimi TRK-2-34'tür (820-013, Rev J-1; ciltte `document/tnfsis.txt`).
- Aynı ciltte her günün ODF dosyası var. JPL ODF'yi TNF'den üretir. ODF bu yüzden okuyucu için bağımsız bir kâhindir.
- PDS her iki cilt için MD5 listesi yayımlar. NAIF SPK için sağlama tablosu yayımlar.
- JPL GRAIL bilim ekibinin SPK'sı `grail_120301_120529_sci_v02.bsp` birincil görevin tamamını kapsar. Etikete göre 900c9a gravite modeline dayanır (2014).

## 4. Yaylar ve bağımsızlık

| Yay | Uydu | UTC günü | DSN istasyonları (ODF etiketi) | Rol |
|---|---|---|---|---|
| A1 | GRAIL-A | 2012-03-02 (062) | 24, 34, 54 | birincil |
| A2 | GRAIL-B | 2012-04-09 (100) | 65, 24, 54 | birincil |
| R1 | GRAIL-A | 2012-05-01 (122) | 34, 65, 24 | yedek |

- Her yay bir UTC günüdür: [00:00, 24:00).
- Her yayı ayrı kestiririm. Ortak parametre ve ortak önsel yok.
- A1 ile A2 farklı uydudur ve aralarında 38 gün var. R1, A1'den 60 gün sonradır.
- Üç gün de birincil haritalama evresindedir (2012-03-01…2012-05-29). Üçü de 2012-06-30 artık saniyesinden öncedir.
- Günleri `lunar_od.dsn_stations` tablosunda olmayan istasyon (ör. DSS-27) içermeyecek biçimde seçtim.
- R1 yalnız bir birincil yay G0'ı (veri yeterliliği) geçemezse açılır. Bir artık değeri R1'i hiçbir zaman devreye sokmaz.

**LRO hold-out'tan bağımsızlık.** Bu çalışma yalnız yeni GRAIL veri klasöründeki dosyaları okur.
Hold-out günleri (2009264–2009267) ve dışlanan 2009268 ne okunur ne listelenir.
Uydu, yıl, arşiv, ağ ve biçim farklıdır. WP5.5 LRO hattının hiçbir modelini, önselini, ayıklama kuralını veya çözücüsünü değiştirmez.
Bir WP5.5 bulgusu ileride böyle bir değişikliğe yol açarsa, WP5.4 ön-kaydı bunu "WP5.5 sonrası değişiklik" diye yazar.

## 5. İndirme listesi (onay bekliyor)

Hedef klasör: `C:\Users\erayh\Documents\Python\lunar-orbit-determination\grail_data\wp5_5\` (yeni, boş, depoların dışında).
Alt klasörler: `tnf/`, `odf/`, `thr/`, `spk/`.

| Dosya | Bayt (ölçülen) | MD5 | Kaynak |
|---|---:|---|---|
| `gralugf2012_062_0025smmmv1.tnf` (A1) | 101 125 184 | `391299664906237EC12C2E9DF82E228A` | PDS Geo `grail_0201/tnf/` |
| `grblugf2012_100_0325smmmv1.tnf` (A2) | 64 763 848 | `23B7ADC0C1619DD3BE97AE9EE071E0D6` | PDS Geo `grail_0201/tnf/` |
| `gralugf2012_122_1015smmmv1.tnf` (R1) | 49 094 102 | `649A3CDFED5C4FB6CFE888B16F1BB715` | PDS Geo `grail_0201/tnf/` |
| `gralugf2012_062_0141smmmv1.odf` (A1 kâhin) | 3 628 800 | `4E99A949B9455D075ED8D2C4D2EE6BEC` | PDS Geo `grail_0201/odf/` |
| `grblugf2012_100_0434smmmv1.odf` (A2 kâhin) | 2 338 560 | `2F859C30201BA2095FEA9B1E6474437B` | PDS Geo `grail_0201/odf/` |
| `gralugf2012_122_1113smmmv1.odf` (R1 kâhin) | 1 878 912 | `8DBE8EEE17A3945E5ED16A0CC6F3C858` | PDS Geo `grail_0201/odf/` |
| `thr1b_2012_03_02_a_04.asc` (A1 itici) | 1 906 | `A309642370259AFA4691AD8E4E6B6127` | PDS Geo `grail_0101/level_1b/2012_03_02/` |
| `thr1b_2012_04_09_b_04.asc` (A2 itici) | 987 | `199A846593EFC5EBD22C9F9EC39DC60F` | PDS Geo `grail_0101/level_1b/2012_04_09/` |
| `thr1b_2012_05_01_a_04.asc` (R1 itici) | 987 | `83C3DE3CB11479BEC097F9F81EC77C0B` | PDS Geo `grail_0101/level_1b/2012_05_01/` |
| `grail_120301_120529_sci_v02.bsp` (JPL SPK) | 419 504 128 | `b67490df5ae1a0ed7999177a347001d8` | NAIF `grail-l-spice-6-v1.0/grlsp_1000/data/spk/` |

Her dosyanın PDS etiketi (`.lbl`) de listeye dahildir. Etiketlerin toplamı yaklaşık 40 kB'dır.
Tam URL'ler ve etiket MD5'leri JSON kaydındadır.
**Toplam: 642 510 441 bayt (≈ 642.5 MB), ölçülen boyutlardan.**

URL kökleri:
- `https://pds-geosciences.wustl.edu/grail/grail-l-rss-2-edr-v1/grail_0201/`
- `https://pds-geosciences.wustl.edu/grail/grail-l-lgrs-3-cdr-v1/grail_0101/`
- `https://naif.jpl.nasa.gov/pub/naif/pds/data/grail-l-spice-6-v1.0/grlsp_1000/`

Onaydan sonra:
1. Her dosyayı bir kez `curl --fail` ile kendi alt klasörüne indir.
2. MD5'i kaynak listesiyle karşılaştır. Uyuşmazlık işi durdurur.
3. SHA-256 hesapla. `studies/phase17/configs/wp5_5_grail_data_manifest.json` dosyasını commit et.
4. Veri dosyası commit etme. Gerçek veriden fixture parçası yalnız sahibin ayrı onayıyla commit edilir.

## 6. Okuyucu tasarımı

- Modül: `src/lunar_od/trk234.py` (yeni, io katmanı, ≲ 400 satır; WP6.3 ile ortak).
- Çerçeveleme (820-013 TRK-2-34 Rev J-1): dosya, izleme verisi SFDU'larının dizisidir. Her SFDU şunları içerir:
  20 baytlık SFDU etiketi (`NJPL`, sürüm `2`, sınıf `I`, `C123`–`C127`, big-endian UI-8 uzunluk),
  birleştirme CHDO etiketi, birincil CHDO (tip 2; büyük sınıf 6, küçük sınıf 14; biçim kodu veri tipini verir),
  bir ikincil CHDO (132–136) ve veri tipinin izleme CHDO'su.
- Okuyucu dosyayı uzunluk alanlarıyla yürür. Her sabit değeri denetler.
  Yanlış yetki/sürüm/sınıf, dosyayı aşan uzunluk, yarım kalan son SFDU veya bilinmeyen CHDO tipi hata verir (fail-closed).
- Çözülen veri tipleri:
  - DT9 rampa → `UplinkRamp` (istasyon başına).
  - DT17 toplam sayım fazı → sayılan Doppler. Birincil gözlem budur.
  - DT6 Doppler sayımı → yalnız DT17 olmayan istasyon/geçişte yedek. Seçim günlüğe yazılır.
  - İkincil CHDO: uydu kimliği, uplink/downlink istasyonu, bantlar, yol sayısı, geçerlilik bayrakları.
  - Diğer tipler (0–5, 7, 8, 10–16) çerçevelenir, sayılır, çözülmez.
- Doppler oluşturma: 10 s'lik örtüşmeyen sayım aralıkları. Uç noktaları 10 s'nin tam katı alma zamanlarındaki DT17 örnekleridir.
  f_ref, bias ve işaret kuralını TRK-2-34 Tablo 3-23 notlarından ve Moyer (2000) bölüm 13'ten alırım.
  Denklem numaralarını ODF karşılaştırmasından önce modül docstring'ine yazarım.
- Yalnız iki yollu veri: uplink istasyonu = downlink istasyonu. Üç ve tek yollu veri sayılır, dışlanır.
- Ayıklama: WP5.6 A1 dedektörünü biçimden bağımsız bir fonksiyona çıkarırım. `check_doppler_counts` bit bit aynı kalır.
  Değerler WP5.6'nınkidir: 0.020 m/s, pencere 4, en az 6 komşu.
  Ek kodlar: GAP (> 60 s), RATE_OUT_OF_RANGE (> 3000 m/s), INVALID_FLAG, NOT_TWO_WAY, STATION_NOT_IN_TABLE,
  OUTSIDE_WINDOW, ELEVATION_BELOW_MASK (10°), THRUSTER (THR1B olayına 60 s'den yakın).
  Artığa dayalı ayıklama yok: ne fit öncesinde ne fit sonrasında.
- ODF kâhini: `src/lunar_od/odf.py` (yeni, küçük; TRK-2-18 36 baytlık kayıtlar). Yalnız test kâhini olarak kullanılır.
- Testler: `tests/test_trk234.py`, `tests/test_odf.py`. Testte üretilen sentetik SFDU'lar kullanılır. Gerçek veri yok.

## 7. Model (dondurulmuş hat)

- Üretim kodu: `src/lunar_od`, `dfb24c1`. Okuyucu, ODF kâhini ve sürücü yeni koddur.
- `pipeline_commit` faz 2'de belirlenir: R1–R3 geçince ayrı bir commit bu SHA'yı JSON ve MD dosyasına yazar.
- `pipeline_commit` = `33c96780da6cbc2936a98bb77a91fb6da9bb7594` (2026-12-09, hiçbir artık hesaplanmadan önce). R1 ve R3 GEÇTİ. R2 hesaplandığı gibi KALDI: ODF 1 s sayım uçları yarım saniyededir ve TNF fazı bu anları içermez; ODF rampa hızı 1e-9 Hz/s'ye yuvarlanır. Okuyucu hatası değildir. Kapı değişmedi. Sahip kararı bekleniyor.
  Bu commit başka bir şey değiştirmez. Sonra D1, C1, G1–G3'ü hesaplayan koddaki her değişiklik bir amendment-log satırıdır.
- Sürücü: `studies/phase17/scripts/wp5_5_grail_od.py`. `phase_f2_lro_od.py`'nin sayısal ayarlarını import eder:
  A1 FD duyarlılıkları, `_fit_trf`, MAX_ITER 30, rtol/atol 1e-12/1e-13, bağıl Gauss–Newton durdurma 1e-3 χ².
- Dinamik (F2p/F2h modeli): GL1800F derece ve mertebe 300, `MOON_PA_DE440`; DE440 Dünya ve Güneş nokta kütleleri;
  koni gölgeli top SRP, K_SRP kestirilir (başlangıç 0.01 m²/kg, K ≥ 0);
  iz yönünde yörünge başına bir kez ampirik ivme C_T, S_T, önsel N(0, 1e-8 m/s²); çapraz yön kestirilmez; ızgara 10 s.
- Kestirilen parametreler (yay başına 9): epok durumu (6, önsel yok), K_SRP, C_T, S_T. Doppler bias yok.
- Başlangıç: epok = ilk kullanılabilir aralık − 120 s. İlk tahmin = sci_v02 SPK durumu + F2 OFFSET (1000 m, 1 m/s).
- Ölçüm: `barycentric_dsn_media` (SSB ışık zamanı, Güneş ve Dünya Shapiro, iklimsel troposfer ve iyonosfer),
  `dsn_stations` istasyonları (810-005 301 Rev P, ITRF93), DT9 rampaları, S-bant dönüş oranı 240/221,
  sayım aralığı 10 s, transponder gecikmesi 0, saat ofseti 0, ağırlık σ = 0.1 mm/s.
- Çekirdekler: `naif0012`, DE440, `gm_de440`, Ay PA DE440 çifti, Dünya yönelimi MEASURED profili, sci_v02 SPK (yalnız bu çalışma).
  GRAIL-A/B NAIF kimlikleri −177/−181: UNVERIFIED. Faz 2'de SPK yorumlarından okunur.
- Elevasyon maskesi 10°. Maskeyi referans SPK yörüngesinden hesaplarım. Böylece maske fit'e bağlı değildir.

## 8. Metrikler

- **Artık:** gözlenen − hesaplanan (m/s eşdeğeri), yakınsamış parametrelerde, her kullanılabilir aralık, ağırlıksız, ortalama çıkarılmadan.
- **RMS:** yayın tüm kullanılabilir aralıkları üzerinden.
- **Ljung–Box:** geçiş başına (bir istasyon, > 300 s boşluk yeni geçiş başlatır, ≥ 60 aralıklı geçişler),
  `ljung_box_test(max_lag=10, fitted_parameters=0)`. Yay istatistiği: Q'ların toplamı, dof'ların toplamı, p = χ²(Q, dof) kuyruğu.
  < 60 aralıklı geçişler testten çıkar, RMS'ten çıkmaz.
- **D1 (SPK tekrar oynatma):** aynı gözlem sci_v02 SPK yörüngesi boyunca, kestirim yok. RMS, Ljung–Box p, geçiş ortalaması ve std.
  Ölçüm modeli ve okuyucu hatasını dinamik hatasından ayırır.
- **C1 (yörünge farkı):** fit yörüngesi − sci_v02 SPK, 10 s ızgarada, SPK yörüngesinin RIC çerçevesinde. Bileşen başına RMS ve maks, 3B RMS.

## 9. Kapılar

| Kapı | Tanım |
|---|---|
| R1_TNF_FRAMING | Her TNF dosyasının her SFDU'su hatasız çerçevelenir, dosya tam tüketilir. Veri tipi, istasyon, uydu, bant sayıları raporlanır. İki yollu S-bant DT17 kayıtlarının uydu kimliği dosyanın uydusuyla eşleşir. |
| R2_TNF_VS_ODF | Yay penceresindeki her ODF iki yollu Doppler kaydı için TNF'den türetilen Doppler (aynı istasyon, alma zamanı, sayım süresi) ≤ 1e-6 Hz uyar; ODF kayıtlarının ≥ % 99'unda. DT9 rampaları ODF rampa grubuyla ≤ 1e-6 Hz ve ≤ 1e-9 Hz/s uyar. Eşleşmeyenler sayılır. |
| R3_UNIT_TESTS | `test_trk234.py`, `test_odf.py` geçer. A1 çıkarımından sonra `test_utdf.py` değişmeden geçer. |
| G0_DATA_SUFFICIENCY | Ön koşul, yalnız ayıklama sayılarından: ≥ 2 geçiş, ≥ 2 DSN kompleksi, ≥ 3 saat kullanılabilir 10 s Doppler. |
| G1_RMS | Fit sonrası Doppler RMS < 1.0e-4 m/s (0.1 mm/s), yay başına. |
| G2_WHITENESS | Havuzlanmış Ljung–Box p > 0.01, yay başına. |
| G3_CONVERGENCE | Fit, `phase_f2_lro_od.py` bağıl kuralıyla Converged veya STATIONARY biter. |

**Kabul:** R1–R3 geçer ve en az 2 bağımsız yay G1, G2 ve G3'ü geçer → WP5.5 PASS.
Aksi halde WP5.5 hesaplandığı gibi FAIL. Her sayı raporlanır.

**Raporlanır, kapı değildir:** D1, C1, fit öncesi RMS, istasyon ve geçiş başına RMS, K_SRP/C_T/S_T ve formal σ,
kod başına ayıklama sayıları, veri tipi sayıları, pencere içindeki THR1B olayları.

## 10. Beklentiler (kapı değil, sayıdan önce yazıldı)

- R2: gözlem tanımı doğru okunursa kayıtların çoğunda tam uyum.
- G1: iki yayda da FAIL. Gerekçe: F2 LRO fit'leri aynı derecede mm/s düzeyinde Doppler RMS verdi.
  GRAIL birincil görev ortalama irtifası daha düşüktür (yaklaşık 55 km, bu günler için UNVERIFIED).
  İklimsel medya modeli JPL TSAC kalibrasyonu değildir.
- G2: FAIL. Modellenmemiş gravite bir geçiş boyunca artıkları ilişkilendirir.
- D1 RMS, G1 RMS'ten küçük.
- C1 3B RMS 1 m ile 1 km arasında. Aralık geniştir, çünkü daha önce hiç GRAIL fit'i koşmadım.

## 11. L5 testi ve gereksinim matrisi

- `tests/test_grail_real_doppler_residual_rms.py::test_grail_real_doppler_residual_rms` (L5, `tests/levels.py` satırı).
  Test, `studies/phase17/results/wp5_5_second_dataset.json` içindeki yay başına artık serilerini okur.
  RMS ve havuzlanmış Ljung–Box p değerini ön-kayıtlı kurallarla yeniden hesaplar. G1 ve G2'yi ≥ 2 yayda doğrular.
  Çekirdek ve indirme gerektirmez.
- Sonuç FAIL çıkarsa testi `xfail(strict=True)` ve bir `amendment-log.md` satırıyla commit ederim. Eşik değişmez.
- Yeni satır REQ-DATA-006 (ikinci bağımsız gerçek veri seti, T, WP5.5): `requirements.md` ve `verification-matrix.csv`.

## 12. Kapsam dışı

DSN menzili (DT7, DT14), açılar (DT8), X-bant tek yollu RSB ve RSR açık döngü verisi, LGRS KBR/KBRR,
TSAC ION/TRO kalibrasyon dosyaları ve ciltteki EOP dosyaları, üç yollu Doppler, 300'den yüksek derece veya başka gravite alanı,
LRO verisi, WP5.4 hold-out koşusu, GRAIL uzatılmış görevi.

## 13. Ajan kararları (sahip incelemesi için)

1. LRO TRK-2-34 yerine GRAIL (PDS'te LRO TRK-2-34 yok; LRO verisi hold-out'a komşu).
2. A1 = GRAIL-A 2012-062, A2 = GRAIL-B 2012-100, yedek R1 = GRAIL-A 2012-122. Seçimi yalnız etiketlerden yaptım: istasyon kapsamı, dosya boyutu, aralık.
3. Yay başına bir UTC günü.
4. Dondurulmuş F2p/F2h modeli derece 300'de değişmeden. Derece 300'ün 0.1 mm/s'yi geçememesini bekliyorum.
5. 10 s sayım aralığı ve 0.1 mm/s ağırlık.
6. 10 gecikmeli, geçiş başına havuzlanmış Ljung–Box.
7. Okuyucu kâhini olarak ODF, itici taraması için THR1B.
8. İklimsel medya; TSAC dosyaları yok.
9. İlk tahmin olarak SPK durumu + F2 OFFSET.
10. GL1800F ve sci_v02 SPK bu günleri içeren GRAIL verisiyle kestirildi. G1/G2 ve C1 bu yüzden JPL çözümüyle tutarlılığı sınar. Görülmemiş veride tahmini sınamaz.

## 14. Çıktılar (faz 2)

- Okuyucu: `src/lunar_od/trk234.py`, `src/lunar_od/odf.py`
- Testler: `tests/test_trk234.py`, `tests/test_odf.py`, `tests/test_grail_real_doppler_residual_rms.py`
- Manifest: `studies/phase17/configs/wp5_5_grail_data_manifest.json`
- Sürücü: `studies/phase17/scripts/wp5_5_grail_od.py`
- Sonuç: `studies/phase17/results/wp5_5_second_dataset.json`
- Rapor: `studies/phase17/reports/wp5_5_second_dataset.md` (Türkçe)
