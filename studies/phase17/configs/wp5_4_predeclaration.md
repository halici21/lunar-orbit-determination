# WP5.4 tek seferlik hold-out değerlendirmesi — ön-kayıt (sahip onaylı 2026-12-14)

Makine okunur kayıt: [`wp5_4_predeclaration.json`](wp5_4_predeclaration.json).
Konu: `origin/main` `802e61e`. Dal: `f5/wp5-4-holdout-predeclaration`.

Taslağı `9a7053d` ile yazdım. O anda hiçbir hold-out dosyasını indirmemiş, listelememiş ve okumamıştım.
Sürücü kodu yoktu. Bu çalışmanın hiçbir sayısını hesaplamamıştım.

**Sahip onayı (2026-12-14, sözcüğü sözcüğüne): "Yes, all A".**
Soru şuydu: K1–K5'in her birinde önerilen A seçeneğini kabul ediyor musunuz?
Onay K1–K5 = A kararını verir ve `9a7053d` planını yazıldığı gibi onaylar.
Plan şunları kapsar: aşamalar, model, yay tasarımı, ayıklama, geçerlilik denetimleri, kapılar, beklentiler.
Ajan kararları (1)–(6) ayrıca sorulmadı. Yazıldığı gibi kalırlar.
İndirme listesi (P3) ve gerçek veriyi fixture olarak commit etmek ayrı sahip onayı ister.
Onayı hiçbir veri indirmeden, sürücü yazmadan ve sayı hesaplamadan önce bu commit ile kaydettim. Sıradaki aşama P2'dir.

Bu belge hold-out günlerini sayıyla yazmaz. Günler [`lro_data_partition.json`](lro_data_partition.json)
dosyasındadır. `tests/test_lro_data_partition.py` bu kuralı denetler.

## 1. Görev

[V&V programı](../../../docs/assurance/vv-program.md), F5 tablosu, WP5.4: F1–F4 sonrası dondurulmuş hattı
mühürlü hold-out günlerinde bir kez koş. Birincil metrik: görülmemiş izleme verisine tahmin artıkları
(beyazlık, χ²). İkincil metrik: LOLA'ya göre radyal < 1 m ve 3B RMS.

Kabul ölçütleri [kullanım amacındadır](../../../docs/assurance/intended-use.md):

- **AC-4:** tahmin artıkları beyazdır (Ljung–Box p > 0.01) ve normalize RMS ≈ 1'dir.
- **AC-5:** LOLA yörüngesine göre radyal < 1 m ve 3B RMS ≤ 10 m.

## 2. Önceden bilinenler

- Bölüm dosyası geliştirme günlerini, dört mühürlü hold-out gününü ve bir dışlanan günü (MOI-2) listeler.
- Diskte yalnız geliştirme günlerinin izleme dosyaları var. Bir geliştirme günü 72–147 UTDF dosyası ve 429–1000 KiB tutar.
- `lro_data/sff` klasöründe MOI-1, MOI-2, MOI-3, MOI-4 ve SK02a manevra dosyaları var.
  Dosya adlarına göre MOI-1 ile MOI-2 arasında manevra dosyası yok. Momentum boşaltmaları bu klasörde yok: BİLİNMİYOR.
- Referans yörüngeler diskte: `lro_no_01_grgm900c_l600.bsp` (LOLA, AC-5 referansı) ve `lrorg_2009169_2010001_v01.bsp` (FDF).
  LOLA SPK'sının hold-out penceresini kapsayıp kapsamadığı: BİLİNMİYOR (V5 denetimi).
- **Geliştirme kaydı (F2 faz kapısı C3, main, TRF, gelgitsiz):**

  | | menzil | Doppler | LOLA RIC RMS (m) | 3B RMS |
  |---|---|---|---|---|
  | fit günleri 2009-260..262 | 1.0303 m | 2.0356 mm/s | 2.001 / 9.916 / 12.255 | 15.89 m |
  | tahmin günü 2009-263 | 5.2128 m | 5.6178 mm/s | 1.883 / 5.053 / 2.903 | 6.12 m |

  Geçiş başına gecikme-1 otokorelasyonunun medyanı menzilde 0.337, Doppler'de 0.125'tir.
- C7, Ay katı gelgitini LRO için MATERIAL buldu. C7-I sürücüsü gelgiti F2 yayılımına ekler. G_OFF ve G_LIN kapıları geçti (`5ce675f`).
  C7-I'nin yeniden fit sonucu `main`'de yok. Gelgitli bir geliştirme günü fiti yok.
- RD-06: beyaz ağırlıkta Doppler artıkları 0.74–0.81 gecikme-1 korelasyonludur. Formal σ'lar 2.5–3 kat iyimserdir.
- **Sahip kararı (2026-12-06, WP5.6):** WP5.4 Doppler aralıklarını A1 dedektörlü `check_doppler_counts` ile almalıdır.
  Yalnız `usable` aralıkları kullanmalıdır.

## 3. Sahip kararları (K1–K5)

Önerilen seçenek her satırda A'dır. **Sahip kararı (2026-12-14): K1–K5'in hepsi A.**

| Karar | A (öneri) | B |
|---|---|---|
| **K1 zamanlama** | Hold-out'u şimdi bu hatla harca. F1–F4 faz kapıları hesaplandı (F1 PARTIAL, F2 PASS, F3 FAIL, F4 PARTIAL). Sonuç, AC-4/AC-5'e olan uzaklığın ayarlanmamış ölçümüdür. | Hold-out'u mühürlü tut. Adlandırılmış F3/F4 açıkları LRO hattını değiştirene kadar bekle. |
| **K2 kuvvet modeli** | F2p tarifi + Ay katı gelgiti (k2, k3; Dünya ve Güneş), C7-I yerine koyması ile. Prova (RH) gelgitli ilk geliştirme günü fitini verir. | F2p tarifi, gelgitsiz. F2 kapısı C3 ile aynı. Tam geliştirme kaydı olan tek yapılandırma. |
| **K3 ayıklama** | Yalnız A1-`usable` aralıklar. Sonra F2o kuralı bir kez, fit yörüngesine karşı, her hold-out gününde. Sonra ayıklanmış veriyle bir yeniden fit (F2p deseni). Menzil ayıklanmaz. | Yalnız A1-`usable` aralıklar. Artık ayıklaması yok. |
| **K4 başlangıç durumu** | Prova posteriorunu (geliştirme fiti, dondurulmuş model) hold-out epoch'una yay. Başlangıca referans yörünge girmez. F2 OFFSET (1000 m, 1 m/s) ile ikinci bir başlangıç V3'ü sınar. | Hold-out epoch'unda LOLA SPK durumu + F2 OFFSET (geliştirme günlerindeki gibi). AC-5 referansı başlangıca girer. |
| **K5 AC-4 normalizasyonu** | Her tahmin artığını yenilik σ'sına böl: s_i = √(σ_w² + H_i P H_iᵀ). P, kestirilen bütün parametrelerin formal posterior kovaryansıdır. Bu, kovaryans gerçekçiliğini (programdaki χ²) sınar. | Yalnız fit ağırlığına böl (menzil 1 m, Doppler 2 mm/s). Bu, tahmin hatasını gürültü düzeyine göre sınar, kovaryansı sınamaz. |

## 4. Aşamalar

1. **P0 taslak:** bu commit. Yalnız ön-kayıt.
2. **P1 onay:** ayrı bir commit sahibin K1–K5 cevaplarını `status` ve `approval_history` alanlarına yazar.
   Ondan önce hiçbir sayı hesaplanmaz.
3. **P2 sürücü ve prova:** `studies/phase17/scripts/wp5_4_holdout.py` yazılır. Prova RH yalnız geliştirme günlerinde koşar:
   fit 2009-260..262, tahmin 2009-263. RH1 veya RH2 kalırsa dur. Karar sahipte, mühür açılmaz.
4. **P2 dondurma:** RH geçince tek bir commit:
   - `pipeline_commit` = sürücü commit SHA'sı (JSON ve bu belge);
   - bölüm dosyasında `holdout.unseal.required_value` = `studies/phase17/configs/wp5_4_predeclaration.json`;
   - `tests/test_lro_data_partition.py` yalnız bu değeri ve yalnız `pipeline_commit` doluysa kabul eder;
   - her kernel, gravite dosyası, referans SPK ve geliştirme girdisinin SHA-256'sı bir koşu manifestine yazılır.

   Bu commit'ten sonra V1–V5 veya G1–G4'ü hesaplayan koddaki her değişiklik bir değişiklik günlüğü satırıdır.
   Sonuç keşifsel sayılır.
5. **P3 indirme:** indirme listesi ayrı sahip onayı ister: dosya adları, kaynak URL, HTTP HEAD ile ölçülen boyutlar.
   Kaynak: PDS LRO-L-RSS-1-TRACKING-V1.0, `lro_no_01` cildi, bölüm dosyasındaki hold-out günlerinin `trk/<gün>` klasörleri
   ve V4 için cildin FDF yan ürün listesi. Hedef: `lro_data/trk/lro_no_01/`.
   İndirilen dosyaların SHA-256 manifesti, hiçbir dosya çözülmeden önce commit'lenir.
6. **P4 koşu:** `LUNAR_OD_LRO_HOLDOUT_UNSEAL` ön-kayıt yoluna ayarlıyken bir koşu. Önce V1–V5, sonra G1–G4, sonra rapor.
   Bölüm dosyasında `holdout.status` = `spent` olur.
   Hiçbir G değeri yokken çöken koşu aynı komutla yeniden başlatılabilir (yürütme ayrıntısı). Bir G değeri bir kez hesaplanır.

## 5. Model (dondurulmuş hat)

- **Kod:** `src/lunar_od` `802e61e` ve dondurma anında `main`'in tuttuğu. `pipeline_commit` = null (P2 dondurmaya kadar).
- **Sürücü:** `wp5_4_holdout.py` (yeni, P2). `phase_f2_lro_od.py`'den `Problem`, `solve`, `_fit_trf`, `predict` alır.
  K2 = A için C7-I gelgit yerine koymasını alır. Gün listelerini çalışma anında bölüm dosyasından okur.
- **Dinamik:** GL1800F derece ve mertebe 300, `MOON_PA_DE440`; DE440 Dünya ve Güneş nokta kütleleri;
  konik gölgeli top SRP, K_SRP kestirilir (başlangıç 0.01 m²/kg, K ≥ 0);
  yörünge başına bir kez ampirik ivme C_T, S_T kestirilir; C_N, S_N 1e-11 m/s² önselle sabitlenir (F2h);
  Ay katı gelgiti yalnız K2 = A ise.
- **Kestirilen parametreler (15):** epoch durumu (6, önsel yok), K_SRP, PAD 103/105/126 menzil bias'ları, bir Doppler bias'ı, C_T, S_T, C_N, S_N.
- **Önseller (F2H_PRIORS, değişmez):** K_SRP N(0.010, 0.005); menzil bias'ları PAD 103 N(489.161 m, 3 m),
  PAD 105 N(476.891 m, 3 m), PAD 126 N(474.509 m, 3 m); C_T, S_T N(0, 1e-8 m/s²); C_N, S_N N(0, 1e-11 m/s²).
  Bias ortalamaları geliştirme günü LOLA artıklarından gelir (RD-03). Hold-out günlerinde AC-5 puanlama referansından bağımsızdırlar.
- **Ağırlıklar:** σ_w = 1 m (menzil) ve 2 mm/s (Doppler).
- **Ölçüm:** F2 kapısındaki varsayılan yol. SSB ışık zamanı + Shapiro (`DSN_C2_LIGHT_TIME_MODEL`), kayıt frekanslarında `MediaModel`,
  katı gelgit istasyon yer değiştirmesi, `phase_f1_lro_residuals.py` STATIONS tablosu (WGS-84). Seçmeli F2 özellikleri kapalı kalır.
- **Sayısal profil:** TRF, sertifikalı durağanlık, rtol/atol 1e-12/1e-13, DOP853, 10 s ızgara, tam epoch istasyonlar, A1 FD adımları, MAX_ITER 30.
- **Model dışı istasyon:** 103, 105, 126 dışındaki PAD'lerin kayıtları fit'e ve puanlamaya girmez. Gün ve PAD başına sayılır, raporlanır.

## 6. Yay tasarımı

- **Fit günleri:** bölüm dosyasındaki ilk üç hold-out günü, artan sırada, tek yay.
- **Tahmin günü:** dördüncü hold-out günü. Fit'e, fit'in ayıklama ölçeğine ve hiçbir seçime girmez.
- **Epoch:** fit yayının ilk kullanılabilir kaydı − 120 s.
- **Prova:** aynı tasarım geliştirme günlerinde. Fit 2009-260, 261, 262; tahmin 2009-263.

## 7. Ayıklama

- **Doppler aralıkları:** A1 dedektörlü `lunar_od.utdf.check_doppler_counts` (eşik 20 mm/s, pencere ±4 aralık, en az 6 komşu;
  sahip kabulü 2026-12-06), en büyük menzil hızı 3000 m/s. Yalnız `usable` aralıklar girer.
- **Artık ayıklaması (K3 = A):** F2o kuralı. Artık, yakınsamış yörüngeye ve Doppler bias'ına göre hesaplanır.
  Geçiş içinde 9 aralıklık kayan medyan çıkarılır. σ_rob = 1.4826 × MAD. |artık − medyan| > 5 × max(σ_rob, 2 mm/s) ise aralık ayıklanır.
  Fit günlerinde ilk fit'ten sonra bir kez uygulanır, sonra bir yeniden fit gelir. Tahmin gününde tahmine karşı bir kez uygulanır.
  Her ayıklanan aralık UTC, PAD, artık ve eşikle listelenir.
- **Menzil:** ayıklanmaz.

## 8. Geçerlilik denetimleri (biri kalırsa INVALID_SETUP)

| Denetim | Tanım |
|---|---|
| V1_DATA | Fit yayı: 103/105/126'dan A1-`usable` Doppler'li en az 6 geçiş. Tahmin günü: en az 60 kullanılabilir aralıklı en az 2 geçiş. Geçiş = bir PAD; 600 s'den uzun boşluk yeni geçiş başlatır. |
| V2_CONVERGENCE | Her fit sertifikalı STATIONARY biter (`_certified_stationary`: çözücü `trf`, durum `STATIONARY`, `numerical_diagnostics.stationary` doğru). |
| V3_START_INDEPENDENCE | İkinci başlangıçtan gelen fit, fit yayı boyunca 10 s ızgarada birinciden en çok 0.10 m ayrılır. 0.10 m, AC-5 radyal sınırının 1/10'udur. |
| V4_NO_MANOEUVRE | PDS cildinin hiçbir FDF manevra veya momentum boşaltma kaydı fit yayıyla ya da tahmin günüyle çakışmaz. |
| V5_REFERENCE_COVERAGE | LOLA SPK'sı fit yayının ve tahmin gününün her epoch'unu kapsar (`spkcov`; yalnız kapsam, P2 dondurmada, diskte hiçbir hold-out izleme dosyası yokken). |

## 9. Prova kapıları (yalnız geliştirme günleri)

- **RH1:** prova fiti sertifikalı STATIONARY biter.
- **RH2:** prova fit sonrası menzil RMS ≤ 2 m ve Doppler RMS ≤ 5 mm/s (F2 G3 sınırları).
- **RH3:** yalnız kayıt. 2009-263 üzerinde her G metriği. Bu, mühür açılmadan önce yazılan geliştirme referansıdır.

## 10. Metrikler

- **Artık:** gözlenen − hesaplanan, yakınsamış parametrelerde, fit bias'ları uygulanmış, her kullanılabilir kayıt, ortalama çıkarılmadan.
- **Beyazlık:** geçiş başına (≥ 60 örnek) `ljung_box_test(max_lag=10, fitted_parameters=0)`. Gözlem tipi başına havuzlanır:
  Q'lar ve dof'lar toplanır, p = χ² üst kuyruğu (WP5.5 kuralı). < 60 örnekli geçişler testten çıkar, RMS'ten çıkmaz.
- **Tutarlılık:** tahmin gününde, gözlem tipi başına T = Σ (r_i / s_i)², n artık üzerinden. s_i K5'e göredir.
  H_i, fit satırlarıyla aynı kısmi türev koduyla hesaplanır.
- **RIC:** fit yörüngesi (ya da tahmin) − LOLA SPK, 10 s ızgara, LOLA yörüngesinin RIC çerçevesinde. Bileşen başına RMS ve maks, 3B RMS.

## 11. Kapılar

| Kapı | Tanım |
|---|---|
| G1_AC4_WHITENESS | Tahmin günü, Doppler ve menzil ayrı: havuzlanmış Ljung–Box p > 0.01. Sınanabilir geçişi olmayan tip NOT_TESTABLE olur. Doppler sınanabilir olmalıdır (V1). |
| G2_AC4_CONSISTENCY | Tahmin günü, Doppler ve menzil ayrı: T, iki taraflı %99 χ² aralığında [χ²₀.₀₀₅(n), χ²₀.₉₉₅(n)]. |
| G3_AC5_FIT_ARC | Fit yayı, LOLA'ya göre: radyal RMS < 1 m ve 3B RMS ≤ 10 m. |
| G4_AC5_PREDICTION | Tahmin günü, LOLA'ya göre: radyal RMS < 1 m ve 3B RMS ≤ 10 m. |

**Hüküm:**

- V1–V5'ten biri kalırsa: INVALID_SETUP. AC-4 veya AC-5 iddiası yok. Hesaplanan her sayı raporlanır.
- AC-4: sınanabilir her gözlem tipinde G1 ve G2 geçerse PASS, yoksa FAIL.
- AC-5: G3 ve G4 geçerse PASS, yoksa FAIL.
- WP5.4: `WP54_PASS`, `WP54_FAIL_AC4`, `WP54_FAIL_AC5` veya `WP54_FAIL_BOTH`, hesaplandığı gibi.

**Raporlanır, kapı değildir:** fit günü artık RMS, ortalama ve Ljung–Box (PAD ve geçiş başına); tahmin günü RMS ve ortalama (PAD başına);
K5'in diğer normalizasyonuyla NRMS; kestirilen parametreler ve formal σ; kod ve PAD başına ayıklanan ve dışlanan sayılar;
prova (RH3) ve F2 kapısı C3 ile karşılaştırma; FDF yörüngesine (`lrorg_2009169_2010001_v01.bsp`) göre RIC.

## 12. Beklentiler (kapı değil, hold-out sayısından önce yazıldı)

Geliştirme kaydına göre (gelgitsiz):

- G3 KALIR: fit yayı radyal RMS 2.00 m, 3B 15.9 m.
- G4 radyalde KALIR (1.88 m). 3B sınırın içinde (6.1 m).
- G2 KALIR: tahmin RMS 5.2 m ve 5.6 mm/s, σ_w 1 m ve 2 mm/s. Formal σ'lar 2.5–3 kat iyimser (RD-06).
- G1 en az menzilde KALIR (gecikme-1 0.73'e kadar).

Beklenen hüküm `WP54_FAIL_BOTH`'tur. WP5.4'ün değeri, AC-4/AC-5'e olan uzaklığın bağımsız ve ayarlanmamış ölçümüdür.

## 13. Kapsam dışı

Bölüm dışındaki LRO günleri; seçmeli F2 ölçüm özellikleri (rampa, MEASURED EOP profili, transponder gecikmesi, kırılma);
LRP (PR #178 açık); DMC düzeltici (F3); üretim kodunda her değişiklik.

## 14. Ajan kararları (sahip incelemesi için)

1. 3 + 1 gün bölünmesi F2p'yi tekrarlar.
2. Ljung–Box havuzlaması WP5.5'ten alındı.
3. V3'ün 0.10 m sınırı AC-5 radyal sınırının 1/10'udur.
4. AC-5'i fit yayında ve tahmin gününde ayrı ayrı kapılıyorum.
5. Model dışı PAD'lerin kayıtları fit'e girmez, dışlanır.
6. Prova iki K2 seçeneği için de zorunludur. Böylece geliştirme referansı dondurulmuş sürücüyle hesaplanır.

## 15. Çıktılar

- Sürücü: `studies/phase17/scripts/wp5_4_holdout.py` (P2)
- Prova: `studies/phase17/results/wp5_4_rehearsal.json` (P2)
- Sonuç: `studies/phase17/results/wp5_4_holdout.json` (P4)
- Rapor: `studies/phase17/reports/wp5_4_holdout.md` (P4)
- Manifest: `studies/phase17/results/wp5_4_run_manifest.json` (P2 dondurma ve P3)
- Gereksinim matrisi: P4'te AC-4 ve AC-5 satırları; REQ-DATA-001/002 güncellenir (hold-out harcandı).
