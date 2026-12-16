# Güvenilirlik değerlendirmesi (NASA-STD-7009A, WP8.1)

**Tarih:** 2026-12-12. **Konu:** `origin/main` @ `b74129a` (PR #171 birleşmiş).
**İş paketi:** [V&V programı](../plans/active/vv-program.md) F8, WP8.1.
**Standart:** NASA-STD-7009A, *Standard for Models and Simulations*, onay 2016-07-13
(`docs/references.bib` anahtarı `nasa_std_7009a`). Faktörler ve seviyeler Ek E'dedir (Tablo 3–6).

Bu belge bir değerlendirme kaydıdır. Kod, test ve sonuç değiştirmez. Mühürlü LRO hold-out
verisini okumadım.

## 1. Kapsam ve yöntem

**Değerlendirilen M&S.** `src/lunar_od` paketi ve `studies/phase17/` çalışma hattı.
Kullanım amacı [intended-use.md](intended-use.md) dosyasındadır: alçak Ay yörüngesinde (30–200 km)
LRO benzeri bir araç için yer istasyonu radyometrik izlemesiyle araştırma sınıfı yörünge belirleme.
Gerçek dünya sistemi (RWS) bu araç ve onun izleme verisidir.

**Ne değerlendirilir.** 7009A tek tek M&S sonuçlarını değerlendirir (§4.3.6, [M&S 31]).
Bu belge, çerçevenin kullanım amacındaki sonuçları için ortak bir taban verir.
Belirli bir sonucun değerlendirmesi kendi kanıtıyla bu tabandan farklı olabilir.

**Seviye ölçeği.** 0–4 seviyeleri 7009A Ek E Tablo 4, 5 ve 6'dan alındı. Metni standardın NTRS'deki
herkese açık kopyasında okudum (2026-12-12). Uyguladığım kurallar standarttandır:

1. Bir seviye, o seviyenin bütün koşulları sağlanırsa verilir. Kısmi puan yoktur (E.4).
2. Seviye 0 "yetersiz kanıt" demektir (Tablo 3).
3. Faktör seviyeleri sıralıdır. Toplanmaz, ortalaması alınmaz (E.4, E.5.1).
4. Standart hedef seviye koymaz. Yeterlilik eşiğini proje belirler (§4.3.6, §4.3.7 a).

Bir koşul için depoda kanıt yoksa o seviyeyi vermedim. Bir alt seviyeyi verdim.

### 1.1 Faktör adları: program listesi ile 7009A farklıdır

WP8.1 sekiz faktörü şöyle adlandırır: verification, validation, input pedigree, results uncertainty,
results robustness, use history, M&S management, people qualifications. 7009A'nın sekiz faktörü
(Şekil 2) farklıdır. Ben 7009A'nın faktörlerini değerlendirdim ve program adlarını eşledim.

| Program adı (WP8.1) | 7009A faktörü | 7009A kategorisi |
|---|---|---|
| — (programda yok) | Data Pedigree | M&S Development |
| verification | Verification | M&S Development |
| validation | Validation | M&S Development |
| input pedigree | Input Pedigree | M&S Use (Operations) |
| results uncertainty | Uncertainty Characterization | M&S Use (Operations) |
| results robustness | Results Robustness | M&S Use (Operations) |
| use history | M&S History (değişiklik ve kullanım geçmişi) | Supporting Evidence |
| M&S management | M&S Process/Product Management | Supporting Evidence |
| people qualifications | 7009A'da faktör değil | — |

- **Data Pedigree** 7009A'da zorunlu faktördür ([M&S 31] Ek E'deki her faktörü ister). Bu yüzden ekledim.
- **People qualifications** 7009A'da bir faktör değildir. Standart nitelik konusunu §4.1.4 eğitim
  önerisinde ele alır. Bu satırı programın istediği için ayrı tuttum. Ölçeği bu satıra uyguladım; bu
  uygulama standarttan değildir: `UNVERIFIED`.
- Program listesinin standardın 2008 Baseline sürümündeki faktör adları olduğu kanısındayım.
  Baseline metnini okumadım: `UNVERIFIED`. 7009A, E.5.1'de Baseline'dan farklı bir raporlama
  kullandığını yazar.

## 2. Özet

| Faktör | Seviye | Tek satır gerekçe |
|---|---|---|
| Data Pedigree | **1** | Kernel ve gravite dosyaları SHA-256 ile resmi kaynağa bağlı; her verinin belirsizliği kestirilmemiş (seviye 2 koşulu) |
| Verification | **1** | Belgeli L0–L7 test pratiği ve hata bütçesi var; bütün bileşenlerin sınandığı (kapsam ölçülmedi) ve önemli hataların çoğunun gereksinimi sağladığı gösterilmedi |
| Validation | **1** | Kavramsal doğrulama var; gerçek veride ön-kayıtlı, fit dışı karşılaştırmalar FAIL ya da NOT MET; hold-out (WP5.4) koşmadı |
| Input Pedigree | **1** | LRO/GRAIL izleme verisi, bölüm dosyası ve koşu provenansı izlenebilir; her girdinin belirsizliği kestirilmemiş; WP5.5 R2 ve WP5.6 U_G1 FAIL |
| Uncertainty Characterization | **1** | Çok kaynak nicel (hata bütçesi 330 satır, MC ANEES); kaynaklar aleatorik/epistemik sınıflanmamış; ölçüm → yörünge bütçesi (WP8.2) yok |
| Results Robustness | **2** | Birçok parametrenin duyarlılığı nicel (WP3.1, WP4.11, WP3.3, F2r); tüm değişken listesi olmadığı için oran (seviye 3) gösterilemez |
| M&S History | **1** | Model sürekli ve büyük değişiklik alıyor (2026-12 varsayılan değişiklikleri); değişiklikler ve kullanımlar belgeli |
| M&S Process/Product Management | **2** | Belgeli süreç, kimlikli gereksinimler, git/PR/re-freeze CM; uyum ölçümü kısmi, CI kapıları ve kapsam/statik analiz eksik |
| People qualifications (7009A dışı) | **0** `UNVERIFIED` | Depo nitelik, eğitim ya da bağımsız inceleme rolü kaydetmiyor |

Seviyeler sıralıdır. Bir "genel seviye" hesaplamadım (E.5.1).

## 3. Faktörler

Her faktör için: seviye, ölçüt (Ek E'nin özeti), kanıt, bir üst seviyeyi engelleyen koşul, boşluklar.

### 3.1 Data Pedigree — seviye 1

**Ölçüt (Tablo 4).** Seviye 1: bazı veriler bilinir ve gayriresmi belgeye izlenir; bütün önemli
verilerin kaynağı bilinir. Seviye 2: verilerin çoğu resmi belgeye izlenir; önemli veriyi kuran
süreçler bilinir; bütün verilerin belirsizliği en azından kestirilir.

**Kanıt.**
- SPICE kernel'leri ad, SHA-256 ve NAIF kaynak URL'siyle yüklemede doğrulanır (WP7.4):
  [`kernel_manifest.py`](../../src/lunar_od/kernel_manifest.py),
  [`test_kernel_manifest.py`](../../tests/test_kernel_manifest.py).
- Efemeris nesli DE440'tır; karışık nesil reddedilir (REQ-DYN-001 `passed`,
  [doğrulama matrisi](verification-matrix.csv)).
- GL1800F ve GRGM1200A gravite dosyaları NASA PDS ürünleriyle bayt bayt aynıdır
  ([değişiklik günlüğü](amendment-log.md) 2026-12-04 ve 2026-12-06 satırları).
- Sabitler IAU 2012/2015, EGM96, pck00010 ve yüklenen GM kernel'ine karşı sınanır:
  [`test_constants.py`](../../tests/test_constants.py) (REQ-SW-005 satırı).

**Seviye 2'yi engelleyen koşul.** "Bütün verilerin belirsizliği en azından kestirilir" koşulu için
kanıt bulamadım. Örnek: GM değerleri, gravite katsayıları ve istasyon koordinatları için bir
belirsizlik tablosu depoda yok. Gravite katsayı belirsizliği yalnız tek bir çalışmada önsel olarak
kullanıldı ([Phase 17-FE-P](../../studies/phase17/reports/phase17_fep_external_gravity_prior.md)).

**Boşluklar.**
- Geliştirme verisi için tek bir veri soyağacı tablosu (kaynak, sürüm, hash, belirsizlik) yok.
- WP5.2 G_COEF hesaplandığı gibi FAIL: gravite okuyucusu ile `pyshtools` C̄₀₀'da ayrışır
  ([WP5.2 raporu](../../studies/phase17/reports/wp5_2_external_l2.md)).

### 3.2 Verification — seviye 1

**Ölçüt (Tablo 4).** Seviye 1: doğrulama gayriresmidir; tamlık ya da başarı için bir miktar belge
vardır. Seviye 2: belgeli doğrulama pratikleri bütün bileşenleri, özellikleri, yetenekleri ve
bağlantıları sınar; model hataları belgeli yöntemlerle değerlendirilir; önemli model hatalarının
çoğu gereksinimi sağlar.

**Kanıt.**
- Test seviyeleri L0–L7 ve kaynak işaretçileri: [test-levels.md](test-levels.md),
  [`tests/levels.py`](../../tests/levels.py), [`tests/test_levels.py`](../../tests/test_levels.py),
  [`tools/run_tier.py`](../../tools/run_tier.py) (WP7.1, PR #121).
- Tam regresyon: F4 faz kapısı G5'te 3499 test, 0 başarısız, 0 hata
  ([F4 faz kapısı](../validation/f4-phase-gate-2026-12-06.md)). F3 faz kapısı G6'da nightly 3401 test,
  0 başarısız, 0 hata ([F3 faz kapısı](../validation/f3-phase-gate-2026-12-07.md)).
- Dış kehanetler (L2): Orekit dinamik 5/5 < 1 mm/gün, iki yönlü menzil < 1 mm
  ([WP5.1 raporu](../../studies/phase17/reports/wp5_1_orekit_oracle.md),
  [`test_external_oracle.py`](../../tests/test_external_oracle.py)); ERFA zaman zinciri 1.46e-10 s,
  GRAIL 100×100 ivme `pyshtools`'a karşı 3.95e-13 bağıl
  ([WP5.2 raporu](../../studies/phase17/reports/wp5_2_external_l2.md)).
- Sayısal hata bütçesi: [`error_budget.csv`](../development/numerical-core/error_budget.csv), 330 satır
  (WP3.3, WP3.5; [WP3.5 raporu](../../studies/phase17/reports/wp3_5_error_budget.md)).
- Kusur defteri: [HARDEN kusur defteri](../../studies/phase17/reports/phase17_harden_defect_ledger.md).
- Bağımsız değerlendirme ve bulgu kataloğu:
  [independent-assessment-2026-10-31.md](../validation/independent-assessment-2026-10-31.md).

**Seviye 2'yi engelleyen koşullar.**
1. "Bütün bileşenler sınanır" gösterilmedi. Satır kapsamı ölçülmüyor; ruff ve mypy yapılandırılmadı
   (REQ-SW-005 `partial`). `test_radiometrics.py` ve `test_propagation_contract.py` yok (aynı satır).
2. "Önemli model hatalarının çoğu gereksinimi sağlar" gösterilmedi. Doğrulama matrisinin 46 satırından
   21'i `passed`, 1'i `verified`, 22'si `partial`, 2'si `open`. Hata bütçesinin 330 satırından 79'u
   PASS, 30'u FAIL, 7'si ERROR, 151'i INCONCLUSIVE, 57'si DIAGNOSTIC, 6'sı NOT_ATTEMPTED.

**Kayıtlı FAIL ve NOT QUALIFIED sonuçları (hesaplandığı gibi).**
- WP3.2 S2, S3, S4: NOT QUALIFIED (L_G6, E_G3(a), E_G5(a), E_G6, LT_G3(a), LT_G4(a), LT_G4(d))
  ([S2](../../studies/phase17/reports/wp3_2_s2_lunar_radiation.md),
  [S3](../../studies/phase17/reports/wp3_2_s3_earth_shadow.md),
  [S4](../../studies/phase17/reports/wp3_2_s4_srp_light_time.md)).
- WP3.3 K_G1 `test_two_body_10rev_closure`: 8 profilin 7'sinde FAIL; yalnız Radau geçer
  ([WP3.3 raporu](../../studies/phase17/reports/wp3_3_integrator_certification.md)).
- WP5.1 O_L (D2-50, D2-100) ve barycentric sayılan Doppler O_M3 (3.8 µm/s): strict xfail ile FAIL
  ([WP5.1 raporu](../../studies/phase17/reports/wp5_1_orekit_oracle.md)). AC-3 `partial`.
- F1 faz kapısı PARTIAL (G3 FAIL) ([F1](../validation/f1-phase-gate-2026-11-02.md)); F3 faz kapısı FAIL
  (G3) ([F3](../validation/f3-phase-gate-2026-12-07.md)); F4 faz kapısı PARTIAL (G6)
  ([F4](../validation/f4-phase-gate-2026-12-06.md)).
- WP7.3 sxform enterpolasyonu 11.5 m bulgusu açık (REQ-SW-004 satırı; [değişiklik günlüğü](amendment-log.md) 2026-12-06).

**Boşluklar.** Kapsam ölçümü ve statik analiz (WP7.5); L3 (11) ve L5 (7) seviyeleri ince
([test-levels.md](test-levels.md)); kernel'lı CI kademeleri arşiv sırrına bağlı (REQ-SW-002 `partial`).

### 3.3 Validation — seviye 1

**Ölçüt (Tablo 4, E.4.1.3).** Seviye 1: model kavramsal olarak doğrulanmıştır; problem tanımı (kullanım
amacı) açıktır. Seviye 2: M&S sonuçları temsili bir sistemin ölçümleriyle ya da seviye 2 koşullarını
sağlayan daha yüksek doğruluklu bir M&S ile uyumludur; doğrulama noktaları RWS kullanım alanı içindedir;
önemli yanıt büyüklüklerinin en az bir kısmında uyum vardır. "Uyumlu" ölçütü önceden tanımlanmalıdır
(`[M&S 8] (4)`).

**Kanıt (seviye 1).**
- Kullanım amacı ve AC-1…AC-6 kabul ölçütleri: [intended-use.md](intended-use.md).
- Kavramsal model incelemesi: bağımsız değerlendirme "temel formüller: iyi" notu verir
  ([§1](../validation/independent-assessment-2026-10-31.md)).
- Bilinen sınırlar: [assumptions-and-limits.md](assumptions-and-limits.md).

**Kanıt (gerçek veri, seviye 2 için yetmez).**
- F2 faz kapısı PASS: LRO fit günlerinde menzil RMS 1.03 m (≤ 2 m), Doppler RMS 2.04 mm/s (≤ 5 mm/s)
  ([F2 faz kapısı](../validation/f2-phase-gate-2026-12-05.md)). Bu bir fit artığıdır, bağımsız
  karşılaştırma değildir.
- F2r: tahmin gününde LOLA'ya göre büyüme G_T = 3.97 m; LOLA'nın kendi doğruluğu ~10 m
  ([F2 raporu §17.9](../../studies/phase17/reports/phase_f2_lro_od.md)). F2r ölçüt eşikleri E2'den
  sonra kondu; sonuç keşifseldir ([değişiklik günlüğü](amendment-log.md)).
- F3: H1 ve H2 NOT MET; LOLA'ya göre tahmin günü along-track 7.52 m (sınır 5.05 m); hüküm
  F3_NO_DMC_GAIN. σ* puanlama gününde seçildi (RD-01); sonuç keşifseldir
  ([F3 raporu](../../studies/phase17/reports/phase_f3_lro_dmc_smoother.md)).
- WP3.4: WP34_NOT_EXPLAINED; hiçbir hipotez F2r büyümesinin 0.25 payını açıklamaz
  ([WP3.4 raporu](../../studies/phase17/reports/wp3_4_lro_dynamic_hypotheses.md)).
- WP5.5 GRAIL ikinci veri seti FAIL: fit sonrası RMS 0.711 mm/s ve 18.3 m/s (sınır 0.1 mm/s);
  Ljung–Box p = 0 ([WP5.5 raporu](../../studies/phase17/reports/wp5_5_second_dataset.md)).
  REQ-DATA-006 `open`.

**Seviye 2'yi engelleyen koşul.** Ön-kayıtlı ve fit dışı hiçbir gerçek veri karşılaştırması uyumlu
çıkmadı. Uyumlu çıkanlar fit artıklarıdır ya da keşifseldir. AC-4 ve AC-5'in kanıtı olan tek seferlik
hold-out değerlendirmesi (WP5.4) koşmadı.

**Not.** Orekit, ERFA ve `pyshtools` karşılaştırmaları kod-kod karşılaştırmasıdır. Bunları Verification
kanıtı saydım. Sentetik MC tutarlılığı (AC-1) model-uyumlu bir sınamadır; onu da Validation kanıtı saymadım.

**Boşluklar.** WP5.4 hold-out; ikinci bağımsız gerçek veri seti (WP5.5 FAIL); REQ-DATA-003 `open`
(önseller ve puanlama referansı).

### 3.4 Input Pedigree — seviye 1

**Ölçüt (Tablo 5).** Seviye 1: bazı girdiler gayriresmi belgeye izlenir; bütün önemli girdilerin kaynağı
bilinir. Seviye 2: girdilerin çoğu resmi belgeye izlenir; önemli girdiyi kuran süreç bilinir; bütün
girdilerin belirsizliği en azından kestirilir.

**Kanıt.**
- LRO izleme verisi PDS LRO-L-RSS-1-TRACKING-V1.0; referans yörünge LOLA ekibinin SPK'sı
  ([F1 artık raporu](../../studies/phase17/reports/phase_f1_lro_residuals.md)).
- UTDF okuyucu sayım, rollover, verici/alıcı eşliği ve artık saniye denetimi (WP5.6, REQ-DATA-005
  `passed`; [WP5.6 raporu](../../studies/phase17/reports/wp5_6_utdf_hardening.md),
  [`test_utdf.py`](../../tests/test_utdf.py)).
- Veri bölümü ve hold-out mührü (WP0.4): [`lro_data_partition.json`](../../studies/phase17/configs/lro_data_partition.json),
  [`test_lro_data_partition.py`](../../tests/test_lro_data_partition.py) (REQ-DATA-002 `passed`).
- GRAIL veri manifesti: [`wp5_5_grail_data_manifest.json`](../../studies/phase17/configs/wp5_5_grail_data_manifest.json).
- Koşu provenansı (commit, dirty, config SHA-256, tohumlar, kernel'ler, paket sürümleri):
  [`run_provenance.py`](../../src/lunar_od/run_provenance.py),
  [`test_scenario_reproducibility_wp1_6.py`](../../tests/test_scenario_reproducibility_wp1_6.py)
  (REQ-SW-001 ve REQ-IO-003 `partial`).
- İstasyon zinciri: ölçülmüş/tahmini Dünya yönelimi epoch başına provenansla; DSN anten kataloğu NAIF
  istasyon SPK'sına karşı ([`test_wp2_4_dsn_stations.py`](../../tests/test_wp2_4_dsn_stations.py);
  REQ-MEAS-006 `partial`).

**Seviye 2'yi engelleyen koşul.** "Bütün girdilerin belirsizliği kestirilir" koşulu için kanıt yok.
Ölçüm gürültüsü ve istasyon bias'ları kestirildi. İstasyon koordinatları, Dünya yönelimi ve medya
girdilerinin belirsizliği için bir kayıt bulamadım.

**Kayıtlı FAIL sonuçları.** WP5.5 R2 FAIL (ODF yarım saniye sayım etiketleri ve rampa hızı
yuvarlaması); WP5.6 U_G1 ve U_G7(b) hesaplandığı gibi FAIL; yıl ortası artık saniye etiket kuralı
gerçek veride doğrulanmadı (REQ-DATA-005 satırı).

**Boşluklar.** Masaüstü koşuları için provenans (REQ-SW-006 kalan CFG-09 maddeleri); senaryo JSON'unda
rampa tabloları (REQ-MEAS-007); okyanus yüklemesi ve DSN dışı istasyonlar (REQ-MEAS-006).

### 3.5 Uncertainty Characterization — seviye 1

**Ölçüt (Tablo 5, E.4.2.2).** Seviye 1: belirsizlik kaynakları nitel tahminle belirlenmiştir; çıktıya
etkileri ele alınmamıştır. Seviye 2: kaynakların çoğu belirlenmiş, nicel ifade edilmiş ve doğru
sınıflanmıştır (aleatorik ya da epistemik); çıktıya yayılım indirgenmiş mertebe ya da indirgenmiş boyutla
ele alınmıştır.

**Kanıt.**
- Sayısal hata bütçesi, kuvvet terimi satırlarıyla:
  [`error_budget.csv`](../development/numerical-core/error_budget.csv),
  [WP3.5 raporu](../../studies/phase17/reports/wp3_5_error_budget.md).
- Kuvvet terimlerinin OD'ye doğrusal etkisi |δθ/σ| (indirgenmiş mertebe yayılım):
  [WP3.1 raporu](../../studies/phase17/reports/wp3_1_materiality_survey.md) ve
  [S5 tekrarı](../../studies/phase17/reports/wp3_2_s5_replication.md).
- AC-1: 100 denemelik MC, BLS ANEES 5.296, UKF ANEES 5.756, ANIS 0.9942; üçü de %99 aralığında
  ([F4 faz kapısı](../validation/f4-phase-gate-2026-12-06.md) G3,
  [`test_mc_consistency_wp4_7b.py`](../../tests/test_mc_consistency_wp4_7b.py)). İlk ön-kayıtlı koşuda
  BLS ANEES 5.168, AC-1'in harfiyen %95 aralığının dışındaydı ([değişiklik günlüğü](amendment-log.md)
  2026-11-02).
- WP4.11: 15 hücre × 300 deneme; SR-UKF 200 m önselde İYİMSER (r = 3.9), 2 km'de r = 761; ortalama NIS
  bu iyimserliği göstermedi ([WP4.11 raporu](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md)).
- Ölçüm gürültüsü kestirimi: EU M2 FAIL, M2b FAIL, M2c PASS
  ([M2](../validation/eu-m2-noise-mle-2026-12-10.md), [M2b](../validation/eu-m2b-noise-marginal-2026-12-10.md),
  [M2c](../validation/eu-m2c-convergence-test-2026-12-11.md)).

**Seviye 2'yi engelleyen koşullar.**
1. Kaynaklar aleatorik/epistemik olarak sınıflanmamış. `docs/` ve raporlarda böyle bir sınıflama bulamadım.
2. Ölçüm → yörünge doğruluğu bütçesi yok (WP8.2 başlamadı).
3. Model uyumsuzluğu altında consider kovaryansı (AC-2, WP4.9) açık (REQ-EST-009 `partial`).

**Kayıtlı sonuçlar.** WP4.10 `INVALID_SETUP` ([rapor](../../studies/phase17/reports/wp4_10_formal_handoff.md));
WP4.10-R `QUALIFIED_M2_MAP_QSMALL`, üretim değişmedi ([rapor](../../studies/phase17/reports/wp4_10r_formal_handoff.md)).
`formal` yay devri önseli aşırı güvenlidir (REQ-EST-003 satırı).

**Güncelleme 2026-12-16 (değerlendirmeden sonra, seviyeyi değiştirmez).** WP4.10-I3 `QUALIFIED_FOR_PRODUCTION`
([rapor](../../studies/phase17/reports/wp4_10i3_formal_handoff.md)); toplu `formal` devri bu paketle değişti.

### 3.6 Results Robustness — seviye 2

**Ölçüt (Tablo 5, E.4.2.3).** Seviye 2: birkaç değişkenin ve parametrenin duyarlılığı nicel olarak
bilinir. Seviye 3: birçok değişkenin (yaklaşık %20–50) duyarlılığı bilinir; en duyarlı olanların
birçoğu dahildir; bazı birleşimlerin duyarlılığı da nicel bilinir.

**Kanıt.**
- Kuvvet terimleri, 3 yörünge × 3 epoch ve 18 sentetik hücrede |δθ/σ|
  ([WP3.1](../../studies/phase17/reports/wp3_1_materiality_survey.md),
  [S5](../../studies/phase17/reports/wp3_2_s5_replication.md),
  [`wp3_1_materiality_survey_a2.json`](../../studies/phase17/results/wp3_1_materiality_survey_a2.json)).
- Filtre zorlama matrisi: önsel, ölçüm, yay, boşluk, renkli gürültü, aykırı değer, model hatası
  ([WP4.11](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md),
  [`test_wp4_11_stress_core.py`](../../tests/test_wp4_11_stress_core.py)).
- Entegratör profilleri 1/3/7/28 gün ([WP3.3](../../studies/phase17/reports/wp3_3_integrator_certification.md)).
- LRO: efemeris (DE421) ve gravite alanı (GRGM1200L) ikamesi F2r büyümesinin 0.08 m'sini açıklar
  ([F2 raporu §17.9](../../studies/phase17/reports/phase_f2_lro_od.md)); WP3.4 hipotez payları
  ([WP3.4](../../studies/phase17/reports/wp3_4_lro_dynamic_hypotheses.md)).
- Geometri ve tanımlanabilirlik çalışmaları
  ([GEO](../../studies/phase17/reports/phase17_geo_geometry_identifiability.md),
  [MM gravite maskesi](../../studies/phase17/reports/phase17_mm_gravity_masquerade_falsification.md)).

**Seviye 3'ü engelleyen koşul.** Seviye 3 bir oran ister. Depoda sonuçları etkileyen bütün
değişkenlerin listesi yok. Bu yüzden bilinen duyarlılıkların oranını gösteremem. Birleşim duyarlılığı
için sistematik bir kayıt da yok.

**Boşluk.** Değişken listesi ve duyarlılık kapsamı tablosu (WP8.2 ile birlikte).

### 3.7 M&S History — seviye 1

**Ölçüt (Tablo 6, E.4.3.1).** Seviye 1: model yenidir ya da büyük değişiklik almıştır, ya da kullanım
öncekilerden çok farklıdır; ama model, değişiklikler ve kullanımlar belgelidir. Seviye 2: en çok orta
büyüklükte değişiklik ve en çok orta düzeyde farklı kullanım.

**Kanıt.**
- Değişiklik kaydı: [changelog.md](../changelog.md), [releases.md](../development/releases.md),
  sürüm etiketleri `v0.1.0-alpha.1` … `v0.1.0-alpha.5` (`CITATION.cff` sürümü `0.1.0-alpha.5`).
- Yol değişiklikleri: [`path-migration.json`](../development/path-migration.json).
- Ön-kayıt değişiklikleri: [amendment-log.md](amendment-log.md). Mimari karar: [ADR 0001](../adr/0001-estimation-uncertainty-programme.md).
- Kullanım geçmişi: LRO geliştirme günleri (F1–F3, WP3.4) ve GRAIL (WP5.5, FAIL).

**Seviye 2'yi engelleyen koşul.** Model son ayda büyük değişiklikler aldı. Örnekler: SR-UKF varsayılan
α 1e-3 → 0.35 (2026-12-10, [karar](../validation/f4-ukf-alpha-default-2026-12-10.md)); varsayılan
Ay J2 modeli (X-02, 2026-11-02); DE440 varsayılanı. `origin/main` 103 PR birleştirmesi taşıyor.
Gerçek veri kullanımı tek bir aracın birkaç gününe dayanıyor.

### 3.8 M&S Process/Product Management — seviye 2

**Ölçüt (Tablo 6, E.4.3.2).** Seviye 2: roller ve sorumluluklar resmi belgeli ve onaylı bir süreç içinde
tanımlıdır; gereksinimler resmi belgeli ve onaylıdır; konfigürasyon yönetimi (CM) resmi yöntemlerle
uygulanır. Seviye 3: süreç sıkı denetlenir; uyum resmi belgelenir; süreç ve ürün uyumu ölçülür; CM sıkı
uygulanır.

**Kanıt.**
- Süreç ve roller: [vv-program.md](../plans/active/vv-program.md) WP prosedürü (ön-kayıt, önce başarısız test, kapılar,
  sahip onayı, merge sahipte); [engineering-rules.md](../../.claude/rules/engineering-rules.md)
  (2026-12-04, PR #130); [CONTRIBUTING.md](../../.github/CONTRIBUTING.md);
  [PR şablonu](../../.github/pull_request_template.md).
- Gereksinimler: [requirements.md](requirements.md) (kimlikli, T/A/I/D yöntemi), izlenebilirlik
  [verification-matrix.csv](verification-matrix.csv); PR #97 ile `main`'e girdi.
- CM: `main`-tek dal ve PR birleştirmesi; korunan dosyalar için eklemeli re-freeze kimliği
  (REQ-SW-007); kernel SHA-256 manifesti; ön-kayıt commit'leri sonuçtan önce;
  [risk-register.md](risk-register.md).
- CI: [`scientific-tiers.yml`](../../.github/workflows/scientific-tiers.yml),
  [`scientific-nightly.yml`](../../.github/workflows/scientific-nightly.yml),
  [`release.yml`](../../.github/workflows/release.yml).

**Seviye 3'ü engelleyen koşullar.**
1. Uyum ölçümü kısmi. Kernel'lı CI kademeleri `LUNAR_OD_KERNEL_ARCHIVE_URL` sırrı olmadan yeşil koşamaz
   (REQ-SW-002 `partial`).
2. Kapsam, ruff ve mypy yok (REQ-SW-005 `partial`).
3. `main` geçmişte kırmızı kaldı (R-22); CRLF bağımlılığı ve CI kapısı açık (REQ-SW-007 `partial`).
4. Rastgele sıra kabulü sahipte bekliyor (REQ-SW-004 `partial`, 17 kurulum hatası).

**Not.** Gereksinimlerin onay kaydı PR birleştirmesidir. Ayrı, imzalı bir onay kaydı yok.

### 3.9 People qualifications (7009A faktörü değil) — seviye 0 `UNVERIFIED`

**Ölçüt.** 7009A'da bu faktör yok. §4.1.4 a, geliştirici, operatör ve analistler için gereken eğitim
ya da eşdeğer deneyimin (nitelik) belirlenmesini önerir. Ek E ölçeğinin seviye 0'ını ("yetersiz kanıt")
uyguladım. Bu uygulama `UNVERIFIED`'dır.

**Deponun kaydettiği şeyler.**
- [`CITATION.cff`](../../CITATION.cff) tek bir yazar listeler.
- `origin/main`'de 1010 commit var. Commit yazar alanında iki ad biçimi var: biri `CITATION.cff`'teki
  adla aynıdır, öteki onun kısa biçimidir.
- 725 commit mesajı bir yapay zekâ kod asistanının `Co-Authored-By` satırını taşır.
- Süreç sahibin onayını ve birleştirmesini ister ([vv-program.md](../plans/active/vv-program.md) prosedür 7).

**Kaydedilmeyen şeyler.** Kişilerin eğitimi, deneyimi ya da nitelikleri; bağımsız gözden geçiren rolü;
yapay zekâ asistanlarının ürettiği işin hangi kişi tarafından hangi ölçütle incelendiği. Bunlar hakkında
bir şey yazmadım.

**Boşluk (sahip için).** Nitelik ve inceleme rolleri kaydı.

## 4. Çalışan ve koşmamış işler

- **WP4.12 çalışıyor.** Filtreyi bir IEKS çözümünden başlatma; ön-kayıt taslağı taslak PR
  [#167](https://github.com/halici21/lunar-orbit-determination/pull/167)'dedir. `main`'de WP4.12 dosyası yok.
  Sonucu bu değerlendirmeye girmedi.
- **WP5.4 (tek seferlik hold-out) koşmadı.** AC-4 ve AC-5 için kanıt yok. Validation seviyesi buna
  bağlıdır.
- **WP4.10-I** taslak PR [#161](https://github.com/halici21/lunar-orbit-determination/pull/161)'de
  NOT_QUALIFIED olarak duruyor. `main`'de kaydı yok. (2026-12-16: yerini WP4.10-I3 aldı; bölüm 3.5'teki güncelleme.)
- **WP8.2 (UQ raporu)** başlamadı.

## 5. Açık maddeler (sahip kararı)

1. Her faktör için yeterlilik eşiğini belirle (7009A §4.3.7 a, E.5). Bu belge eşik koymaz.
2. Faktör listesini seç: 7009A'nın sekiz faktörü ya da programın listesi. Programın listesini
   değiştirmek koordinatörün işidir; bu belge `vv-program.md`'yi değiştirmez.
3. People qualifications için bir kayıt tut ya da satırı kaldır.
4. WP5.4 hold-out değerlendirmesinden sonra Validation ve Input Pedigree seviyelerini yeniden değerlendir.

## Kaynak

- NASA, *Standard for Models and Simulations*, NASA-STD-7009A, onay 2016-07-13 (NASA-STD-7009 Baseline'ın
  yerini alır). Ek E, Tablo 3–6; [M&S 31]; §4.1.4; §4.3.6–§4.3.7. Anahtar: `nasa_std_7009a` in
  [`references.bib`](../references.bib).
