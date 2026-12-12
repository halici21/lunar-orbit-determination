# Kestirim filtreleri incelemesi (Aralık 2026)

Temel sürüm: `main` `e97a926`; WP4.10-R sonucu `b0af51e`'den, WP4.11 sonucu doğrulama koşusundan sonra eklendi. Tarih: 2026-12-11.
Bu belge yalnız bir incelemedir. İnceleme için hiçbir kestirici kodu değişmedi ve hiçbir Monte Carlo kampanyası koşulmadı.

Kanıt etiketleri:

- **Ölçüldü:** değer bu depodaki bir rapordan gelir. Yol verilir.
- **Sonradan hesap:** değeri bu inceleme, raporlanmış sayılardan hesapladı. Ön-kaydı yoktur; keşifseldir.
- **Tahmin:** ölçülmemiş mühendislik öngörüsüdür.
- **UNVERIFIED:** kaynağın içeriği açılamadı. Yalnız künye görüldü ya da hiçbiri görülmedi.

## 1. Özet: üç sorunun cevabı

### Soru 1 — Elimizde hangi filtreler var?

- **Toplu (batch):** üç ölçüm ailesinin her biri için BLS-LM ve SRIF vardır. Sınırlı (bounded) bir TRF çözücüsü de vardır.
- **Ardışık (sequential):** karekök SR-UKF, EKF, RTS yumuşatıcı ve yinelemeli yumuşatıcı (IEKS) vardır.
- **Yeni seçenekler:** CKF3 ve CKF5 noktaları, DMC, analitik EKF türevleri, yenilik olabilirliği ve gürültü MLE'si vardır.
- **Uyarlamalı ve gürbüz seçenekler** (NIS ile Q/R ölçekleme, Huber, Student-t) kodda vardır. Varsayılan olarak kapalıdır. Ön-kayıtlı doğrulamaları yoktur.

Ölçülmüş iyileşme getiren değişiklikler:

| Değişiklik | Ölçülen kazanç | Sınır |
|---|---|---|
| UKF α: 1e-3 → 0.35 | ANEES 8.835 → 6.191 (beklenen 6) | tek problem, 500 deneme |
| Yinelemeli yumuşatıcı (IEKS) | 2 km ve 20 km öncülde BLS ile 0.0005σ içinde aynı sonuç | nokta kütle, 1 saat |
| DMC | model hatası altında konum hatası 10–185 kat azaldı | dar σ penceresi; 20 tohum |
| Analitik EKF türevleri | sayımlı Doppler'de 6.34 → 1.45 s | yalnız hız kazancı |
| CKF5 | doğruluk kazancı **yok**; maliyet 5.6 kat | tek problem |

### Soru 2 — Doğru ve yeterli ölçütlerle inceliyor muyuz?

**Kısmen. Doğrusal ve model-uyumlu bölge için evet. Zor bölgeler için hayır.**

1. Ön-kayıtlı UKF tutarlılık kapılarının hepsi **tek senaryo ailesini** kullanır: 1 saat, 100 km yörünge, 3 istasyon, menzil/açı, 200 m öncül, doğru model.
   Bu yayda Dünya, Ay'ın merkezindedir. Menzil 4 527–8 217 km'dir; gerçekte yaklaşık 400 000 km'dir (bölüm 4.6).
2. Bu kapılar NEES'i yalnız **son epokta** ölçer. Zaman geçmişi ve RTN ayrımı yoktur.
3. Filtreler için şu ölçütler kapıda **hiç kullanılmadı**: beyazlık testi, güvenilirlik indeksi (NCI), NLL, durum kapsaması, aykırı değer, veri boşluğu, PCRLB.
4. SR-UKF model hatası altında ön-kayıtlı olarak **hiç sınanmadı**.
5. Deneme sayısı orta boy hatayı yakalar, küçük hatayı yakalamaz. 100 deneme ve %99 aralık, kovaryans varyansı %10 iyimserse bunu yalnız %19 olasılıkla görür (sonradan hesap).

Kapı dışı koşular bu boşluğun önemli olduğunu gösterir. SR-UKF, 2 km öncülle range-rate'te NEES 22.5 verdi. 20 km öncülde NEES 1e4 düzeyindedir. Aynı veride BLS 5.6–6.8 verdi.
Bu sayılar da aynı sentetik geometriden gelir.

### Soru 3 — Literatür ne sunuyor?

- **Daha yüksek dereceli nokta kuralı önermiyoruz.** Hem M5 ölçümümüz hem bir yörünge çalışması [yang2023] kazanç göstermiyor.
- **En güçlü üç eşleşme:** yinelemeli güncelleme, gravite belirsizliğinden türetilen süreç gürültüsü ve uyarlamalı SNC/DMC.
- **Operasyonel uygulama EKF + yumuşatıcı + iyi süreç gürültüsüdür.** LRO için ODTK çalışması bunu gösterir [slojkowski2015].
- **Parçacık ve Gauss-karışım filtreleri** seyrek, yalnız-açı ve çok belirsiz takip içindir. Bizim yoğun takip problemimizde gerekçeleri yoktur.

### Önerilen sıra (ayrıntı: bölüm 7)

1. Ortak, ön-kayıtlı filtre zorlama matrisi ve eksik ölçütler.
2. Renkli ölçüm gürültüsünün SRIF, iki yönlü BLS-LM ve ardışık filtrelere eklenmesi.
3. Yinelemeli güncelleme ya da toplu başlatma.
4. Gravite belirsizliğinden süreç gürültüsü ve uyarlamalı DMC.
5. Gerçek yayda doğruluk referansı istemeyen puanlama: filtre–yumuşatıcı tutarlılığı.

## 2. Kestirici envanteri

Ortak toplu varsayılanlar: rtol 1e-11, atol 1e-12, adım ve maliyet toleransı 1e-8, sönüm λ₀ 1e-2 ([estimators.py](../../src/lunar_od/estimators.py)).

### 2.1 Toplu kestiriciler

| Kestirici | Çözülen durum | Ölçümler | Süreç gürültüsü | Kanıt ve hüküm |
|---|---|---|---|---|
| BLS-LM konum ve range-rate | 6 durum + sapmalar | menzil/az/el; range-rate, sayımlı Doppler | yok | [F4 kapısı](../validation/f4-phase-gate-2026-12-06.md): G1, G3 PASS; ANEES 5.296 |
| BLS-LM iki yönlü menzil | 6 durum + K_SRP + istasyon/geçiş sapmaları | iki yönlü menzil, Doppler | yok | [BLS1 raporu](../../studies/phase17/reports/phase17_harden_bls1_production_bls_recovery.md); [D25 kovaryans raporu](../../studies/phase17/reports/phase17_harden_d25_posterior_covariance_consistency.md) |
| SRIF (üç ölçüm ailesi) | BLS ile aynı; K_SRP için öncül σ zorunlu | BLS ile aynı | yaylar arası handoff'ta | F4 G1 PASS; [WP4.10](../../studies/phase17/reports/wp4_10_formal_handoff.md): ilk yay NEES/6 1.058 ± 0.022; [WP4.10-R](../../studies/phase17/reports/wp4_10r_formal_handoff.md): 1.108, 0.970, 1.006 |
| Sınırlı TRF | çağıran tanımlar | LRO F2 sürücüsü | yok | [F2 raporu](../../studies/phase17/reports/phase_f2_lro_od.md); kod [bounded_least_squares.py](../../src/lunar_od/bounded_least_squares.py) |
| DMC toplu | 6 durum + ampirik ivme | konum, anlık range-rate | Gauss–Markov | kod [dmc_batch.py](../../src/lunar_od/dmc_batch.py); test [test_dmc_batch_wp4_8d.py](../../tests/test_dmc_batch_wp4_8d.py) |

Bilinen hatalar ve sınırlar:

- `formal` yay handoff'u aşırı iyimserdir. NEES/6, S1'de 23.2'ye ve S2'de 4497'ye çıktı. WP4.10 hükmü INVALID_SETUP'tır. [WP4.10-R](../../studies/phase17/reports/wp4_10r_formal_handoff.md) düzeltmeyi QUALIFIED_M2_MAP_QSMALL hükmüyle doğruladı. Üretim kodu henüz değişmedi.
- WP4.10-R, S1'in ilk yayında NEES/6 = 1.108 ölçtü. Çözüm devir olmadan da yaklaşık %11 iyimserdir. Nedeni BİLİNMİYOR.
- SRIF ilk yinelemelerde toleransı 1e-8'e gevşetir ([assumptions-and-limits.md](../assurance/assumptions-and-limits.md), madde 3).
- Aykırı değer ayıklama tek geçişli 3σ kuralıdır. Ayıklanan oran %30'u geçerse hiçbir ölçüm atılmaz. EST-17 açıktır.
- Renkli gürültü beyazlatması yalnız konum ve range-rate BLS-LM ile DMC toplu yolundadır (REQ-EST-008, [verification-matrix.csv](../assurance/verification-matrix.csv)).

### 2.2 Ardışık filtreler ve yumuşatıcılar

| Kestirici | Çözülen durum | Ölçümler | Süreç gürültüsü | Kanıt ve hüküm |
|---|---|---|---|---|
| SR-UKF ([filters.py](../../src/lunar_od/filters.py)) | 6 durum + sapma + K_SRP + DMC | menzil/az/el, range-rate, sayımlı Doppler | varsayılan yok; adım başına Q, SNC ve DMC seçimli | F4 G2–G3 PASS; [α çalışması](../validation/f4-ukf-alpha-default-2026-12-10.md) |
| CKF3 / CKF5 ([cubature_rules.py](../../src/lunar_od/cubature_rules.py)) | SR-UKF ile aynı | SR-UKF ile aynı | aynı | [M5](../validation/eu-m5-cubature-ladder-2026-12-09.md) PASS: ANEES 6.694 ve 6.714 |
| EKF ([ekf.py](../../src/lunar_od/ekf.py)) | 6 durum + sapma + DMC; K_SRP yok | UKF ile aynı | SNC, DMC | [D3](../../studies/phase17/reports/phase_d3_ekf_rts_smoother.md) QUALIFIED; [D6](../../studies/phase17/reports/phase_d6_ekf_analytic_partials.md) QUALIFIED |
| EKF + RTS | EKF ile aynı | EKF ile aynı | EKF ile aynı | D3 QUALIFIED, yalnız 20 m öncülde |
| IEKS | EKF ile aynı | EKF ile aynı | Q ve DMC seçimli | [D4-R](../../studies/phase17/reports/phase_d4_iterated_smoother.md) QUALIFIED; 300/300 yakınsadı |
| EKF/IEKS + DMC ([dmc.py](../../src/lunar_od/dmc.py)) | + ampirik ivme | EKF ile aynı | σ, τ çağıran verir | [D5-R](../../studies/phase17/reports/phase_d5_dmc.md): yalnız σ = 2e-6 m/s²'de QUALIFIED |
| Gürültü MLE ([noise_mle.py](../../src/lunar_od/noise_mle.py)) | R ölçeği, SNC, DMC σ ve τ | UKF üzerinden | kestirilen büyüklük | [M2](../validation/eu-m2-noise-mle-2026-12-10.md) **FAIL**; M2b ([PR #159](https://github.com/halici21/lunar-orbit-determination/pull/159)) **FAIL**, yalnız yakınsama bayrağında |

Bilinen hatalar ve sınırlar:

- SR-UKF iki yönlü menzili, ışık zamanlı ve aberasyonlu konum profillerini reddeder.
- UKF ve EKF, ay gelgiti, ay ışınımı ve Dünya gölgesi terimlerini taşımaz. İhmal etkileri 165σ ile 762σ arasındadır ([assumptions-and-limits.md](../assurance/assumptions-and-limits.md)).
- DMC, EKF, IEKS ve consider yolları senaryo yapılandırmasından ve masaüstünden erişilemez. İzinli türler `bls_lm`, `srif` ve `ukf`'tir ([scenario_config.py](../../src/lunar_od/scenario_config.py)).
- Consider kovaryansı yalnız istasyon saat ofseti için kullanıldı ([consider_covariance.py](../../src/lunar_od/consider_covariance.py)). Gravite için kampanya (WP4.9) henüz yoktur.

### 2.3 Ayar varsayılanları ve gerekçeleri

| Ayar | Değer | Gerekçe | Değerlendirme |
|---|---|---|---|
| UKF α, β, κ | 0.35, 2, 0 | α çalışması (500 deneme) | 1e-3'ten iyi olduğu ölçüldü. En iyi değer olduğu gösterilmedi. α=1e-3 bozulmasının nedeni BİLİNMİYOR. |
| UKF Q | yok | sahip kararı, EST-14 | Model hatasında kovaryans iyimser kalır. |
| Q ayar kümesi ([q_tuning.py](../../src/lunar_od/q_tuning.py)) | 4 adım-başı durum | el ile seçim | Adım aralığına bağlıdır. M2'de bu ızgara ANEES 71.5 verdi. |
| Uyarlamalı Q | `(NIS/m)^0.2`, [0.1, 100] | kaynak gösterilmedi | Sezgiseldir. Dinamik kısıt taşımaz. |
| Uyarlamalı R | yalnız büyütür | kaynak gösterilmedi | Saklanan NIS şişirme sonrasıdır; bu yüzden yanlıdır (REQ-EST-007). |
| Student-t ν, Huber eşiği | 5, 3.0 | kaynak gösterilmedi | Ağırlık tek geçişlidir. ν kestirimi EU M4'tedir. |
| DMC σ, τ | varsayılan yok; çalışmada τ = 1800 s | D5-R taraması | 1e-6'da NEES 9.38 ve 20.06; 5e-6'da 3.99. Pencere dardır. |
| Ayar puanı ([adaptive_tuning.py](../../src/lunar_od/adaptive_tuning.py)) | NIS + NEES + RMS toplamı | sezgisel | Gerçek durum ister. Yalnız başarılı denemeleri ortalar; hayatta kalma yanlılığı taşır. |

## 3. Kestirici × ölçüt matrisi

**K:** ön-kayıtlı kapıda kullanıldı. **R:** raporlandı, kapı değil. **V:** kod ya da birim testi var, kampanya yok. **–:** yok.

| Ölçüt | BLS-LM | SRIF | SR-UKF / CKF | EKF | RTS / IEKS | DMC |
|---|---|---|---|---|---|---|
| Hata medyanı, p95, en büyük | K¹ | K¹ | K¹ | R | R | R |
| RTN ayrımı | R² | – | – | – | – | R² |
| ANEES, iki taraflı aralık | K | R, K³ | K | K (20 m) | K (20 m) | K |
| ANIS, iki taraflı aralık | yok⁴ | yok⁴ | K | V | V | V |
| NEES zaman geçmişi | – | – | – | – | – | – |
| Güvenilirlik indeksi (NCI) | – | – | – | – | – | – |
| Yenilik beyazlığı | V⁵ | – | R⁵ (lag-1) | – | – | – |
| Yenilik olabilirliği | – | – | V, M2'de kullanıldı | V | – | V |
| NLL ya da enerji puanı (duruma göre) | – | – | – | – | – | – |
| Durum σ kapsaması | – | – | – | – | – | – |
| Gürültü parametresi kapsaması | – | – | K (M2: 93 ve 95/100) | – | – | – |
| Yay sonrası öngörü hatası | K (LRO) | – | – | – | – | K (LRO F3) |
| Yakınsama havzası | R | – | R (D3) | R (D3) | K (D4-R) | K (2 km) |
| Iraksama ve istisna oranı | K | K | K (264 koşu, 0 istisna) | R | K | R |
| Aykırı değer | V | V | V | – | – | – |
| Dinamik model hatası | R⁶ | – | R⁷ | – | K | K |
| Veri boşluğu | – | – | – | – | – | V |
| CRLB / PCRLB | –⁸ | –⁸ | – | – | – | – |
| Süre | R | R | R | R (D6) | R | R |
| Koşullanma | K | K | V (çok gevşek sınır) | – | – | – |

Notlar ve yollar:

1. [benchmark_estimators.py](../../examples/benchmark_estimators.py) ve [paired-benchmark.md](../research/paired-benchmark.md). Kapı yalnız referansa göre değişimi denetler. Doğruluk eşiği değildir.
2. Yalnız LRO–LOLA karşılaştırmasında: [F3 raporu](../../studies/phase17/reports/phase_f3_lro_dmc_smoother.md).
3. SRIF için ön-kayıtlı NEES yalnız WP4.10 ve WP4.10-R handoff çalışmalarındadır.
4. Toplu çözümde yenilik dizisi yoktur. Karşılığı, beyazlatılmış son artık testidir.
5. `ljung_box_test` ve `analyze_average_consistency` yalnız testlerde çağrılır ([diagnostics.py](../../src/lunar_od/diagnostics.py)). Üretimde yalnız lag-1 vardır ([scenarios.py:1072](../../src/lunar_od/scenarios.py)).
6. Gravite hatası altında K_SRP: [MM raporu](../../studies/phase17/reports/phase17_mm_gravity_masquerade_falsification.md).
7. [ukf_spice_mismatch_campaign.py](../../examples/ukf_spice_mismatch_campaign.py): sapma başına tek koşu. Ön-kayıt ve NEES yoktur.
8. Q = 0 ve doğru modelde toplu posterior kovaryans, doğrusallaştırılmış alt sınıra eşittir. Filtreler bu sınıra göre hiç raporlanmadı.

`assess_ukf_operational_stability` sınırları karar vermez: koşul sayısı 1e18, NIS 1e9. Bu sınırlar yalnız tam çökmeyi yakalar.

## 4. Senaryo-parametre matrisi

| Çalışma | Yay | Yörünge, istasyon | Ölçüm, aralık | Öncül σ | Q | Model hatası | Deneme | Tohum |
|---|---|---|---|---|---|---|---|---|
| [WP4.7b testi](../../tests/test_mc_consistency_wp4_7b.py) | 1 sa | 100 km, 3 | menzil/açı, 60 s | 200 m, 0.2 m/s | 0 | yok | 100 | 20261102 |
| F4 G3 | aynı | aynı | aynı | aynı | 0 | yok | 100 | 20261206 |
| α çalışması | aynı | aynı | aynı | aynı | 0 | yok | 500 | 20261211 |
| M5 | aynı | aynı | aynı | aynı | 0 | yok | 100 | 20261209 |
| M2 / M2b | aynı | aynı | aynı | aynı | 1e-8 m²/s³ | yok (Q doğru yapıda) | 100 + 100 | M2b: 20261212 |
| Eşli kıyas | 0.5 sa | nokta kütle, 4 | menzil/açı, 60 s | 200 m, 0.1 m/s | 0 | yok | 32 × 2 | 41000–41031 |
| D3, D4-R | 1 sa | nokta kütle, 3 | konum; range-rate | 20 m, 2 km, 20 km | 0 | yok | 50 / hücre | ortak |
| D5-R | 3 sa | nokta kütle, 3 | konum; range-rate | 2 km | DMC | 2e-6 m/s² ivme; küçük J2 | 20 / hücre | ortak |
| WP4.10 | çok yay | iki senaryo (S1, S2) | S1 range-rate; S2 konum | yaylar arası devir | varyanta göre | raporda | 1000'e kadar | raporda |
| WP4.10-R | 12 yay | üç senaryo (S1–S3) | raporda | yaylar arası devir | 0.1 m, 1e-5 m/s | raporda | 200 + 1000 | 41005, 41006 |
| F3 (gerçek LRO) | 3 gün + 1 gün öngörü | LRO | menzil, Doppler | serbest | DMC | gerçek | 1 gerçekleşme | – |

### 4.1 Tek senaryoya dayanan sonuçlar

Aşağıdaki sonuçlar yalnız "1 sa / 100 km / 3 istasyon / menzil-açı / 200 m" ailesi için geçerlidir:

- UKF varsayılanı α = 0.35 tutarlıdır.
- CKF3, CKF5 ve UT(0.35) pratikte eşittir.
- SR-UKF kovaryansı gerçekçidir (F4 G3).
- M2b karışımı tutarlıdır.

Şu eksenler SR-UKF için ön-kayıtlı olarak hiç değişmedi: yay uzunluğu, yörünge yüksekliği, dışmerkezlik, β açısı, istasyon sayısı, ölçüm aralığı, Doppler, öncül büyüklüğü, model hatası, boşluk.

### 4.2 Deneme sayısı ve aralık genişliği (sonradan hesap)

Altı serbestlik derecesi için ANEES'in standart hatası √(12/N)'dir.

| N | Standart hata | %99 aralık | Varyans %10 iyimserse yakalama | %20 iyimserse | %30 iyimserse |
|---|---|---|---|---|---|
| 20 | 0.775 | [4.19, 8.18] | 0.04 | 0.15 | 0.34 |
| 50 | 0.490 | [4.81, 7.34] | 0.09 | 0.40 | 0.76 |
| 100 | 0.346 | [5.15, 6.93] | 0.19 | 0.74 | 0.98 |
| 200 | 0.245 | [5.39, 6.65] | 0.42 | 0.97 | 1.00 |
| 500 | 0.155 | [5.61, 6.41] | 0.87 | 1.00 | 1.00 |
| 1000 | 0.110 | [5.72, 6.29] | 1.00 | 1.00 | 1.00 |

Sonuç: "PASS" 100 denemede "büyük hata yok" demektir. "Kovaryans doğru" demek değildir. Öneri: kovaryans iddiası için N ≥ 500, tarama için N = 100.

### 4.3 Çoklu karşılaştırma ve eşleme

- M5'te UT(0.35) ANEES'i 6.949 ile %99 aralığın dışındadır. Aynı filtrenin dört başka koşusu aralıktadır.
- Beş koşunun birleşimi (1000 deneme) 6.143 ± 0.110 verir; z = 1.3. Bu, M5'teki değerin örnekleme saçılması olmasıyla uyumludur (sonradan hesap).
- BLS için dört koşunun birleşimi (900 deneme) 5.746 ± 0.115 verir; z = −2.2. BLS hafif kötümser olabilir. Neden BİLİNMİYOR.
- Bağımsız 12 doğru hücrede %99 aralık en az bir yanlış alarmı 0.11 olasılıkla üretir. %95 aralıkta bu olasılık 0.46'dır. Büyük matris, Holm gibi bir düzeltme ister.
- Eşleme iyi yapılıyor. Çalışmalar ortak tohum kullanır. α çalışmasındaki eşli fark 2.644 ± 0.354'tür. [monte_carlo.py](../../src/lunar_od/monte_carlo.py) tohumu `SeedSequence([taban, deneme])` ile üretir.
- ANIS tek başına yetmez. α = 1e-3'te ANEES 7.957 iken ANIS 1.0006 idi (F4 G3b).

### 4.4 Zor bölgelerde ölçülen davranış (kapı dışı)

D3 tablosu, konum RMS hatası / ortalama NEES, hücre başına 50 tohum:

| Hücre | EKF | SR-UKF (0.35) | BLS-LM |
|---|---|---|---|
| konum, 2 km | 31.0 m / 2.9e4 | 0.495 m / 6.92 | 0.469 m / 6.91 |
| konum, 20 km | 2150 m / 2.2e9 | 12.7 m / 1.1e4 | 0.555 m / 6.81 |
| range-rate, 2 km | 1.01 m / 921 | 0.063 m / **22.5** | 0.059 m / 6.45 |
| range-rate, 20 km | 200 m / 5.5e7 | 0.84 m / 2.5e4 | 0.049 m / 5.62 |

Yol: [phase_d3_ekf_rts_smoother.md](../../studies/phase17/reports/phase_d3_ekf_rts_smoother.md). Aynı hücrelerde IEKS, BLS ile aynı sonucu verdi (D4-R).

### 4.5 Gerçek veri

- LRO Doppler artıklarının lag-1 otokorelasyonu 0.74–0.81'dir. Formal σ'lar 2.5–3 kat iyimserdir ([assumptions-and-limits.md](../assurance/assumptions-and-limits.md), madde 10).
- DMC yumuşatıcı (σ = 1e-9 m/s²) öngörü χ²'sini 69 900'den 3 643'e indirdi. Menzil RMS'i 5.21 m'den 1.04 m'ye indi. Ama LOLA'ya göre yol-boyu fark 5.05 m'den 7.52 m'ye çıktı. Hüküm F3_NO_DMC_GAIN'dir.
- GRAIL (WP5.5, A1 yayı): uydurma sonrası Doppler RMS'i 0.711 mm/s'dir. Varsayılan σ 0.1 mm/s'dir. G1 ve G2 kapıları başarısızdır. Değeri ara sonuç dosyasından okudum. Dosya başka çalışma ağacındadır ve commit edilmemiştir. Hükmü WP5.5 raporu verecektir.

### 4.6 Sentetik geometri sınırı

F4, α, M2, M5, D3 ve D5 aynı yayı kullanır. Bu yayda `earth_pos_mci_m = 0`'dır; yani istasyonlar Ay merkezinin çevresindedir
([test_ekf_smoother.py](../../tests/test_ekf_smoother.py)). Örtülme yoktur. Menzil ölçümünün eğriliği gerçeğe göre 50–90 kat büyüktür.
Bu hükümler kendi problemleri için geçerli kalır. Gerçek Dünya–Ay takibine doğrudan taşınamaz. WP4.10 ve WP4.10-R gerçek geometri kullanır.

Gerçek geometride küçük bir geliştirme yoklaması yaptım (hücre başına 8 deneme; kanıt değildir). Sonuçlar
[WP4.11 ön-kaydındadır](../../studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.md):

- SR-UKF büyük öncülde yine iyimserdir (4 sa, range-rate, 2 km: ortalama NEES 2.1e4; MAP referansı 6.5).
- BLS-LM aynı hücrede 8 denemenin hiçbirinde 60 yinelemede yakınsamadı. Sentetik geometrideki "BLS tutarlı" sonucu buraya taşınmaz.
  `nielsen` sönümleme 2 denemenin ikisinde yakınsadı.
- 1 saatlik konum yayında büyük öncül sorun çıkarmadı.

Doğrulama koşusu (2026-12-11, hücre başına 300 deneme) bu yoklamanın yerini alır: [WP4.11 raporu](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md).

- SR-UKF, 200 m öncülde NEES/6 = 3.9 ve 2 km öncülde 761 verdi. Yalnız 20 m öncüllü 4 saatlik hücrelerde tutarlıdır.
- IEKS 2 km'ye kadar tutarlıdır. 20 km'de 300 denemenin 63'ünde yakınsamadı.
- BLS-LM `fixed`, 2 km öncülde 300 denemenin 237'sinde yakınsamadı; `nielsen` 102'sinde.

## 5. Literatür

Kaynak künyeleri [references.bib](../references.bib) içindedir. **T:** tam metin (ya da ilgili bölümler) açıldı. **Ö:** yalnız özet açıldı. Uygunluk sütunu bizim yorumumuzdur.

### 5.1 Doğrusal olmayan güncelleme ve nokta kuralları

| Yöntem | Fikir | Kaynaktaki iddia ve senaryo | Maliyet, olgunluk | Bize uygunluk |
|---|---|---|---|---|
| CKF [arasaratnam2009] Ö | 2n noktalı kübatür | iki sentetik problemde geleneksel filtrelerden iyi | düşük; yaygın | Elimizde var. M5'te UT(0.35) ile eşit. |
| Yüksek derece: CUT-4/6, w-HOUSE [yang2023] T | dördüncü moment ve üstü | LEO, aykırılı gerçek açı verisi: 3 günde < 60 m RMSE | CUT çok pahalı; HOUSE yaklaşık 2 kat | **Karşı-kanıt:** radar senaryosunda altı filtre 4422–4423 m ile eşittir. Öncelik değil. |
| Tensörlü EKF [park2007] Ö, MDSTT [zhou2025] Ö | yüksek derece geçiş tensörü | cislunar: HEKF doğruluğu, %67 daha hızlı | yüksek kod maliyeti; akademik | Alçak yörüngede yoğun takip bunu gerektirmez (tahmin). |
| Diferansiyel cebir [servadio2020] Ö | polinom güncelleme | doğrusal güncellemeye göre daha gürbüz | yeni bağımlılık; akademik | Uygun değil. |
| Yinelemeli güncelleme, IPLF [garciafernandez2015] Ö | ölçümü posterior çevresinde doğrusallaştır | iki örnekte diğer Gauss filtrelerinden iyi | ölçüm başına birkaç tekrar | **Uygun.** 2 km range-rate hatasını hedefler. |
| LM ve çizgi aramalı IPLS [lindqvist2021] T | yinelemeye sönüm ekle | IEKS çok sayıda gerçekleşmede ıraksadı; IPLS türleri yakınsadı | düşük–orta | **Uygun.** IEKS'imiz Q yolunda çizgi aramasızdır. |
| Özyinelemeli güncelleme [zanetti2012] T | güncellemeyi N küçük adıma böl | yinelemeli KF'nin ıraksadığı skaler örnekte yakınsar | ek N−1 EKF güncellemesi | **Uygun.** En küçük kod değişikliğidir. |
| Alt ağırlıklandırma [carpenter2025] T | büyük öncülde S'yi büyüt | Space Shuttle'da uçtu | çok düşük; operasyonel | Uygun ilk karşılaştırma. Kodumuzda yoktur. |

### 5.2 Süreç ve ölçüm gürültüsü

| Yöntem | Fikir | Kaynaktaki iddia ve senaryo | Maliyet, olgunluk | Bize uygunluk |
|---|---|---|---|---|
| Kovaryans eşleme [myers1976] Ö | yenilikten Q ve R | LEO'da büyük model hatasında iyileşme | çok düşük; klasik | Tek başına yetmez: [stacey2021] CM'yi yanlı buldu; 12 deneme ıraksadı. |
| ASNC ve ADMC [stacey2021] T | CM'yi SNC/DMC yapısına kısıtla | asteroid, 1000 deneme: ASNC konum hatasını CM'ye göre %47 azalttı; ADMC bir %19 daha | ASNC ~%0.01, ADMC %47 ek süre (asteroid örneği) | **Uygun.** `NIS^0.2` kuralının yerini alabilir. |
| Uçuş kanıtı: Starling [kruger2024] T | uyarlamalı Q'lu UKF | dört CubeSat, yalnız açı: göreli belirsizlik menzilin %1.3'ü | uçuş verisi | Olgunluğu destekler. Ay yörüngesi değildir. |
| IMM | model bankası | [stacey2021] T: tutarlı, ama Q sınırlarına duyarlı; lineer örnekte süre +%223 | filtre sayısı kadar | M2b karışımı aynı fikri sabit q için yapar. Yeni paket gerekmez. |
| Varyasyonel Bayes R [sarkka2009] Ö | R'yi durumla birlikte kestir | sentetik veri | düşük; yöntem yaygın | Yay içinde R değişiyorsa uygun. Önce bunun ölçülmesi gerekir. |
| Önceden hesaplanan Q [olson2017] Ö | consider analizinden Q profili | asteroid inişi: consider filtresine denk başarım, ek maliyetsiz | çevrimdışı hesap | **Uygun.** WP4.9 ile aynı girdiyi kullanır. |
| Graviteden Q [slojkowski2015] T, [woodburn2008] T | omission ve commission hatasından Q | LRO ve alçak ay uydusu; filtre bir ay ıraksamadan çalıştı | orta; operasyonel (ODTK) | **Uygun.** Karşı-kanıt: küresel ortalama, kovaryansı çoğunlukla kötümser yapar [woodburn2008]. |
| Vasicek SRP modeli [slojkowski2015] T | sıfırdan farklı uzun dönem ortalama | LRO: C_SRP için Gauss–Markov'dan iyi | düşük | F3 sonrası aday. Kodumuzda yoktur. |
| Beyazlık güdümlü renk öğrenimi [almuhaihi2026] Ö | yenilik otokorelasyonunu en aza indir | genel yöntem | ön baskı | İzle. |
| Renkli ölçüm gürültüsü | ölçüm farkı ya da durum artırma | Bryson ve Henrikson 1968: içerik UNVERIFIED | düşük; klasik | **Uygun.** Toplu yoldaki Prais–Winsten kodumuz hazırdır. |

### 5.3 Gürbüz yöntemler

| Yöntem | Kaynaktaki iddia | Bize uygunluk |
|---|---|---|
| Huber [karlgaard2007] Ö | kirlenmiş Gauss gürültüsünde en büyük varyansı küçültür | Kod var, tek geçişli. Önce aykırılı kampanya gerekir. |
| Student-t [roth2013] Ö | ağır kuyruklu süreç ve ölçüm gürültüsünde KF'nin genellemesi | ν kestirimi EU M4'tedir. |
| Birleşik varyasyonel [li2025] Ö | gürbüzlük ve uyarlamayı birleştirir; yalnız simülasyon | İzle. |
| Korentropi [huang2022] Ö | impulsif gürültüde KF ve Huber'den iyi; çekirdek ayarına bağlı | Ek ayar getirir. Önerilmez. |

### 5.4 Consider, karışım, parçacık, çizge, öğrenme

| Yöntem | Kaynaktaki iddia | Bize uygunluk |
|---|---|---|
| Consider KF [woodbury2010] Ö | asteroid yaklaşmasında daha iyi ve tutarlı kestirim | WP4.9 planlıdır. |
| Gauss karışımı [durant2024] T, [paranjape2026] T | NRHO ve cislunar, seyrek ya da yalnız açı verisi | Yoğun DSN takibinde gerekçe yok. IOD ya da günlerce boşlukta yeniden bak. |
| Izgara tabanlı Bayes [hanson2025] Ö | Enceladus DPO'da topluluk filtrelerinden iyi; maliyeti önemsiz değil | Uygun değil. |
| Çizge eniyilemesi [wen2021] Ö | kentsel GNSS/INS'te EKF'den iyi; kaynağı yineleme ve geçmiş veri | IEKS ve toplu çözüm bu iki kazancı zaten verir. |
| KalmanNet [revach2022] Ö | model hatasında klasik filtrelerden iyi; sentetik örnekler | Eğitim verisi ve kovaryans kanıtı yok. Önerilmez. |
| Sigma-nokta RTS [sarkka2008] Ö | ayrı geri geçişli UKS | EU M6'dadır. |

### 5.5 Operasyonel uygulama

- **NASA filtre kılavuzu [carpenter2025] T:** EKF'yi temel alır. UDU çarpanlamasını, birinci derece Gauss–Markov sapmayı ve Lear alt ağırlıklandırmasını önerir. Sigma-nokta filtrelerini "henüz en iyi uygulama değil" sınıfında tutar. Kılavuz uçuş yazılımını hedefler.
- **ODTK ile LRO [slojkowski2015] T:** Filtre toplam konum RMS'i 62 m, 4 günlük yumuşatıcı 12 m verdi. Filtre, manevra sonrası yeniden yakınsama yüzünden daha kötüdür. GTDS toplu çözümü 30–45 m verdi. Referans GEODYN'dir ve kendisi ~10 m doğruluktadır. Ekip ayarı 70'ten fazla koşuyla seçti. Öngörü hatasını ve filtre–yumuşatıcı tutarlılığını karar ölçütü yaptı.
- **GEODYN ile LRO [mazarico2018] T:** Toplu çözüm, ~2.5 günlük yaylar ve sabit yol-boyu ampirik ivme kullanır. Örtüşme farkı radyalde 50 cm, toplamda < 10 m'dir.
- **GRAIL indirgenmiş dinamik [bertone2021] Ö:** Ampirik ivme ve sözde-stokastik darbe seçimini örtüşme ve uydular arası bağ ile denetler.
- **FDF χ² ayarı [lilly2017] T:** Kovaryans gerçekliğini öngörü hatasının χ² dağılımıyla ölçer. En iyi öngörü ile en iyi kovaryans farklı ayarlarda çıktı.
- **MONTE:** Evans ve ark. 2018 künyesi görüldü; içerik UNVERIFIED.
- **CAPSTONE/NRHO filtre kıyası (Thompson ve ark. 2022):** Bizim soruya en yakın kaynaktır. Tam metin açılamadı (HTTP 403); sonuçları UNVERIFIED.

### 5.6 Ölçütler

- **Güvenilirlik testleri [li2012] Ö ve NCI [li2006] Ö:** NCI güvensizliğin büyüklüğünü ölçer. I² iyimserlik yönünü verir.
- **Sınır [yan2025] T:** NCI ve NEES, iyimserlik ile model yanlılığını ayıramaz. NLL ve enerji puanı birlikte kullanılırsa tanı doğruluğu %80–100'dür.
- **Uygun puanlar [gneiting2007] Ö:** Logaritmik puan ve enerji puanı kesin uygun puanlardır.
- **PCRLB [tichavsky1998] Ö:** Doğrusal olmayan filtre için özyinelemeli alt sınır verir.
- **NEES/NIS ile otomatik ayar [chen2018] Ö:** Gerçek durum yoksa NIS kullanır. F4 G3b, NIS'in tek başına yanıltabileceğini gösterdi.

## 6. Literatürle karşılaştırınca durumumuz

| Konu | Literatür ya da operasyon | Bizde |
|---|---|---|
| Çekirdek algoritma | EKF/UKF, karekök ya da UDU | Yeterli; karekök ve Joseph biçimleri var |
| Büyük öncül | yinelemeli, özyinelemeli ya da alt ağırlıklı güncelleme | Yalnız toplu ve IEKS; filtrede yok |
| Dinamik belirsizlik | graviteden Q, Vasicek, uyarlamalı DMC | Sabit DMC ve SNC; elle ayar |
| Ölçüm bağıntısı | beyazlatma ya da durum artırma | İki BLS yolunda ve DMC toplu yolunda; filtrelerde yok |
| Tutarlılık | çok ölçütlü tanı, öngörü χ², filtre–yumuşatıcı testi | Son epok ANEES ve ANIS |
| Dürüst hüküm | çoğu kaynakta ön-kayıt görülmez | Ön-kayıt, eşli tohum ve açık FAIL kaydı var; bu güçlü yanımızdır |

## 7. Sıralı iş önerisi (en çok 5)

Maliyetler tahmindir. Hiçbir iş sahip onayı olmadan başlamaz.

### 7.1 Ortak filtre zorlama matrisi ve eksik ölçütler — **yeni**

- **Hedeflediği ölçülmüş başarısızlık:** Bütün UKF kapıları tek senaryodadır. D3'ün kapı dışı NEES 22.5 ve 1e4 değerleri görünmez kaldı.
- **Etkenler:** Öncül (200 m, 2 km, 20 km), yay (1 sa, 24 sa) ve ölçüm (konum, sayımlı Doppler). Model hatası (yok, gravite kesmesi, SRP), boşluk ve aykırı değer de girer.
- **Ön-kayıt (onaylandı 2026-12-11):** [WP4.11](../../studies/phase17/configs/wp4_11_filter_stress_matrix_predeclaration.md). Aşağıdaki maddeler ilk öneridir; ön-kayıt onların yerini alır.
- **Tasarım:** Tam çarpım yerine merkez nokta çevresinde tek-etken tasarımı ve birkaç etkileşim hücresi.
- **Ölçütler:** NEES geçmişi, RTN hatası, NCI, NLL, ham NIS, Ljung–Box, durum kapsaması, yay sonrası öngörü hatası, alt sınıra oran, süre.
- **Karar ölçütü:** Hücre başına ANEES %99 aralığı, Holm düzeltmesiyle. Model hatası hücrelerinde 24 sa öngörü χ²'si.
- **Beklenen yarar:** Diğer dört işin kazancı ancak bu zeminle ölçülür.
- **Maliyet:** Küçük bir ölçüt modülü ve bir sürücü. 12 hücre × 200 deneme × 4 kestirici ≈ 9 600 koşu. D3 süreleriyle 1 sa'lik hücreler toplam ~1–2 CPU-saat ister. 24 sa'lik her hücre ~1–3 CPU-saat ekler. Yüksek dereceli gravitede süre artar; ölçülmedi.
- **WP4.9 ile ilişkisi:** WP4.9 yalnız consider yolunu 100×100 / 20×20 gravitede sınar. Bu iş onu değiştirmez; aynı truth üreticisini paylaşmalıdır.
- **Sahip kararı:** Hücre listesi, eşikler ve N.
- **Sonuç (2026-12-11):** `MATRIX_COMPLETE`. D1 (7.3), D2 (7.2) ve D3 (7.4) destekler; D4 (gürbüz varsayılan) ve D5 (BLS-LM sönümleme) kararsız. [Rapor](../../studies/phase17/reports/wp4_11_filter_stress_matrix.md).

### 7.2 Renkli ölçüm gürültüsü — **açık gereksinim (REQ-EST-008)**

- **Başarısızlık:** LRO Doppler lag-1 0.74–0.81; formal σ 2.5–3 kat iyimser. Sentetik τ = 600 s'de beyaz ağırlık NEES ~76 verdi (beklenen 6).
- **İçerik:** Önce iki yönlü BLS-LM ve SRIF'e mevcut Prais–Winsten beyazlatması. Sonra EKF/UKF'ye istasyon başına bir Gauss–Markov durumu ya da ölçüm farkı.
- **Karar ölçütü:** Bağıntılı gürültü hücresinde ANEES %99 aralığı. Gerçek LRO'da Ljung–Box ve öngörü χ²'si; fit ve öngörü günleri önceden dondurulur.
- **Maliyet:** Orta. Toplu bölüm küçüktür. τ kestirimi EU M3'ten gelir.
- **Sahip kararı:** Durum artırma mı, ölçüm farkı mı? M3 ile sıra.

### 7.3 Büyük öncülde yinelemeli güncelleme ya da toplu başlatma — **yeni**

- **Başarısızlık:** SR-UKF NEES 22.5 (range-rate, 2 km) ve 1e4–2.5e4 (20 km).
- **İçerik:** Dört adayı aynı tohumlarla karşılaştır: (a) kısa IEKS penceresiyle başlat, (b) özyinelemeli güncelleme, (c) sönümlü IPLF, (d) alt ağırlıklandırma.
- **Öneri:** (a) ile başla. Kod vardır ve aynı hücrelerde BLS düzeyini ölçtü. WP4.11 bu işi destekledi: IEKS, 2 km'ye kadar her hücrede tutarlı kaldı. Geliştirme yoklaması kısa pencerenin yetmediğini gösterdi; uyarlamalı pencere [WP4.12'de](../../studies/phase17/reports/wp4_12_ieks_start.md) sınandı. Sonuç `NOT_QUALIFIED`: IEKS → EKF saklı konum hücresinde sınırı az farkla aştı (r = 1.14, üst sınır 1.26); IEKS → SR-UKF range-rate yaylarında r ≈ 1.3'te kaldı. Sıradaki adaylar (b), (c) ve (d)'dir.
- **Karar ölçütü:** D3'ün 2 km ve 20 km hücrelerinde ANEES %99 aralığı ve BLS'ye göre konum hatası. 20 m hücresinde sonuç değişmemelidir.
- **Maliyet:** (a) küçük; (b) ve (d) küçük; (c) orta.
- **Sahip kararı:** Filtrenin 2 km üstü öncülü desteklemesi gereklilik mi? Gereklilik değilse "önce toplu çöz" kuralı yeter.

### 7.4 Gravite belirsizliğinden Q ve uyarlamalı DMC — **yeni; M2/M2b'den ayrı**

- **Başarısızlık:** DMC'siz model hatasında NEES 1e5–1e8. D5-R yalnız tek σ'da geçti; komşu değerler geçmedi. 4 durumlu Q ızgarası ANEES 71.5 verdi.
- **İçerik:** (a) GRAIL katsayı hatası ve kesme hatasından, yüksekliğe bağlı Q profili. (b) Kayan pencereli ADMC; `NIS^0.2` kuralının yerine.
- **M2 ile farkı:** M2 ve M2b tüm yay için tek sabit değeri olabilirlikle kestirir. Bu iş fiziksel öncül ve zamanla değişen değer verir.
- **Karar ölçütü:** 7.1'in gravite hücresinde ANEES ve 24 sa öngörü χ²'si. Model uyumlu hücrede hata artışı önceden sınırlanır.
- **Risk:** Literatür, küresel ortalamalı Q'nun ay için çoğunlukla kötümser olduğunu söyler [woodburn2008].
- **Maliyet:** Orta–yüksek. WP4.9'un gravite kovaryans girdisini kullanır; ondan sonra başlamalıdır.
- **Sahip kararı:** Fiziksel Q mu, uyarlamalı DMC mi önce?

### 7.5 Gerçek yayda referanssız puanlama — **yeni**

- **Başarısızlık:** F3'te veri öngörüsü ve LOLA zıt yönde hüküm verdi. LOLA ~10 m toplam doğruluktadır; küçük filtre farkını ayıramaz.
- **İçerik:** McReynolds filtre–yumuşatıcı oranı, yay örtüşmesi ve dondurulmuş öngörü aralığı. RTS zaten vardır; oran hesabı kısadır. Kodda bu test yoktur.
- **Karar ölçütü:** Oran 3'ten küçük olmalıdır. Kaynak, noktaların %99'unun bunu sağlamasını bekler [slojkowski2015]. Önce sentetik yanlış-alarm oranını ölç.
- **Maliyet:** Küçük. Mühürlü LRO doğrulama günleri kullanılmaz.
- **Sahip kararı:** Bu ölçüt LOLA'nın yanında ikinci resmi ölçüt olsun mu?

### 7.6 Mevcut EU paketleriyle ayrım

| EU paketi | Bu incelemenin önerisi |
|---|---|
| M3 sapma τ/σ | 7.2'nin girdisi; olduğu gibi sürsün |
| M4 Student-t ν | sürsün; 7.1'in aykırı hücresinde sınansın |
| M6 sigma-nokta yumuşatıcı | IEKS BLS ile aynı sonucu verdiği için düşük öncelik |
| M7 koşullanma | değişiklik önerisi yok |
| M8 bilgi spektrumu | PCRLB oranı bu pakete eklenebilir |
| M2c gradyan adımı | M2b raporunun önerisi; bu inceleme tekrarlamaz |

### 7.7 Önerilmeyenler

Daha yüksek dereceli nokta kuralı, diferansiyel cebir, parçacık ve karışım filtreleri, korentropi, öğrenen filtreler. Gerekçe: ölçülmüş bir başarısızlığımızı hedeflemezler ya da kanıtları başka problem içindir.

Filtre algoritması olmayan bir önkoşul da vardır. UKF ve EKF gelgit, ay ışınımı ve Dünya gölgesini taşımadan gerçek LRO verisinde adil kıyas yapılamaz.

## 8. Bu incelemenin sınırları

- Sonuçlar raporlardan okundu; hiçbir çalışma yeniden koşulmadı. Bölüm 4.6'daki yoklama tek istisnadır ve kanıt değildir.
- Bölüm 4.2 ve 4.3'teki hesaplar sonradan yapıldı. Hiçbir kapı hükmünü değiştirmez.
- Birleşik ANEES, ön-kayıtlı ve keşifsel koşuları karıştırır. Yalnız yön gösterir.
- [PR #159](https://github.com/halici21/lunar-orbit-determination/pull/159) (M2b) açıktır. Değerleri `main`'de değildir.
- 36 kaynağın 23'ünde yalnız özet okundu (**Ö**). 13 kaynakta tam metnin ilgili bölümleri okundu (**T**). **Ö** satırlarındaki iddialar yazarların kendi özetidir.
- İçeriği açılamayanlar: Thompson ve ark. 2022 (NRHO kıyası), Evans ve ark. 2018 (MONTE), Bryson ve Henrikson 1968, Goff ve ark. 2015 (IMM), Yun ve ark. 2022 (EnGMF), Geeraert ve McMahon 2018 (karekök Schmidt UKF). Bunlardan sonuç çıkarılmadı ve `references.bib`'e eklenmedi.
- Tarama sistematik derleme değildir. Ücretli tam metinler okunmadı.
