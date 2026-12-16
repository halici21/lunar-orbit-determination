# Varsayımlar ve kullanım sınırları

Bu sayfa, `main`'in bugünkü haliyle üretilen bir sonucu yorumlarken bilinmesi gerekenleri listeler.
Ayrıntı ve kanıt: [bağımsız değerlendirme §2–§3](../validation/independent-assessment-2026-10-31.md).
Bir madde ilgili iş paketiyle kapanınca buradan kaldırılır ve değerlendirmedeki satır güncellenir.

## Sentetik sonuçlar

1. **Aynı-model gidiş-dönüş tutarsızlıkları gizler.** Gerçek değer ve tahminci aynı basitleştirilmiş
   modeli paylaştığında X-01 (efemeris/GM/çerçeve nesli), X-02 (Ay J2 kutbu), X-07 (Ay merkezli ışık
   zamanı) ve X-09 (istasyon zinciri) birbirini götürür (X-08 aberasyon çerçevesi WP1.10'da kapatıldı). Sentetik doğruluk
   sayıları gerçek veri doğruluğu değildir.
2. **Tahminci karşılaştırmaları** şu farkları içerir: UKF hızlı yayıcıda
   RK4 + doğrusal efemeris (X-04, MEAS-05; doğrusal Dünya konumu ızgara ortasında ≤117 m sapar, ama yörünge farkı 60 s'de 4.6e-6 m, 1 günde 4.1e-2 m — ölçüm gürültüsünün çok altında, `tests/test_meas05_sigma_ephemeris_fidelity.py` ile sabitlendi).
   (X-06, SRIF adım kabulündeki yol farkı, WP4.1'de kapatıldı. X-14, BLS ve SRIF'in farklı tekillik
   eşikleri, WP4.3'te kapatıldı: tüm batch tahminciler tek `SINGULAR_CONDITION_LIMIT` ve sütun-dengelenmiş
   koşul sayısı kullanır; F4 faz kapısı G4.)
3. **Entegrasyon toleransları** yalnız 8 481 s'lik yaylar için sertifikalıdır; BLS-LM (konum, range-rate,
   iki yönlü menzil) F4 WP4.2-R'den beri her iterasyonu çağıranın toleransında skorlar; SRIF yolları ilk
   iterasyonlarda hâlâ rtol 1e-8'e gevşer ve bu evrede yakınsama ilan edebilir (taranmadı, açık kalem).
   F2 WP2.7 G12'de görülen belirti: gevşek evrede skorlanan maliyet integrasyon gürültüsüdür (yakınsamış
   noktada konumda 3.7e-3, çağıranın toleransında 1e-11), satır araması bu gürültüde adım kabul
   edebiliyor; range-rate'te çağıranın toleransında da ~1e-8 m'lik yarılanmış adımlar kabul ediliyor.
   Kendi çözümünden yeniden başlatılan SRIF 2 yerine 3–8 iterasyon harcıyor; çözüm ≤ 2.6e-8 m oynuyor.
4. **Kuvvet parmak izi** yürütülen efemeris kernel'ini, interpolasyonunu ve Ay dönüş modunu
   kapsamaz; "force parity PASS" bu eksenlerde eşitlik kanıtı değildir.
5. **Varsayılan Ay J2 terimi** (X-02, sahip kararı 2026-11-02) tam epoch'taki MOON_PA_DE440
   kutbu etrafındadır ve GRAIL GRGM1200A (C̄20, R_ref = 1738 km) çiftini kullanır
   (`J2_MOON_GRAIL_UNNORMALIZED`, `R_MOON_GRAIL_REF_M`). Kutup her sağ taraf çağrısında
   `pxform` ile alınır; hızlı UKF sigma yayıcısı aralık ortasındaki kutbu kullanır (1 günde
   2.2e-4 rad sürüklenme). Model yayın epoch'unu ister: `lunar_j2_epoch_et0`, harmonik epoch ya da
   efemeris nesnesinin `et0_s`'i; epoch yoksa ya da eski katsayı verilirse hata verir.
   Eski IAU sabit ortalama kutup modeli (`J2_MOON_UNNORMALIZED`, `R_MOON_M`; figür ekseninden
   1.47–1.62°, DYN-03; J2·R² 4.7e-4 yüksek, DYN-04) `lunar_j2_model="iau_mean_pole_legacy"` ya da
   `use_lunar_j2_model(...)` ile bit-bit aynı seçilebilir; 2026-11-02 öncesi dondurulmuş J2
   tabanları bu modelle yeniden üretilir (R0B `FROZEN_LUNAR_J2_FINGERPRINT` dahil). Izgaralı
   harmonik yolda Ay yönelimi WP1.3'ten beri SLERP ile süreklidir (DYN-05 kapandı).

## Uzun yaylar

5. ~~Tek-sekme sayılan Doppler çözücüsü yay başlangıç epoch'u ~1.3e5 s'yi aştığında giderek daha sık
   `converged=False` döndürür (2.5e6 s'de %94); 28 günlük yay-yay kampanyaları bu yoldan geçemez.~~
   **Kapandı (F1 WP1.4, MEAS-03):** yakınsama ve denklem artıkları yerel ışık zamanlarıyla
   hesaplanıyor; 3e5 s ve 2.5e6 s başlangıçlı ızgaralarda 1000/1000 nokta yakınsıyor.
6. ~~DMC süreç gürültüsü dt/τ ≳ 30 olduğunda hassasiyetini, ≳ 100'de pozitif yarı tanımlılığını kaybeder.~~
   Kapatıldı (WP0.2): βdt > 1 için kapalı form; dt/τ = 5000'e kadar 60 basamaklı kehanete ≤ 1.5e-12 (WP4.8a).

## Gerçek veri

7. Üretim gözlemleri Ay merkezli Newton ışık zamanı kullanır; Shapiro, medya, topocentric zaman ve
   güncel ITRF yalnız iki yönlü menzilin SSB çalışma yolundadır.
8. LRO günleri 262 ve 263 model seçimi, ayıklama ve tanı için kullanılmıştır; bunlar üzerindeki
   tahmin sonuçları bağımsız validasyon değildir. İstasyon bias önselleri LOLA'ya göre artıklardan
   türetilmiştir.
9. LOLA yörüngesinin beyan edilen doğruluğu (~10 m toplam, < 1 m radyal) altındaki farklarla model
   sıralaması yapılmaz.
10. Doppler artıkları güçlü otokorelasyonludur (lag-1 0.74–0.81); beyaz ağırlıklandırmayla verilen
    formal σ'lar 2.5–3× iyimserdir.
15. **Range-rate varsayılanları** anlık geometrik range-rate ve anlık eşlik menzil/açılarıdır (WP2.5'te
    değişmedi; sahip kararı bekliyor). Barycentric sayılan Doppler yanında anlık eşlik menzili SSB tek yönlü
    menzilden 35.5–39.5 km uzaktır; kendi içinde tutarlı sentetik modeldir, ışık zamanı iddiası yoktur.
    Işık zamanlı eşlik için `companion_geometry='apparent_one_way_ssb'` (yalnız `barycentric_dsn`);
    Ay merkezli `apparent_one_way` barycentric Doppler yanında reddedilir.
16. **Işık zamanı Jacobian'ı** WP2.5'ten beri varsayılan olarak `implicit_light_time`'dır (konum profilleri
    ve range-rate eşlik satırları). SSB profillerinde (`one_way_light_time_ssb[_aberrated]`,
    `apparent_one_way_ssb`) Jacobian Ay merkezli çözümden gelir: satır başına ~1.5e-4, v/c mertebesi.
    Birinci derece eşleme (%4.6'ya kadar) adıyla seçilebilir; DMC batch implicit modeli reddettiği için
    orada adıyla istenmelidir. 1 saatlik barycentric Doppler yayındaki BLS-LM 2–3.6 cm tabanı erken
    iterasyon gevşetmesiymiş; F4 WP4.2-R'den beri 0.19 mm.
17. **Landmark optik** (`lunar_landmark_optical`, F2 WP2.6): enlem/boylam varsayılan olarak `MOON_ME_DE440_ME421`
    çerçevesinde okunur (LOLA katalogları); WP2.6 öncesi sessizce `MOON_PA_DE440` idi (163–875 m fark) ve Phase 17
    R1O-OPT / HARDEN sonuçları PA ile üretildi. Kamera tutumu varsayılan olarak dış girdidir (yıldız izleyici);
    tutum tahmin edilen konumdan kuruluyorsa `attitude_source='nadir_from_state'` gerekir (aksi halde Jacobian
    %5.8 eksik). Piksel kuralı `pixel_origin` ile açıktır (varsayılan 'corner', W/2). Mercek bozulması, aydınlatma
    ve küresel olmayan Ay şekli modellenmez.
18. **ΔDOR**: `lunar_od.delta_dor` gözlemi `legacy_synthetic`'tir (Ay merkezli D_S, statik düzlem dalga D_Q;
    SSB modelinden 0.6–1 µs). Üretim gözlemi `relativistic_light_time.delta_dor_ssb`: SSB uzay aracı gecikmesi ve
    aynı modelde kuasar gecikmesi, istasyon zamanında; ortak istasyon yaklaşımları ΔDOR'da sadeleşir. IERS 2010
    konsensüs gecikmesi (`quasar_delay_consensus`) bağımsız kontroldür. ERFA dtdb'nin topocentric terimi DSN
    kompleksleri arasında kesin V·b/c²'den 0.47–0.69 ns sapar: tek tek gecikmeler bu kadar hatalıdır, ΔDOR değil
    (açık kalem). Kuasar doğrultusundaki medya, kuasar yapısı ve Güneş kenarı yüksek mertebe terimi modellenmez;
    hiçbir üretim tahmincisi ΔDOR tüketmez.
19. **Görünürlük maskesi** (F2 WP2.7, MEAS-14) varsayılan olarak geometriktir: uzay aracı, istasyon ve Ay aynı
    epoch'ta. Işık zamanlı maske `analyze_visibility_gap_with_transforms(geometry='light_time_downlink' |
    'light_time_two_way')` ile seçilir (6×6 dönüşüm ve hızlı durum geçmişi gerekir); hangi modun doğru olduğu
    gözleme bağlıdır (tek yönlü ya da iki yönlü) ve fonksiyon bunu bilmez. Geometrik maskede Ay örtmesi sınırları
    ~τ ≈ 1.33–1.35 s, iki yönlü yükselişler ~2τ ≈ 2.6–2.9 s erkendir. Ay küresel (yarıçap yapılandırmadan),
    arazi yoktur: kenar rölyefinin km'si başına 2.7–3.5 s örtme sınırı kayması (10 km'de ~30 s, ışık zamanı
    etkisinin ~20 katı; LOLA DEM ertelendi, sahip kararı bekliyor). Kırılma maskede yoktur. Düzgün olmayan
    ızgarada boşluklar zamanla köprülenir; düzgün ızgarada örnek sayısıyla (davranış değişmedi). Üretilen
    gürültülü azimutlar [0, 2π) içine sarılmaz; artıklar `wrap_to_pi` ile sarılır.

21. **UTDF okuyucu (WP5.6).** Saniye-yıl alanı UTC takvim sayımı olarak okunur; yıl sonu artık saniyesi
    (23:59:60) ayırt edilir, yıl ortası (30 Haziran) artık saniyesi 1 Temmuz 00:00:00'dan ayırt edilemez
    (el kitabı belirtmiyor; gerçek veride doğrulanmadı, LRO 2009 hiçbirini geçmiyor). Aralık süresi TAI farkıdır.
    Yerleşik artık saniye tablosu 2026-07-01'e kadar geçerlidir; sonrası `tai_minus_utc` ister. Sayaç
    denetimleri (`check_doppler_counts`) mevcut çalışmalara uygulanmadı: F2 hattı aynı aralıkları
    |ṙ| > 3000 m/s eşiğiyle gerekçesiz düşürüyor (gün 261/263'te 963 donmuş sayaç, 2 rollover). Süreksizlik
    eşiği 20 mm/s'dir; daha küçük aykırılıklar F2o ayıklamasına kalır. Bayt 53–54 örnek hızı denetlenmez.

## Masaüstü ve CLI

11. Masaüstü uygulaması formda görünmeyen rtol 1e-8 / atol 1e-10 ve 3600 s efemeris adımı kullanır;
    bu ayarlarla üretilen sayılar kütüphane veya tez sayılarıyla karşılaştırılamaz.
12. CLI senaryo koşuları ölçüm gürültüsü tohumunu kaydetmez; `noise=true` koşuları tekrarlanamaz.

## Tahminci ayarları

13. UKF `process_noise` **adım başına ayrık varyanstır** (sahip kararı 2026-11-01, EST-14): Q,
    yayılım adımı dt'den bağımsız her adıma eklenir. Ölçüm aralığı ya da yayılım adımı değişince
    birim zamandaki gürültü değişir; Q taraması ve ayarlanmış Q değerleri yalnız ayarlandıkları
    örnekleme düzeninde geçerlidir. dt'ye bağlı SNC/DMC modeli seçimli olarak kullanılabilir.

14. BLS-LM varsayılan sönümleme takvimi **"fixed"** kalır (sahip kararı 2026-11-02, EST-08; λ/5, ×10, D = diag(AᵀA)):
    dondurulmuş sonuçlar ve kapılar bu takvimle üretildi. Kazanç oranlı Nielsen/Moré takvimi
    `damping_schedule="nielsen"` ile seçilir (WP4.2b); aynı minimuma daha az iterasyonla ulaşır.
    Nielsen seçimli kalır; dondurulmuş sonuçlar yeniden üretilmez.

## Kuvvet modeli ve yayılım

Madde 15–17'nin kaynağı [WP3.1-R önemlilik taraması](../../studies/phase17/reports/wp3_1_materiality_survey.md)
(REQ-DYN-007). Ön kayıtlı koşu kapı vetosuyla WP3_1_INCONCLUSIVE kaldı; aşağıdaki sayılar
olay-bölütlemeli A2 koşusundandır. A2 sonuç görüldükten sonra eklendiği için keşifseldir
([değişiklik günlüğü](amendment-log.md) 2026-11-07). Karar (2026-11-08, sahip ajana devretti): A2'nin
sınıflandırması WP3.2 kapsamının temelidir; REQ-DYN-007, WP3.2'nin ön kayıtlı hold-out tekrarından sonra kapanır.
[WP3.2 S5](../../studies/phase17/reports/wp3_2_s5_replication.md) (2026-11-27) bu tekrarı yaptı: 18 yeni sentetik
hücre (2027–2029, 50–200 km, β katmanları), üretimdeki seçimli terimler, D2 profili. Bütün kapılar geçti;
ön kayıtlı kurala göre REQ-DYN-007 kapandı (`passed`). Dünya J2'si sınırda kaldı ve tekrarlanmadı (0.079).
WP3.2 terimleri seçimli (opt-in) ekler; varsayılanlar ve dondurulmuş sonuçlar değişmez.
Sınırlar 100 km'lik dairesel yörüngeler, 1 günlük yay, üç DSN istasyonu, menzil ve menzil hızı
ve çözülen (x0, K_SRP) için geçerlidir. Daha uzun yay ya da farklı çözülen parametre kümesi yeni bir tarama ister.

15. **Üretimde olmayan ve OD'yi eşiğin üstünde saptıran kuvvetler** (WP3.2'ye kadar). Gerçek veri
    sonuçlarında bunlar model hatasıdır; aynı modeli paylaşan sentetik gidiş-dönüş testleri onları göstermez (madde 1).
    Yanıtlar 1 günlük yayda, 0.1σ eşiğine karşı en kötü hücre, tasarım ve gürültü düzeyindendir:

    | Terim | En büyük yanıt (A2) | S5 hold-out | Not |
    |---|---|---|---|
    | Ay gelgiti (Dünya ve Güneş, derece 2–3) | 230σ | 762σ, tekrarlandı | WP3.2 S1'den beri üretimde seçimli; tablonun altındaki nota bakın |
    | Ay albedo/IR basıncı | 165σ | 181σ, tekrarlandı | yokluğunda kestirilen K_SRP ~%21 düşük çıkar; WP3.2 S2'den beri üretimde seçimli, ön kayıtlı haliyle NOT QUALIFIED (alttaki nota bakın) |
    | Dünya gölgesi | 200σ, yalnız tutulma yaylarında | 290σ, tekrarlandı | yokluğunda K_SRP %19–25 düşük çıkar; WP3.2 S3'ten beri üretimde seçimli, ön kayıtlı haliyle NOT QUALIFIED (alttaki nota bakın) |
    | SRP'de ışık zamanı ve sapınım | 0.11σ, sınırda | 0.167σ, tekrarlandı | Ön kayıtlı terimle 1.4σ çıktı, ama o terim gölgeyi 100 km'deki kontaklarda 3.07 kat uzağa koyuyor. Işın-geçiş geometrisiyle (keşifsel tanı) 0.109. Sapınım ve gölge ışık zamanı ters işaretli; ikisi birlikte uygulanmalı. WP3.2 S4'ten beri üretimde seçimli, ön kayıtlı haliyle NOT QUALIFIED (alttaki nota bakın) |
    | Dünya J2'si | 0.11σ, sınırda | 0.079σ, sınırda, tekrarlanmadı | seçimli, varsayılan kapalı. ITRF93 kutbuyla da 0.078σ |

    **Ay gelgiti seçimli olarak üretimde** (WP3.2 S1, 2026-11-10;
    [rapor](../../studies/phase17/reports/wp3_2_s1_lunar_tide.md)).
    - **Kullanım.** Gelgit `LunarTideOptions(static_field_convention="TIDE_FREE")` ile açılır.
    - **Gelgiti taşıyan yollar:**
      - 6, 42 ve 48 durumlu yayılım;
      - gölge kontakları;
      - truth sarmalayıcısı;
      - konum, menzil hızı ve iki yönlü menzil için BLS-LM ve SRIF.
    - **Varsayılan kapalıdır.** Kapalı yollar değişiklikten önceki çıktıyı bayt bayt aynen üretir.
    - **Gelgiti henüz taşımayanlar:** UKF, EKF, senaryo yapılandırması, CLI ve masaüstü.
    - **Statik alan şartı.** Statik alan kalıcı gelgiti içermemelidir. Bunu yalnız GL1800F'nin etiketi söylüyor.
    - **Çift sayım riski.** Varsayılan J2 ile ya da etiketi bu konuda sessiz GRGM660PRIM ve GRGM1200L ile açmak,
      kalıcı kısmı iki kez sayabilir. Bu kısım varsayılan J2 R²'nin yaklaşık 4.5e-4'ü kadardır.

    **Ay albedo/IR basıncı seçimli olarak üretimde** (WP3.2 S2, 2026-11-11;
    [rapor](../../studies/phase17/reports/wp3_2_s2_lunar_radiation.md)).
    - **Kullanım.** `LunarRadiationOptions()` ile açılır. Fizik WP3.1'in ölçtüğü C6 modelidir (düzgün Lambert
      küresi, albedo 0.12, ε 0.95, gece tabanı 100 K).
    - **Kuadratür (WP3.2 S2-B/S2-D, 2026-12-12;
      [rapor](../../studies/phase17/reports/wp3_2_s2b_lunar_radiation_basis.md)).** Azimut ekseni Güneş yönüne
      hizalıdır; C6'nın |z_x| = 0.9 konisindeki tohum ekseni anahtarı kalktı. Düğüm sayısı 120 × 144'tür
      (C6: 60 × 72). Toplam süreklidir ve Ay-uzay aracı-Güneş düzlemine göre simetriktir. Bağımsız uyarlamalı
      integrale göre en kötü göreli hata 200 + 200 örnekte 9.0e-5'tir (C6: 6.8e-4). Hesap maliyeti 60 × 144
      kuralının yaklaşık 2 katıdır.
    - **Güneş çizgisi yakını (açık madde).** Uzay aracı Güneş çizgisine 1e-4 rad'dan yakınken gradyanın
      yuvarlama hatası ~eps/α² ile büyür (1e-6 rad'da 3.7e-5). Test strict xfail'dir; karar sahibindedir.
    - **K_LRP = K_SRP.** Terim etkin bir `SRPOptions` ister; yoksa ValueError. K duyarlılığına girer.
    - **Taşıyan yollar:** gelgitle aynı (6, 42 ve 48 durumlu yayılım, gölge kontakları, truth sarmalayıcısı,
      konum, menzil hızı ve iki yönlü menzil için BLS-LM ve SRIF). Kapalı yollar bayt bayt aynıdır (50/50).
    - **Taşımayanlar:** UKF, EKF, senaryo yapılandırması, CLI ve masaüstü.
    - **Sayısal taban.** Ayrık kural konumda pürüzsüz değildir (düğümler terminatörü ve ısıl tabanı geçerken
      RHS kırılır). C6 kuralıyla 6, 42 ve 48 durumlu yollar 1.6e-5 m'ye kadar ayrışıyordu (L_G6 FAIL). S2-D
      kuralıyla dört vakada en çok 3.3e-6 m ayrışır ve L_G6 geçer (2026-12-12).
    - **Kapsam dışı.** Tutulmalarda Dünya gölgesinin Ay yüzeyine düşmesi ve ısıl gecikme modellenmez; terim
      umbral evrelerde fazla tahmin edilir.

    **Dünya gölgesi seçimli olarak üretimde** (WP3.2 S3, 2026-11-26;
    [rapor](../../studies/phase17/reports/wp3_2_s3_earth_shadow.md)).
    - **Kullanım.** `EarthShadowOptions()` ile açılır; WP3.1'in ölçtüğü model değişmeden kullanılır (konik,
      6378.137 km'lik küresel Dünya, Ay ve Dünya örtme oranları çarpılır). SRP ivmesini ν_E ile ölçekler;
      etkin bir `SRPOptions` ister, yoksa ValueError. `NO_SHADOW` SRP ile de çalışır.
    - **Taşıyan yollar:** gelgitle aynı. Gölge olayları açıkken Dünya kontakları da kesim listesine girer.
      Kapalı yollar bayt bayt aynıdır (E_G1(b), 79/79).
    - **Taşımayanlar:** UKF, EKF, senaryo yapılandırması, CLI ve masaüstü.
    - **Doğruluk.** Bağımsız küresel başlık kehanetine karşı ν_E farkı ≤ 3.0e-6 (gereksinim 2.5e-4); SPICE gfoclt
      tutulma pencerelerine karşı kontak zamanları ≤ 0.01 s.
    - **Sayısal taban (E_G6 FAIL).** Gölge olayları kapalıyken Dünya yarıgölgesinin sınırlarındaki kırıklar
      6, 42 ve 48 durumlu yolları rtol 1e-13'te 6 saatte 1.2e-5 m'ye kadar ayırır (kapalıyken ≤ 8.8e-7 m).
      Olaylar açıkken fark taban düzeyindedir. Dünya gölgesi açıkken gölgeli yaylarda `PropagationProfile()`
      (olay bölütlemesi) kullanılmalıdır. Birleştirme kararı sahibindir.
    - **Kapsam dışı.** Atmosferin umbrayı büyütmesi (~%2) ve kırılma, Dünya'nın basıklığı, kenar kararması,
      Dünya gölgesinin ışık zamanı kayması (Ay'da ~38 km) ve iki örtücünün örtüşmesi modellenmez.

    **SRP ışık zamanı paketi seçimli olarak üretimde** (WP3.2 S4, 2026-11-27;
    [rapor](../../studies/phase17/reports/wp3_2_s4_srp_light_time.md)).
    - **Kullanım.** `SRPLightTimeOptions(ssb_velocities=...)` ile açılır. Güneş ve Ay'ın SSB hızları bir
      `SSBVelocityTable` içinde gelir (`sample_ssb_velocities` SPICE'tan doldurur); tablo dışında
      EphemerisCoverageError. Etkin bir `SRPOptions` ister, yoksa ValueError.
    - **Model.** WP3.1'in ışın-geçiş terimi değişmeden kullanılır: Poynting–Robertson kuvveti, Güneş yayılım
      anında, Ay ışının geçtiği anda. Kuvvet hıza bağlıdır; STM ve K duyarlılığı hız gradyanını taşır.
      Dünya gölgesi açıkken artım ν_E ile çarpılır.
    - **Taşıyan yollar:** gelgitle aynı. Gölge olayları açıkken ışık zamanlı Ay kontakları geometrik kontakların
      yerine geçer (kesimler ~45 ms kayar). Kapalı yollar bayt bayt aynıdır (LT_G1(b), 83/83).
    - **Taşımayanlar:** UKF, EKF, senaryo yapılandırması, CLI ve masaüstü.
    - **Bilinen model sınırı.** Hız Güneş'e göre alınır; Güneş'in SSB hızı sapınım yönünde iki kez sayılır
      (≤ 5.2e-8 rad). WP3.1 kararı gereği düzeltilmedi.
    - **Ön kayıtlı FAIL'ler.** LT_G3(a) negatif kontrol oranı 21 (gereksinim 100). LT_G4(a) ve (d) FD gradyan
      kapıları ön kayıtlı adımlarda geçmedi. Keşifsel tanıda S4'ün dokunmadığı üretim gradyanı aynı adımda aynı
      hatayı veriyor. Birleştirme kararı sahibindir.
    - **Etki.** 6 saatte konumda 4.7–9.1 mm; OD'de paket olmadan epoch konumu 7.8e-5 m sapar.

16. **Modellenmeden sınırlandırılan kuvvetler.** Ay 1PN Schwarzschild terimi ≤ 0.029σ'dır: günde 2.5 cm,
    ivme 1.3e-10 m/s². Venüs ve Jüpiter ≤ 0.006σ'dır: günde ≤ 0.25 mm, entegrasyon tabanının 10 katının altında.
    S5 hold-out'ta 1PN ≤ 0.013σ, Venüs ve Jüpiter ≤ 0.040σ'dır (H4xS3, günde 1.2 mm). İkisi de 0.1 eşiğinin altında
    kaldı; ikisi de yalnız belgelenir.
    Üretimin Dünya J2'sindeki birim çerçeve (DYN-19'un o kısmı) ITRF93 kutbuna göre ≤ 2.2e-4σ fark yaratır.
17. **Gölgeli alçak yörüngelerde olaysız entegrasyonun sayısal tabanı.** Ay gölgesi ivmesi her
    yarıgölge kontağında kırılır. Olay bölütlemesi yoksa entegratör bu kırıkların üzerinden adım atar;
    `propagate_state` varsayılanı da `shadow_events=False`'tur. Gölgeli 100 km'lik yörüngelerde tek DOP853
    koşusunun tabanı (rtol 1e-12'ye karşı 1e-13) günde 0.2–1.4 m'dir. Olay-bölütlemeli `PropagationProfile()`
    ile taban ≤ 7.5e-5 m'dir. Santimetre ve altındaki karşılaştırmalar gölgeli yörüngelerde
    `PropagationProfile()` ile yapılmalıdır. **WP3.3 (REQ-DYN-006) profil başına ölçümü:** T_LIB (rtol
    1e-11), gölgeli 100 km yörünge, bağımsız olay-bölütlemeli DOP853 1e-13 referansına göre.
    - Varsayılan ADAMS 1 günde 1.07 m, 28 günde 968 m sapar; olaysız DOP853 1 günde 1.47 m sapar. İkisi de
      1 günde 1 m sınıfının dışındadır.
    - `PropagationProfile()` 1, 3 ve 7 günde 2.0e-4, 1.1e-3 ve 1.05e-2 m sapar. 28 günlük yayı temas-tutarlılık
      korumasıyla reddeder (RuntimeError: ön geçiş 1 ms'den fazla kayar). T_THESIS'te bu ret 7 günde gelir.
      Pratik sınır gölgeli yörüngede T_LIB'de ≤ 7 gün, T_THESIS'te ≤ 3 gündür.
    - Olaysız Radau 1, 7 ve 28 günde 1.3e-3, 8.5e-3 ve 6.4e-2 m sapar; 28 günlük yay ~450–700 s sürer.
    - Ön kayıtlı sertifika sonucu çoğunlukla INCONCLUSIVE'dir: referans 100×3000 km yörüngede R_G1'i 1 günde,
      güneşli yörüngede R_G2'yi geçemedi. Orekit noktası WP5.1'e bırakıldı. Ayrıntı:
      [WP3.3 raporu](../../studies/phase17/reports/wp3_3_integrator_certification.md).

## İstasyon konumları

18. `config.py` istasyon tabloları yuvarlatılmıştır; "Goldstone DSN" DSS-14'ten 15.7 km, en yakın antenden 6.0 km,
    "Madrid DSN" 0.22 km, "Canberra DSN" 0.29 km uzaktadır (WP2.4 dilim 4). Bu tablolar kendi içinde tutarlı sentetik
    veri içindir; gerçek veride `lunar_od.dsn_stations.dsn_station` (DSN 810-005 301 Rev. P) kullanılır.
19. `dsn_station` konumu verilen epoch'ta dondurur (`Station` statiktir): gün başına < 0.2 mm hata. Kaynağın beyan ettiği
    mutlak doğruluk 0.1 m'ye kadardır (1σ). Levha hareketi 2027'de Goldstone 0.47 m, Canberra 1.25 m, Madrid 0.74 m birikir.
20. Kutup gelgiti modellenmez: etkisi 1.2 mm, OD'de ≤ 0.004σ (Phase C3). Okyanus yüklemesi modellenmez ve ölçülmemiştir
    (BLQ katsayıları gerekir). DSN dışı istasyonlar (LRO'nun USN sahaları, RD-09) bu kaynakta yoktur.

## Doğrulama platformu

22. **Bazı kapı kararları referans platforma bağlıdır** (sahip kararı 2026-11-27, WP7.1). S1 T_G5(a), D5 G1
    (DMC sonlu fark STM) ve S2 L_G6 değerleri eşiklerine kayan nokta tabanı kadar yakındır. Bu değerler numpy'nin
    SIMD yoluna (AVX-512 ya da AVX2) ve Numba'nın derleme hedefine göre değişir: numpy AVX2'de T_G5(a) 1.43e-7
    (eşik 1e-7) ve D5 G1 1.18e-6 (eşik 1e-6) ölçülür, L_G6 dört durumda geçer. Ölçüm:
    `studies/phase17/results/wp7_1_platform_gate_values/`.
    - **Referans platform:** numpy `AVX512F` ve `AVX512_SKX` dağıtır; Numba `avx512f` olan bir host CPU için derler;
      `NUMBA_CPU_NAME`, `NUMBA_CPU_FEATURES` ve `NUMBA_DISABLE_JIT` ayarlı değildir; Windows C çalışma zamanı
      ucrtbase derleme 26100'dür (Windows Server 2022'nin 10.0.20348 sürümü aynı girdide `asin`'in son bitini
      farklı verir; WP2.7 G3).
    - Aynı kural PR kademesindeki 7 kayda da uygulanır: WP2.6 Δ-DOR G11, WP2.6 landmark G2/G3/G5, WP2.7 G2/G3 (bit
      bit kayıt) ve WP4.2r G4 (yakınsama yolu `J-Stab`, 14 iterasyon; AVX2'de `Converged`, 37). Kayıtlı S1, S2 ve D5 kararları bu
      platformda üretildi (Ryzen 7 7840HS, Zen 4; aynı değerler AVX-512'li GitHub koşucularında bit bit tekrarlandı).
    - 2026-12-04'te iki K_SRP kestirici testi eklendi: HARDEN-BLS1 (referansta 1 negatif-K adım reddi; AVX-512'li
      koşucuda 0) ve HARDEN-D29 (referansta 2.06e-3 sigma; AVX-512'li koşucuda 1.22e-2, eşik 1e-2). Tanı koşusu 47413478863.
    - **Kanıt:** `tests/reference_platform.py::reference_platform_problem()` numpy'nin `__cpu_features__` değerini ve
      llvmlite'ın host CPU özelliklerini ve ucrtbase.dll sürümünü okur. `python tools/run_tier.py reference` bu kontrolü her testten önce yapar;
      platform dışında test KALIR. Diğer koşularda bu testler gerekçesiyle atlanır; platform dışı GEÇER kanıt değildir.
    - Eşik, oracle ve xfail katılığı değişmedi. Referans platformdaki KALIR, KALIR olarak durur. Ayrıntı:
      [test seviyeleri](test-levels.md#reference-platform-for-simd-sensitive-gates).
