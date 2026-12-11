# F5 WP5.5: ikinci bağımsız gerçek veri seti (GRAIL TRK-2-34)

- **Tarih:** 2026-12-11
- **Gereksinim:** REQ-DATA-006
- **Ön-kayıt:** [`wp5_5_second_dataset_predeclaration.md`](../configs/wp5_5_second_dataset_predeclaration.md), sahip onayı 2026-12-09
- **Sonuç kaydı:** [`wp5_5_second_dataset.json`](../results/wp5_5_second_dataset.json), [`wp5_5_reader_gates.json`](../results/wp5_5_reader_gates.json)
- **Kod:** `src/lunar_od/trk234.py`, `tnf_doppler.py`, `odf.py`, `doppler_screening.py`; sürücü `studies/phase17/scripts/wp5_5_grail_od.py`
- **Veri:** depoda yok. MD5 ve SHA-256: [`wp5_5_grail_data_manifest.json`](../configs/wp5_5_grail_data_manifest.json)

## Sonuç: WP5.5 FAIL (hesaplandığı gibi)

Kabul ölçütü şuydu: R1–R3 geçer ve en az 2 bağımsız yay G1, G2 ve G3'ü geçer.
R2 geçmedi. Hiçbir yay G1 ve G2'yi geçmedi. Hiçbir kapıyı, eşiği ya da modeli değiştirmedim.

| Kapı | A1 (GRAIL-A, 2012-03-02) | A2 (GRAIL-B, 2012-04-09) | Sınır |
|---|---|---|---|
| R1 TNF çerçeveleme | PASS | PASS | her SFDU hatasız |
| R2 TNF–ODF uyumu | **FAIL** | **FAIL** | ≥ % 99 kayıt ≤ 1e-6 Hz; rampa ≤ 1e-9 Hz/s |
| R3 birim testleri | PASS | PASS | testler geçer |
| G0 veri yeterliliği | PASS (12 geçiş, 3 kompleks, 10.80 saat) | PASS (6 geçiş, 3 kompleks, 5.52 saat) | ≥ 2, ≥ 2, ≥ 3 saat |
| G1 fit sonrası RMS | **FAIL**: 0.711 mm/s | **FAIL**: 18.30 m/s | < 0.1 mm/s |
| G2 Ljung–Box p | **FAIL**: 0 (Q = 27 588, dof 120) | **FAIL**: 0 (Q = 14 288, dof 50) | > 0.01 |
| G3 yakınsama | PASS: STATIONARY, 7 iterasyon | **FAIL**: MaxIter (30 değerlendirme) | STATIONARY |

Tablodaki p = 0, çift duyarlıklı sayının alt sınırının altındaki değerdir.

## 1. Okuyucu kapıları

**R1 PASS.** Okuyucu A1 dosyasında 397 780, A2 dosyasında 254 129 SFDU'yu hatasız yürüdü.
İki dosyayı da son baytına kadar tüketti. Yanlış uydu kimlikli iki yollu kayıt yok.

**R2 FAIL.** İki ayrı neden var:

1. ODF'nin 1 s'lik sayım aralıkları yarım saniyelerde başlar ve biter. TNF DT17 faz örnekleri bu anlarda yoktur.
   Bu yüzden aynı zaman etiketli TNF aralığı sayısı 0'dır: A1'de 39 264, A2'de 19 966 ODF kaydından hiçbiri eşleşmedi.
2. Rampaların tümü eşleşti (A1 936, A2 483) ve frekans farkı 0 Hz'dir. Rampa hızı farkı en çok 1.00044e-9 Hz/s'dir.
   Sınır 1e-9 Hz/s'dir. A1'de 185, A2'de 87 rampa sınırı aşar. ODF hız alanı 1e-9 Hz/s'ye yuvarlanmıştır.

Ön-kayıt R2 için "kayıtların çoğunda tam uyum" bekliyordu. Bu beklenti tutmadı.
Kapıyı yazarken ODF'nin yarım saniyelik etiketlerini bilmiyordum.

*Keşifsel R2-X:* ODF aralığını TNF fazının ara değerlemesiyle karşılaştırdım (1 s sayım).
Medyan mutlak fark A1'de 0.23 mm/s, A2'de 0.15 mm/s'dir. Bu fark ara değerleme hatasını içerir, kapı değildir.
A1'de en büyük fark 13.1 Hz'dir (DSS-54). Bu aykırı değerin nedeni BİLİNMİYOR.

**R3 PASS.** Okuyucu, Doppler, ODF, dedektör ve UTDF testleri geçti.

## 2. Yaylar ve ayıklama

Ayıklama hiçbir artık değeri kullanmaz.

| Sayım (10 s aralık) | A1 | A2 | A1_x1 | A2_x1 |
|---|---:|---:|---:|---:|
| Kullanılabilir | 3888 | 1987 | 3810 | 1949 |
| OUTSIDE_WINDOW | 347 | 767 | 347 | 767 |
| THRUSTER | 21 | 0 | 21 | 0 |
| PHASE_RESTART | 2 | 2 | 2 | 2 |
| RUN_START (yalnız X1) | – | – | 78 | 38 |

Yedek yay R1 (2012-05-01) açılmadı. İki birincil yay da G0'ı geçti.
Okuyucu yalnız R1'in dosya çerçevesini denetledi.

## 3. Ön-kayıtlı fit'ler

| Nicelik | A1 | A2 |
|---|---|---|
| Fit öncesi RMS | 15.4 m/s | 18.4 m/s |
| Fit sonrası RMS (G1) | 0.711 mm/s | 18.30 m/s |
| Çözücü durumu | STATIONARY | MaxIter (30 değerlendirme) |
| K_SRP (m²/kg) | 5.4e-12 (alt sınırda; formal σ 2.5e-3) | 8.9e-27 (alt sınırda; formal σ 4.6e-3) |
| C_T (m/s²) | 1.06e-8 ± 0.28e-8 | −3.81e-5 (yakınsamadı) |
| S_T (m/s²) | −6.56e-8 ± 0.75e-8 | 6.30e-5 (yakınsamadı) |
| D1: JPL SPK boyunca RMS | 0.321 mm/s | 18.36 m/s |
| C1: fit − JPL SPK, 3B RMS | 71.3 m | 20.6 km |
| C1: R / I / C RMS | 0.47 / 45.3 / 55.2 m | 3056 / 19 035 / 7173 m |

Formal σ, beyaz gürültü varsayar. Artıklar beyaz değildir. Bu yüzden σ değerleri gerçek hatayı küçük gösterir.

**A1.** Geçiş ortalamaları −0.73 ile +1.12 mm/s arasında yavaşça kayar. Bu, yay boyunca biriken bir dinamik hatayla uyumludur.
K_SRP alt sınıra dayandı. S_T önselinden (σ = 1e-8 m/s²) 6.6σ uzaktadır. Bu, ampirik terimlerin modellenmemiş bir ivmeyi soğurduğuna işaret eder; nedenini ayırmadım.

**A2.** İki DSS-24 aralığı (2012-04-09 06:38:40 ve 06:38:50 UTC) −578.6 ve −579.1 m/s sapar.
Maliyetin neredeyse tamamı bu iki aralıktan gelir: 2 × (579 / 1e-4)² ≈ 6.7e13.
Çözücü bu iki aralığa uymak için yörüngeyi JPL SPK'sından 20.6 km uzaklaştırdı ve ampirik ivmeyi önselin yaklaşık 4000–6000 katına çıkardı.
Diğer geçişlerin fit sonrası RMS değeri bu yüzden 0.3–1.6 m/s'dir. A2 parametreleri fiziksel olarak yorumlanamaz.
Dedektör A1 bir koşunun kenarındaki aralıkları sınamaz, bu nedenle ayıklama iki aralığı tuttu.
İki aralık, ±35 kHz uplink taramalarının arasındadır. Nedenin uplink geçişi olduğu bir hipotezdir, kanıtlamadım.

## 4. D1: JPL SPK'sı boyunca artıklar (kestirim yok)

| Yay | RMS | Geçiş ortalamaları | Geçiş RMS aralığı |
|---|---|---|---|
| A1 | 0.321 mm/s | −0.19 … +0.03 mm/s | 0.19–0.65 mm/s |
| A2, iki bozuk aralık dışında (X1 ayıklaması) | 0.193 mm/s | −0.20 … −0.08 mm/s | 0.14–0.23 mm/s |

- D1, okuyucu ve ölçüm modelini 0.2–0.3 mm/s düzeyinde JPL'in kendi yörünge çözümüyle tutarlı bulur.
- D1'in kendisi de G1 sınırının üstündedir ve beyaz değildir.
- A1'de ve keşifsel A2_x1'de fit sonrası RMS, D1 RMS'ten büyüktür (0.711'e karşı 0.321 ve 0.347'ye karşı 0.193 mm/s). Fit'in dinamik modeli JPL yörüngesini 0.1 mm/s düzeyinde izleyemez.

## 5. Keşifsel X1 (kabul için sayılmaz)

X1, her koşunun ilk 60 s'sinde başlayan aralıkları dışlar. Kuralı hiçbir X1 sonucunu görmeden yazdım ama A2 tanısını gördükten sonra yazdım.

| Nicelik | A1_x1 | A2_x1 |
|---|---|---|
| Fit sonrası RMS | 0.710 mm/s | 0.347 mm/s |
| Ljung–Box p | 0 (Q = 26 880, dof 120) | 0 (Q = 14 089, dof 50) |
| Çözücü durumu | MaxIter (30 değerlendirme) | STATIONARY, 10 iterasyon |
| K_SRP (m²/kg) | 1.8e-5 | 1.1e-13 (alt sınırda) |
| C_T, S_T (m/s²) | 1.07e-8, −6.55e-8 | −3.52e-8, −6.68e-8 |
| D1 RMS | 0.321 mm/s | 0.193 mm/s |
| C1 3B RMS | 72.1 m | 39.1 m |

- X1 de G1 ve G2'yi geçmez. FAIL sonucu yalnız iki bozuk aralıktan kaynaklanmaz.
- A1_x1, A1'den yalnız 0.001 mm/s farklıdır. A1'in RMS'ini koşu başı aralıkları belirlemez.
- A2_x1'de DSS-54'ün tek kısa geçişi (13 aralık, yay sonu) +2.55 mm/s ortalama verir. Bu geçiş, önceki geçişin bitişinden yaklaşık 10.6 saat sonradır. Bu, yörünge hatasının gözlemsiz boşlukta büyümesiyle uyumludur.

## 6. Ön-kayıttaki beklentiler ve sonuç

| Beklenti | Sonuç |
|---|---|
| R2: kayıtların çoğunda tam uyum | Tutmadı: 0 ortak zaman etiketi |
| G1: iki yayda FAIL | Tuttu |
| G2: FAIL | Tuttu |
| D1 RMS, G1 RMS'ten küçük | A1: tuttu (0.321 < 0.711 mm/s). A2: tutmadı (18.36 > 18.30 m/s; iki bozuk aralık ikisini de belirler) |
| C1 3B RMS 1 m ile 1 km arasında | A1: tuttu (71.3 m). A2: tutmadı (20.6 km, yakınsamamış fit) |

## 7. Fit neden 0.1 mm/s'ye inmiyor?

Nedeni ayırmadım. Aşağıdakiler aday nedenlerdir, ölçülmüş katkılar değildir:

- **Gravite derecesi.** Model 300. derecede kesilir. JPL SPK'sı 900c9a alanına dayanır.
- **İtici olayları.** A1'de 15:15–15:17 UTC arasında itici olayları vardır. Ayıklama bu aralıkları dışlar, dinamik model hız değişimini içermez.
  A2'de itici olayı yoktur ve A2_x1 yine geçmez. İticiler bu yüzden tek neden olamaz.
- **Işınım modeli.** K_SRP'nin alt sınıra dayanması, top modelin ve ampirik terimlerin gerçek ivmeyi ayıramadığını gösterir. Ay ışınım basıncı modelde yoktur.
- **Ölçüm ortamı.** Troposfer ve iyonosfer iklimseldir. JPL TSAC kalibrasyonunu kullanmadım.

Gürültü tabanı kapının altındadır: A2_x1'de bir DSS-24 geçişinin (393 aralık) fit sonrası std değeri 0.055 mm/s'dir.

## 8. Sınırlamalar

- GL1800F ve `sci_v02` SPK bu günleri içeren GRAIL verisiyle kestirildi. D1 ve C1, JPL çözümüyle tutarlılığı sınar. Görülmemiş veride tahmini sınamaz.
- İstasyon konumunda katı Dünya gelgiti yoktur.
- DSS-24 TNF kayıtlarındaki 7.7e-5 s alma gecikmesini modellemedim.
- THR1B zaman ölçeği UNVERIFIED.
- Işık zamanı ve ortam modeli üretim hattıdır; bu WP onları değiştirmedi.

## 9. Süreç kaydı

- **Kesinti.** Windows Update yeniden başlatması 2026-12-10 03:40'ta dört fit'i sonlandırdı. Sonuç dosyası oluşmamıştı.
  Kısmi maliyet kayıtlarını yeniden başlatmadan önce gördüm. Kayıtlar `results/wp5_5_parts/interrupted_2026-12-10/` altındadır.
- **Yeniden başlatma.** Dört fit'i aynı ölçüt, veri ve başlangıç değeriyle 2026-12-10 13:10'da `712d335` koduyla başlattım.
  `33c9678`'den farklar: keşifsel `--x1-run-start` seçeneği ve yalnız yazan bir değerlendirme kaydı.
- **Tekrarlanabilirlik.** Yeni kayıtlar, kesilen kayıtların 36 satırını (A1 11, A2 17, A1_x1 3, A2_x1 5) geçen süre dışında bit bit tekrarladı.
- **Değişiklik günlüğü.** [`amendment-log.md`](../../../docs/assurance/amendment-log.md): X1, kesinti, G1/G2 ve ön-kayıt metni satırları.
- **LRO hold-out.** Hold-out günlerinin hiçbir dosyasını okumadım.

## 10. Test ve izlenebilirlik

- `tests/test_grail_real_doppler_residual_rms.py` (L5) artık serilerinden RMS ve Ljung–Box p değerini yeniden hesaplar.
  Kabul testi `xfail(strict=True)` durumundadır. Kayıt–test eşitliğini sınayan ikinci test geçer.
- `docs/assurance/verification-matrix.csv`: REQ-DATA-006 durumu `open`.
- WP6.3 aynı TRK-2-34 okuyucusunu kullanır. WP6.3'ün istediği gerçek kayıt fixture'ı depoda yok; sahibin ayrı onayını bekler.

## 11. Sahip kararı bekleyen maddeler

1. WP5.5'in FAIL kaydı bu haliyle kabul edilir mi?
2. R2 için ODF'nin yarım saniyelik etiketlerine uygun yeni bir ön-kayıt yazılsın mı?
3. Yeni bir ön-kayıtla nedenleri ayıran bir çalışma (derece, itici hız değişimi, ışınım) yapılsın mı?
   A1 ve A2 artık görülmüş veridir. Doğrulayıcı bir sonuç için yeni yaylar gerekir.
