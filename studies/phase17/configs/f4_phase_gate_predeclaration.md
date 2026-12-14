# F4 faz kapısı — ön-kayıt (sahip onaylı 2026-12-06)

Makine okunur kayıt: [`f4_phase_gate_predeclaration.json`](f4_phase_gate_predeclaration.json).
Konu: `origin/main` `0d6d223` (WP4.1–WP4.8 birleşik). Hiçbir kapı hesabı yapılmadı.

[V&V programı](../../../docs/plans/active/vv-program.md) F1 ve F2 için faz kapısı metni verir; F4 için vermez.
Bu taslak kapıları WP4.x kabul sütunlarından, REQ-EST satırlarından ve F1 kapı deseninden
(`17a07b5`, `26ad8b4`) türetir. Sahip onaylamadan hesap başlamaz.

| Kapı | WP | Ne hesaplanır | Eşik | Veri / tohum |
|---|---|---|---|---|
| G1 eşli benchmark | 4.1, 4.2, 4.3 | `examples/benchmark_estimators.py`, küratörlü `docs/figures/benchmark/summary.json` (`47ba179`) ile grup grup | başarı 1.0, istisna yok; SRIF sonlanma ≥ 0.95 (iki gürültü grubu); BLS-LM ve SRIF medyan konum hatası küratörlü değerin %1'i içinde | `benchmark.json`, tohum 41000–41031, gürültü 1 ve 3 |
| G2 SR-UKF istisna | 4.4 | G1 ve G3'teki 264 SR-UKF koşusunda yakalanmamış istisna ve sonlu olmayan durum/kovaryans sayısı | 0 ve 0; EST-10 geri dönüş uyarıları yalnız raporlanır | G1 + G3 |
| G3 MC100 tutarlılık | 4.7 AC-1, 4.6 | `test_mc_consistency_wp4_7b.py` kurulumunun aynısı, yeni taban tohum; BLS ANEES, UKF ANEES, ANIS | her biri istatistik başına iki taraflı %99 χ² aralığında (ANEES [5.1453, 6.9298]; amendment-log 2026-11-02 kuralı); her denemede BLS Converged/J-Stab, tüm UKF güncellemeleri kabul | taban 20261206, 100 deneme; görülmüş tabanlar (20261102, 7) kullanılmaz |
| G4 X-14 | 4.3 | WP4.3/4.3b test dosyaları + kaynakta BLS/SRIF ortak koşul sayısı ve tek sınır sabiti | ikisi de sağlanır | — |
| G5 regresyon | tümü | WP4 hedefli test dosyaları + kernel'lı tam regresyon | 0 başarısız, 0 hata | — |
| G6 izlenebilirlik | tümü | REQ-EST-001…010 durumu; planda adı geçen her testin karşılığı | tümü `passed` ise PASS, değilse PARTIAL ve açık kalemler adıyla | matris |

G3 raporu ayrıca tam %95 aralığını [5.3402, 6.6977] ve plan metnindeki [5.37, 6.69] bandını verir.
Plan metninin alt sınırı χ²(600)/100'ün tam %95 kantili değildir. G3b varyantı aynı denemeleri
varsayılan α = 1e-3 ile koşar; NEES yalnız raporlanır, istisnalar G2'ye girer.

## `partial` REQ'lerin işlenişi

| REQ | Karar | Gerekçe |
|---|---|---|
| REQ-EST-002 (WP4.2) | belgelenmiş sınır | Plan kabul sütunu boş. Açık: iki yönlü BLS-LM sabit sönümlemede; SRIF ilk iterasyonlarda rtol 1e-8'e gevşer (varsayım 3, taranmadı). G1 SRIF sonlanması dolaylı sınar |
| REQ-EST-007 (WP4.6) | belgelenmiş sınır | Tanılar G3'te kullanılır; filtre/rapor bağlantısı, uyarlamalı R, iteratif ayıklama açık |
| REQ-EST-008 (WP4.5) | belgelenmiş sınır | SRIF, iki yönlü BLS-LM, SR-UKF beyazlatması ve consider raporu açık |
| REQ-EST-009 (WP4.7) | AC-1 = G3; AC-2 kapsam dışı | AC-2 (truth 100×100 / filtre 20×20 + consider, NEES %99) consider kovaryans yolunu ister; bu yol yok (REQ-EST-008). Bu bir uygulama işidir, kapı hesabı değildir. Tam F4 PASS'ı engeller |
| REQ-EST-010 (WP4.8) | belgelenmiş sınır | Sayılan Doppler / iki yönlü batch DMC ve SR-UKF ışık zamanlı DMC açık |

**Hüküm kuralı:** G1–G5'ten biri FAIL ise F4 FAIL (hesaplandığı gibi). G1–G5 PASS ve G6'da açık
REQ varsa PARTIAL. Beklenen açık satırlar: REQ-EST-002, -007, -008, -009 AC-2, -010.

**Belge düzeltmesi:** `docs/assurance/assumptions-and-limits.md` madde 2 X-14'ü hâlâ açık fark
olarak sayar; değerlendirme tablosu X-14'ü WP4.3 ile kapalı gösterir. Kapı PR'ı bu metni düzeltir.

**Sahip kararları (2026-12-06, hesaptan önce):** kapı tanımı onaylandı; G3 için istatistik başına %99
aralığı (seçenek A) geçerli, diğer iki aralık yalnız raporlanır; WP4.7 AC-2 kapsam dışı kalır ve ayrı iş paketi WP4.9 olur.

Sonuç görüldükten sonra yapılan her ölçüt değişikliği `docs/assurance/amendment-log.md`'ye yazılır
ve o kapı keşifsel sayılır.
