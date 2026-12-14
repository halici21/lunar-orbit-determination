# Güvence belgeleri

NASA-STD-7009A (model ve simülasyon güvenilirliği), NPR 7150.2 Sınıf D ve ECSS-E-ST-40C /
ECSS-Q-ST-80C kritiklik D'nin hafif bir uyarlaması. Kaynak değerlendirme:
[bağımsız teknik değerlendirme 2026-10-31](../validation/independent-assessment-2026-10-31.md).

| Belge | İçerik | Karşılığı |
|---|---|---|
| [intended-use.md](intended-use.md) | Kullanım amacı, kabul ölçütleri, kullanım dışı durumlar | 7009A §4.1 |
| [requirements.md](requirements.md) | Kimlikli gereksinimler ve doğrulama yöntemi | ECSS SRS, NPR 7150.2 SWE-050 |
| [verification-matrix.csv](verification-matrix.csv) | Gereksinim ↔ test ↔ durum | ECSS SVR, SWE-052 |
| [risk-register.md](risk-register.md) | Yaşayan 5×5 risk kaydı | NPR 8000.4 |
| [assumptions-and-limits.md](assumptions-and-limits.md) | Bilinen tutarsızlıklar ve kullanım sınırları | 7009A sonuç raporlama |
| [amendment-log.md](amendment-log.md) | Sonuç görüldükten sonra yapılan ön-kayıt değişiklikleri | 7009A girdi soyağacı |
| [vv-program.md](../plans/active/vv-program.md) | Fazlar, iş paketleri, testler, kabul | ECSS SVVP |
| [proof-to-code.md](proof-to-code.md) | Lean 4 ile ispatlanan Kalman teoremleri ↔ üretim kodu (EU M9) | 7009A doğrulama kanıtı |
| [test-levels.md](test-levels.md) | Test seviyeleri (L0–L7), işaretçiler, CI kadansı, kernel kaynağı (WP7.1–7.2) | ECSS SVVP, NPR 7150.2 SWE-066 |
| [credibility-assessment.md](credibility-assessment.md) | 7009A Ek E faktörlerine göre güvenilirlik seviyeleri, kanıt ve boşluklar (WP8.1) | 7009A §4.3.6, Ek E |
| [document-set.md](document-set.md) | ECSS/NASA belge rolleri (SRS, ICD, SVVP, SVR) ve karşılık dosyalar, eksikler (WP8.3) | ECSS belge seti |

Belgeler yaşayandır: her iş paketi PR'ı ilgili gereksinim satırını, risk durumunu ve doğrulama
matrisini aynı commit'te günceller.
