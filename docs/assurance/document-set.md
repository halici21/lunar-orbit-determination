# Belge seti (ECSS/NASA, hafif)

V&V programı F8, iş paketi WP8.3. Bu belge bir haritadır. Her ECSS/NASA belge rolü için
depodaki karşılık dosyayı verir. Belge içeriği tekrar etmez; ilgili dosyaya bağlantı verir.
Uyarlama düzeyi [README](README.md) dosyasında yazılıdır: ECSS-E-ST-40C / ECSS-Q-ST-80C
kritiklik D ve NPR 7150.2 Sınıf D.

Durum tarihi: 2026-12-12, `origin/main` `b74129a`.

## Rol haritası

| Rol | ECSS / NASA adı | Depodaki dosya | Durum |
|---|---|---|---|
| SRS | Software Requirements Specification (ECSS-E-ST-40C); NPR 7150.2 SWE-050 | [requirements.md](requirements.md) | Var. Gereksinimler kimlikli. Her satır bir doğrulama yöntemi (T/A/I/D) ve bir WP taşır. |
| ICD | Interface Control Document (ECSS-E-ST-40C) | [docs/development/icd.md](../development/icd.md) | WP8.3 ile eklendi. Giriş ve çıkış formatlarını, birimleri, epoch zaman ölçeklerini ve çerçeveleri listeler. |
| SVVP | Software Verification and Validation Plan | [vv-program.md](../plans/active/vv-program.md) ve [test-levels.md](test-levels.md) | Var. `vv-program.md` fazları ve iş paketlerini verir. `test-levels.md` test seviyelerini ve CI kadansını verir. |
| SVR | Software Verification Report (ECSS-E-ST-40C); NPR 7150.2 SWE-052 | [verification-matrix.csv](verification-matrix.csv) | Var, elle tutulur. Bir üreteç yok. Aşağıdaki "SVR" bölümüne bakın. |

ECSS-E-ST-40C SVVP rolünü iki belgeye böler: doğrulama planı ve geçerleme planı. Bu depo iki
rolü tek programda tutar.

## Bağlı belgeler

Bu belgeler dört rolün dışındadır. Rollerin kanıtını taşırlar.

| Belge | Rolü destekler | Dosya |
|---|---|---|
| Kullanım amacı | SRS (kabul ölçütleri) | [intended-use.md](intended-use.md) |
| Risk kaydı | SVVP | [risk-register.md](risk-register.md) |
| Varsayımlar ve sınırlar | SVR (sonuç raporlama) | [assumptions-and-limits.md](assumptions-and-limits.md) |
| Değişiklik günlüğü | SVR (girdi soyağacı) | [amendment-log.md](amendment-log.md) |
| Çerçeve sözleşmesi | ICD | [frame_transformations.md](../theory/frame_transformations.md) |
| Çerçeve mimarisi ve epoch matrisi | ICD | [frame_architecture_contracts_and_inconsistencies.md](../theory/frame_architecture_contracts_and_inconsistencies.md) |
| CCSDS TDM arayüzü | ICD | [ccsds-tdm.md](../interfaces/ccsds-tdm.md) |
| CCSDS OEM/OPM/OCM dışa aktarımı | ICD | [ccsds-odm.md](../tutorials/ccsds-odm.md) |
| Destek matrisi | SVR | [support-matrix.md](../validation/support-matrix.md) |
| Faz kapı raporları | SVR | [docs/validation/](../validation/) (`f1-` … `f4-phase-gate-*.md`) |

## SVR: doğrulama matrisi nasıl üretilir

Depoda matrisi üreten bir araç yoktur. `tools/` ve `tests/levels.py` bir izlenebilirlik
çıktısı üretmez. Bunu kaynak kodda aradım: `verification-matrix` adını yalnız
`tests/test_xfail_amendment_trace.py` okur.

Bugünkü yöntem şudur:

1. Her iş paketi PR'ı ilgili satırı [verification-matrix.csv](verification-matrix.csv)
   dosyasında elle günceller.
2. `tests/test_xfail_amendment_trace.py` her satırın sütun sayısını denetler. Her strict xfail
   için bir [amendment-log.md](amendment-log.md) satırı olduğunu da denetler.
3. Test sonucu için `python tools/run_tier.py <tier> --junitxml <dosya>` bir JUnit raporu yazar.
   Bu rapor test sonucudur. Gereksinim ile bağlantı kurmaz.

Ölçülen değer (2026-12-12): matris 46 satır içerir. `status` sütununun ilk sözcüğü 21 satırda
`passed`, 22 satırda `partial`, 2 satırda `open`, 1 satırda `verified` olarak yazılıdır.

## Eksikler

| # | Eksik | Etki | Önerilen sahip kararı |
|---|---|---|---|
| G1 | SVR üreteci yok. Matris elle tutulur. | Matristeki `evidence` test kimliği ile test koşusu arasında otomatik bağ yok. Silinmiş ya da adı değişmiş bir test fark edilmez. | Bir üreteç ayrı bir iş paketi olsun: `evidence` düğüm kimliklerini toplayıp JUnit sonucu ile birleştirsin. |
| G2 | `status` sütununda serbest metin var. | Durum değerleri sınırlı bir küme değil. Bir araç durumu güvenle okuyamaz. | Durum değerini (`passed`/`partial`/`open`) ayrı sütuna, açıklamayı `findings` sütununa taşıyın. |
| G3 | ICD'de `UNKNOWN` maddeler var. | Ölçüm CSV'sinin `t_s` zaman ölçeği ve `et0` değeri dosyada yazılı değil. Bazı sonuç CSV sütunlarının birimi yok. | [icd.md §7](../development/icd.md#7-unknown-entries) listesini kodda ya da belgede kapatın. |
| G4 | UTDF, TRK-2-34 ve ODF için paket içi alım (ingestion) yok. | Gözlem satırlarını `studies/phase17/scripts/` betikleri kurar. Bu yolun bir arayüz sözleşmesi yok. | Gerçek veri yolu ürün olacaksa bir REQ-IO gereksinimi ekleyin. |
| G5 | Senaryo JSON'u epoch içermez. | `examples/run_scenario_config.py` epoch'u `fixtures/spice_snapshots.json` dosyasından okur. REQ-IO-003 "JSON koşuyu tam tanımlar" der. Epoch JSON'da değildir. | Epoch alanı eklensin mi, yoksa REQ-IO-003 metni mi daraltılsın? |
| G6 | [frame_transformations.md](../theory/frame_transformations.md) §9 eskidir. | Belge istasyon yer değiştirme modeli yok der. Kodda katı gelgit ve ITRF2020 Helmert dönüşümü vardır (isteğe bağlı). | Belgeye bir revizyon notu ekleyin ([icd.md §5](../development/icd.md#5-documentation-mismatches-found-while-writing-this-icd)). |
| G7 | Yeni belgeler mkdocs gezinmesinde yok. | Web sitesi bu belgeleri göstermez. Sayfa listesi `tools/build_docs.py`, gezinme `docs/mkdocs.yml` içinde tutulur. | Sitede gerekliyse ayrı bir değişiklikle ekleyin. |
