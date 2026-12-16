# Mühendislik kuralları denetimi — 2026-12-04

Bu rapor `origin/main` `a822f35` kodunu
[mühendislik kurallarına](../../../../.claude/rules/engineering-rules.md) göre denetler.
Rapor kod değiştirmez. Rapor bir başlangıç ölçümüdür (baseline).

## Yöntem

- Kapsam: `src/lunar_od/` (83 modül, 41 413 satır, 1252 fonksiyon),
  `desktop_app/` (55 modül, 12 212 satır), `tests/` (215 dosya, 2334 test fonksiyonu).
- Araç: yalnız Python standart kütüphanesi (`ast`) ile yazılmış betikler.
  ruff, mypy, radon ve coverage kurulu değil. Bu araçları indirmedim.
- Karmaşıklık değeri McCabe yaklaşımıdır: 1 + dal sayısı. radon değeri ±%10 farklı olabilir.
- CI sonuçlarını `gh run list` ve `gh run view` ile GitHub'dan okudum.
- Yerel test koşusu başarısız oldu. Neden: `.venv`, `lunar_od` paketini
  `python_port_main_canonical` checkout'undan yükler. Bu bir ortam sorunudur, repo hatası değildir.
- "Sezgisel" etiketli sayılar otomatik bir kalıpla sayıldı. Bu sayılar bir üst sınır ya da yaklaşık değerdir.

## Özet

| alan | durum |
|---|---|
| common katmanı (`constants`, `project_paths`) | UYAR |
| Birimler (SI, ad sonekleri, sınırda dönüşüm) | çoğunlukla UYAR |
| Dondurulmuş dataclass | UYAR (133/137) |
| `print`, çıplak `except`, `import *`, TODO (kütüphane) | UYAR (0 / 0 / 0 / 0) |
| Test seviyeleri, tier'lar, REQ-SW-003 | UYAR |
| Import döngüsü | UYMAZ (4 döngü, 13 modül) |
| Modül ve fonksiyon boyutu, karmaşıklık | UYMAZ |
| Tip ipucu, ruff/mypy, coverage CI | UYMAZ |
| Sessiz geri dönüş (fallback) | KISMEN (kütüphane 1, masaüstü 14) |
| Tohumsuz rastgelelik | KISMEN (4 yer) |
| Birincil kaynak atfı, `references.bib`, ADR | UYMAZ |
| Tolerans gerekçe yorumu | UYMAZ (sezgisel %14) |
| Nightly CI (`main`) | KIRMIZI |

## Artılar

1. **common katmanı temiz.** `constants.py` ve `project_paths.py`, `lunar_od` içinden hiçbir şey import etmez.
2. **Birim sözleşmesi güçlü.** `constants.py` SI birimi ve birimli ad kullanır (`R_MOON_M`, `MU_MOON_M3S2`).
   Her sabitin yanında kaynak yorumu vardır. `tdm_ingestion.py` km → m dönüşümünü sınırda yapar.
3. **Parametre nesneleri değişmez.** Kütüphanedeki 137 dataclass'ın 133'ü `frozen=True` kullanır.
4. **Kütüphane hijyeni iyi.** `src/lunar_od` içinde `print` yok, çıplak `except` yok, `import *` yok, TODO yok.
   83 modülün hepsinde modül docstring'i var.
5. **Fail-closed kültürü var.** Örnek: `srp.py` K_SRP olmadan çalışmayı reddeder.
   `tests/conftest.py`, kernel ya da GL1800F dosyası yoksa L2+ testi başarısız sayar (REQ-SW-003).
   Repoda yaklaşık 25 alan istisnası var (`TDMFormatError`, `ForceContractError`, `EphemerisCoverageError` vb.).
6. **Test altyapısı olgun.** `tests/levels.py` her dosyayı L0–L7 seviyesine bağlar.
   `--strict-levels` ve `--strict-markers` açık. `tools/run_tier.py` commit, PR, nightly ve release tier'larını tanımlar.
7. **Tekrar üretilebilirlik altyapısı var.** `run_provenance.py` ve `kernel_manifest.py` SHA-256 kaydı tutar.
   `requirements/windows.txt` profilinde 13 bağımlılığın hepsi `==` ile sabitlenmiştir.
8. **`a822f35` üzerinde PR CI yeşil.** Public checks, Library qualification, Documentation ve
   Scientific tiers 2026-12-02 tarihinde `success` verdi.

## Düzeltilmesi gereken yerler

Öncelik: **P1** doğruluk ya da tekrar üretilebilirlik, **P2** bakım, **P3** belge ve kaynak.

### P1-1 Nightly CI `main` üzerinde kırmızı

`Scientific nightly` koşusu `47248483737` (2026-12-04, `a822f35`): **6 failed, 24 errors**, 3104 passed, 149 skipped.

| grup | test | sonuç |
|---|---|---|
| Sayısal | `test_batch_whitening_wp4_5b.py::test_dmc_batch_whitening` | ölçülen 1.212e-3, sınır < 1e-3 |
| Sayısal | `test_r2_measurement_fidelity.py::test_r3_p04b_a07_production_is_no_worse_than_model_s_against_truth[30.0]` | production 2.219e-9, model S 2.066e-9 |
| Tarihsel provenance | `test_r2_measurement_fidelity.py` (3 failed + 10 error), `test_desktop_bridge_provenance.py` (1) | `git show b3928c7…:lunar_od/radiometrics.py` exit 128: yol o commit'te yok |
| Gravity verisi | `test_direct_spice_rhs.py` (8), `test_pines_gradient_numba_parity.py` (6) | GL1800F dosyası CI'da yok; REQ-SW-003 gereği hata |

Kök neden: BİLİNMİYOR. İki sayısal başarısızlık gerçek bir sapma olabilir ya da platform farkı olabilir.
Önceki nightly koşusu listede yok; bu yüzden ilk kırılma tarihi BİLİNMİYOR.

**Öneri:** Önce iki sayısal başarısızlığı yerelde, referans platformda tekrar üret.
Sonra provenance testlerine tam git geçmişi (`fetch-depth: 0`) ya da yol çevirisi (`path-migration.json`) ver.
GL1800F için nightly'ye veri adımı ekle ya da testleri ayrı bir veri tier'ına taşı.

### P1-2 Import döngüleri (4 döngü, 13 modül)

| döngü | nasıl kırılmış |
|---|---|
| `dynamics` ↔ `force_models` ↔ `propagation_contract` | `dynamics.py:2225` modül sonunda import (`# noqa: E402`), `dynamics.py:2191` fonksiyon içi import |
| `media` ↔ `media_partials` | iki yönde fonksiyon içi import |
| `measurements`, `radiometrics`, `relativistic_light_time`, `two_way_range`, `two_way_counted_doppler`, `counted_doppler_ssb` (6 modül) | 9 fonksiyon içi import |
| `observability` → `scenarios` (üst seviye) ↔ `scenarios` → `observability` (fonksiyon içi) | core katmanı orkestrasyon modülünü import eder |

Döngüler çalışma anında hata vermez. Ama import sırası kırılgandır ve katmanlar ayrılamaz.

**Öneri:** Paylaşılan tipleri ve yardımcıları alt bir modüle taşı. Örnekler:
`PreparedArc` → `scenarios` dışına; `zonal_j2_*` ve `body_j2_*` → tek bir alt modüle;
ölçüm zincirindeki ortak olay ve durum tipleri → `measurement_contracts.py`.
Sonra `import-linter` sözleşmesini ekle (P2-3).

### P1-3 Sessiz geri dönüşler

- `src/lunar_od/ekf.py:519`: `cost_of` içinde `except Exception: return np.inf, None`.
  Propagasyon hatası, kodlama hatası ve tip hatası aynı biçimde "sonsuz maliyet" olur. Hata kaybolur.
  **Öneri:** Yalnız beklenen integrasyon hatasını yakala (örn. `LightTimeConvergenceError`, SciPy integrasyon hatası) ve sayısını raporla.
- `desktop_app/`: 33 geniş `except Exception`, bunların 14'ü sessiz (`pass`, `return`, `continue`).
  Örnekler: `controllers/analysis_controller.py:1010, 1259, 1266, 1268`, `controllers/ground_track_controller.py:672, 685, 992, 1012`.
  `analysis_controller.py:1010` matplotlib import hatasını sessizce yutar; grafik yüzeyi uyarı vermeden boş kalır.
  **Öneri:** Hatayı en az kullanıcıya ya da log'a yaz. Beklenen istisna tipini daralt.

### P1-4 Tohumsuz rastgelelik

`rng = rng or np.random.default_rng()` kalıbı 4 yerde var:
`measurements.py:1702`, `measurements.py:2039`, `two_way_range.py:713`, `relativistic_light_time.py:1170`.
Çağıran `rng` vermezse gürültü tekrar üretilemez. Kural "tüm rastgeleliği tohumla" der.
**Öneri:** `rng` parametresini zorunlu yap. Çağrı yerlerini aynı değişiklikte güncelle (geriye uyumluluk katmanı yok).

### P1-5 Katman ihlali: core içinde kernel yükleme

- `lunar_frames.py:66`: `from .spice_loader import load_spice_kernels`. Core modülü kernel yükler.
- `dynamics.py:59`: `from .spice_loader import require_moon_pa_de440`. Bu bir kernel ön koşul kontrolüdür.

**Öneri:** Kernel yüklemeyi çağırana bırak. Core modülü yalnız "kernel yüklü mü" kontrolü yapsın ve yoksa hata versin.

### P2-1 Modül boyutu

83 modülün 33'ü 400 satırdan uzun, 10'u 1000 satırdan uzun.

| modül | satır |
|---|---|
| `estimators.py` | 4022 |
| `measurements.py` | 2619 |
| `dynamics.py` | 2446 |
| `filters.py` | 2257 |
| `scenarios.py` | 1815 |
| `radiometrics.py` | 1684 |
| `scenario_config.py` | 1477 |
| `accelerated.py` | 1404 |
| `relativistic_light_time.py` | 1220 |
| `two_way_counted_doppler_reference.py` | 1010 |

### P2-2 Fonksiyon boyutu ve karmaşıklık

138 fonksiyon 50 satırdan uzun. 101 fonksiyonun karmaşıklığı 10'dan büyük.

| fonksiyon | satır | karmaşıklık |
|---|---|---|
| `scenarios.run_batch_arc_sequence` | 722 | 88 |
| `estimators.estimate_two_way_range_bls_lm` | 642 | 93 |
| `estimators.estimate_two_way_range_srif` | 464 | 74 |
| `filters.run_lunar_ukf` | 452 | 72 |
| `estimators.estimate_range_rate_srif` | 270 | — |
| `estimators.estimate_range_rate_bls_lm` | 267 | — |
| `reporting.write_scenario_summary_csv` | 261 | — |
| `scenario_config.scenario_config_from_mapping` | 246 | — |
| `scenario_config._validate_cross_field_rules` | 227 | 58 |

Bu tahmincilerin ortak bir döngü yapısı paylaşıp paylaşmadığını ölçmedim: BİLİNMİYOR.
**Öneri:** Ortak bir yapı varsa, iterasyon iskeletini (tasarım matrisi kurma, güncelleme, yakınsama testi) ayrı fonksiyonlara çıkar.
Bu iş bit-düzeyi baseline'ları etkileyebilir. Ayrı bir iş paketi olarak yap ve dondurulmuş kapıları koş.

### P2-3 Araç kapıları yok

- ruff, mypy, import-linter ve coverage hiçbir workflow'da yok (`.github/workflows/*.yml`). REQ-SW-005 açık.
- Tip ipucu: kütüphanede 1252 fonksiyonun 411'i (%33) tam açıklamalı değil. Masaüstünde 643 fonksiyonun 423'ü (%66).
- `__all__`: kütüphanede 83 modülün 31'inde var. Masaüstünde 0/55.
- Göreli import: kütüphanede 281. Kural yeni kod için mutlak import ister.

**Öneri (WP7.5):** Önce ruff'u yalnız yeni ve değişen dosyalar için aç. Sonra `mypy --strict` için modül modül bir izin listesi kullan.
Önce `constants`, `project_paths` ve `reference_config` ile başla.

### P2-4 İstisna hiyerarşisi yok

Kütüphane 698 kez çıplak `raise ValueError` kullanır. Yaklaşık 25 alan istisnası ayrı ayrı `ValueError` ya da `RuntimeError` türetir.
Ortak bir `LunarODError` tabanı yok.
**Öneri:** `exceptions.py` dosyasını oluştur. Yeni istisnaları ona bağla. Mevcut istisnaları dokunulan modüllerde taşı.

### P2-5 Logging yok

Kütüphane ve masaüstü uygulamasında `logging` kullanan modül sayısı 0. Kütüphane 4 yerde `warnings.warn` kullanır.
`desktop_app/scenario_job.py:33-36` ve `environment_probe.py:22` `print` kullanır.
Bu çıktılar QProcess stdout protokolü olabilir; bu durumda `print` kabul edilebilir. Durum: BİLİNMİYOR, doğrula.

### P2-6 Adsız sayısal eşikler (sezgisel)

Kütüphanede `constants.py` dışında 1113 önemsiz olmayan float sabiti var.
Bunların büyük kısmı meşru tablolardır (`dsn_stations.py` 81, `solid_tide.py` 141, `media.py` 107).
Gerçek sorun tekrarlanan adsız eşiklerdir. Örnek: `distance_m < 1e-3` `dynamics.py:210, 224, 390, 409` satırlarında tekrar eder.
**Öneri:** Tekrarlanan eşikleri birimli adla `constants.py` dosyasına taşı.

### P2-7 Birimler

- `units.py` yok. Dönüşümler modül içi sabitlerdir. Örnek: `station_frames.py:33` (`_MAS`), `station_frames.py:36-37` (`86400.0`).
- 83 modül docstring'inin 21'i birim sistemini açıkça yazar.

**Öneri:** `units.py` dosyasını oluştur (mas→rad, gün→s, km→m). Her dönüşüme NIST SP 811 ya da IERS kaynaklı test yaz.

### P3-1 Kaynak atfı

- 67 üst seviye modülün yalnız 16'sı birincil bir kaynağı adıyla anar.
  Bu core modüllerinde birincil kaynak adı yok: `filters`, `measurements`, `radiometrics`, `srp`, `ekf`,
  `observability`, `two_way_counted_doppler`, `consider_covariance`. Bu modüller çoğunlukla `docs/theory/` ya da faz raporlarına başvurur.
- Kütüphanede yalnız 2 DOI var.
- `docs/references.bib`, `docs/adr/` ve `THIRD_PARTY_NOTICES.md` yok. `LICENSES/` altında ERFA ve pyTMD var.

**Öneri:** Önce SR-UKF (Van der Merwe, Julier), SRIF (Bierman), light-time (Moyer) ve SRP (Montenbruck–Gill) atıflarını ekle.
Her atfı `references.bib` anahtarına bağla. Doğrulayamadığın kaynağı `UNVERIFIED` diye işaretle.

### P3-2 Tolerans gerekçeleri (sezgisel)

463 toleranslı float karşılaştırmasının 67'sinde (%14) 2 satır içinde bir yorum var.
460'ı sabit sayı tolerans kullanır. Gerekçe test docstring'inde olabilir; bu yüzden %14 bir alt sınırdır.
En çok gerekçesiz toleransı olan dosyalar: `test_measurements.py` (28), `test_srp_production.py` (18),
`test_dmc_rtn_wp4_8b.py` (13), `test_ekf_smoother.py` (13), `test_filters.py` (12).

### P3-3 CI'da hiç koşmayan testler

Nightly 149 testi atlar. En büyük gruplar: 52 "read-only campaign data not available", 18 `od_covariance_campaign`,
14 "Phase 13 campaign oracle", 11 "Phase 14 campaign artifact", 13 referans platform.
Bu testler yalnız yerel makinede koşar. **Öneri:** Bu testleri `campaign` tier'ı olarak raporla ve belirli aralıklarla yerelde koş.

### P3-4 Geriye uyumluluk istisnaları

- `scenario_config.py:1123`: `DeprecationWarning` ile "model L için tutulan uyumluluk modu".
- `SCENARIO_CONFIG_FIELDS_ADDED_AFTER_ARCHIVES` ve `test_archived_config_compat.py`: arşivlenmiş config uyumluluğu.

İkisi de tekrar üretilebilirlik sözleşmesidir. Kural bunlara izin verir.
**Öneri:** Her biri için kısa bir ADR yaz. ADR bu kodun neden silinmediğini kayıt altına alır.

## Önerilen sıra

1. P1-1 nightly kırmızısını düzelt (sayısal 2 test önce).
2. P1-3 ve P1-4: küçük ve yerel değişiklikler; hemen yapılabilir.
3. P2-3 WP7.5: ruff, mypy ve import-linter'ı izin listesiyle CI'ya ekle.
4. P1-2 ve P1-5: döngüleri ve kernel yüklemeyi import-linter sözleşmesiyle birlikte kır.
5. P2-1 ve P2-2: tahminci iskeletini ayrı bir iş paketinde, dondurulmuş kapılarla böl.
6. P3: atıf, `references.bib`, ADR ve tolerans yorumlarını dokunulan dosyalarda kademeli ekle.
