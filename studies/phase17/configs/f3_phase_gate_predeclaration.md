# F3 faz kapısı — ön-kayıt (sahip onaylı 2026-12-07)

Makine okunur kayıt: [`f3_phase_gate_predeclaration.json`](f3_phase_gate_predeclaration.json).
Konu: `origin/main` `f2fa7f4` (WP3.1–WP3.4 birleşik). Hiçbir kapı hesabı yapılmadı.

[V&V programı](../../../docs/plans/active/vv-program.md) F3 için faz kapısı metni vermez (F4 gibi).
Bu taslak kapıları F3 tablosunun iki sütunundan türetir: "Kehanet / test" (kehanet sütunu) ve
"Kabul" (kabul sütunu). Ek kaynaklar: F3 REQ satırları, standart prosedürün 4–6. maddeleri ve F4
kapı deseni (`fcaed34`, `fbcb1dd`). Sahip onaylamadan hesap başlamaz.

Ad çakışması: amendment-log'daki 2026-10-31 "F3" satırı ve REQ-DATA-001 eski LRO EKF/DMC
çalışmasıdır (WP0.2). Program fazı F3 değildir; bu kapının dışındadır.

| Kapı | WP | Ne hesaplanır | Geçme | Sütun |
|---|---|---|---|---|
| G1 tarama | 3.1 | Programdaki 8 terim için P0, A2, S5 |δθ/σ| değeri, sınıf ve gittiği yer | Eşik 0.1'i aşan her terim WP3.2'de ya da mevcut seçimli üretim terimi; altındakiler varsayımlarda sınırlı | kabul; değeri olmayan terim kehanet açığı (beklenen: panel SRP) |
| G2 terim kehanetleri | 3.2 S1–S4 | Terim başına (a) yayımlanmış/analitik genlik kapısı, (b) complex-step türev bağıl < 1e-9, (c) terim başına Orekit < 1 mm/gün, (d) ön-kayıtlı nitelik durumu | Dört terimde (a)–(d) tamam | kehanet |
| G3 hata bütçesi satırı | 3.2 | `error_budget.csv` içinde S1–S4 terimi başına satır | Her terim için satır var | kabul |
| G4 entegratör | 3.3 | (a) 8 profil × 2 tolerans geçerlilik tablosu ve 192 INTEGRATOR satırı; (b) `test_wp3_3_integrator_certification.py` yeniden koşusu, K_G1 profil sonuçları; (c) WP5.1 O_D/O_L | (a) sağlanır | (a) kabul; (b), (c) kehanet; (b) kayıttan farklıysa yeniden üretim hatası |
| G5 açıklanan pay | 3.4 | Sonuç JSON'unda H1–H8 ve H67 için S_E0 payı ve etiketi, H8 güç hükmü ya da kayıtlı NOT RUN nedeni; veri kapsamı | Koşan her hipotezin payı var; koşmayanın nedeni kayıtlı | kabul; H1, H4 açık kalem |
| G6 regresyon | tümü | Taze `.venv`; hedefli `tests/test_wp3_*.py` + `test_external_oracle.py`; `run_tier.py nightly`; `run_tier.py reference` | 0 başarısız, 0 hata; strict xfail'ler amendment satırıyla listelenir | — |
| G7 izlenebilirlik | tümü | REQ-DYN-006, REQ-DYN-007, REQ-DATA-003, AC-3; planda adı geçen testlerin karşılığı | Hepsi `passed` ise PASS | — |

Hiçbir kapı LRO izleme ya da LOLA verisi okumaz. G5 yalnız kayıtlı WP3.4 özet JSON'unu okur.
Mühürlü hold-out günleri okunmaz. Yeni rastgele çekiliş yoktur.

## Önceden bilinenler

Taslağı yazmak için WP3.x raporlarını okudum. Kayıtlı hükümler bu yüzden biliniyor.

- WP3.2 S1 tüm kapılarda PASS. S2, S3, S4 ön-kayıtlı haliyle NOT QUALIFIED.
- Complex-step denetimi yalnız S1 (1.85e-15) ve S2'de (9.26e-15) var. S3 ve S4 sonlu fark kullandı.
- WP3.2 terimlerinin hiçbiri için Orekit fikstürü yok (WP5.1 D1a–D3 bu terimleri içermez).
- `error_budget.csv` içinde gelgit, LRP, Dünya gölgesi ve SRP ışık zamanı satırı yok.
- WP3.3 K_G1 8 profilin 7'sinde FAIL (strict xfail). WP5.1 O_L D2-50/D2-100'de FAIL.
- WP3.4 WP34_NOT_EXPLAINED. H1 GRGM900C ve H4 panel SRP koşmadı.
- REQ-DATA-003 boş kanıtla `open`. WP3.4 H7 koştu ama satır güncellenmedi.

## Hüküm kuralı

- **FAIL:** G6 kalır; ya da bir yeniden üretim denetimi kalır; ya da bir kabul sütunu kalemi
  (G1, G3, G4(a), G5) hesaplandığı gibi sağlanmaz ve hesaptan önce sahip kararıyla yönlendirilmez.
- **PARTIAL:** FAIL koşulu yok. Ama bir kehanet kalemi kalır ya da eksiktir, bir WP3.2 aşaması
  NOT QUALIFIED'dır, bir WP3.4 hipotezi koşmadı ya da bir F3 REQ satırı `passed` değildir.
- **PASS:** yedi kapı açık kalemsiz geçer.
- Beklenen: D1 seçenek A ile FAIL (G3). D1 seçenek B ile PARTIAL. Bu konuda PASS erişilemez.

## Sahipten istenen kararlar

- **D1 (hata bütçesi satırı):** A (öneri) — hesaplandığı gibi G3 FAIL, F3 kapısı FAIL. Satırlar
  ayrı bir iş paketi olur. B — satırlar hesaptan önce sahip kararıyla WP8.2'ye (UQ raporu,
  "model hatası terimleri F2/F3'ten") yönlendirilir. G3 açık kalem olur, kapı en iyi PARTIAL olur.
- **D2 (kapsam):** G1–G7 ve hüküm kuralı yazıldığı gibi. Yeni kampanya koşusu yok. Kayıtlar
  yeniden puanlanır, testler yeniden koşar.

**Sahip kararları (2026-12-07, hesaptan önce; ana oturum iletti, sahibin sözü "D1 A, approve scope"):**
G1–G7 ve hüküm kuralı yazıldığı gibi onaylandı. D1 seçenek A geçerli: G3 hesaplandığı gibi
değerlendirilir, satırlar ayrı bir iş paketi olur. D2 kapsamı onaylandı.

Kapı PR'ı hata bütçesine satır eklemez. Ekleseydi kapı kendi konusunu düzenleyerek geçerdi.

Sonuç görüldükten sonra yapılan her ölçüt değişikliği `docs/assurance/amendment-log.md`'ye yazılır
ve o kapı keşifsel sayılır.
