# F2 faz kapısı — 2026-12-05 (hesaplandığı gibi)

**Konu:** `origin/main` @ `c57d174` (F2 WP2.1–WP2.7 birleşmiş). Kapı dalı `f2/phase-gate`.
Dalda kod değişikliği yalnız F2 sürücüsünün tek satırlık onarımıdır (`c03f597`, aşağıda).

**Program tanımı** ([vv-program.md](../assurance/vv-program.md), F2 faz kapısı): gerçek LRO fit
günlerinde artık RMS/bias'ın F2p'ye göre değişimi raporlanır; hold-out'a dokunulmaz.

**Ön-kayıt:** [`studies/phase17/configs/f2_phase_gate_predeclaration.json`](../../studies/phase17/configs/f2_phase_gate_predeclaration.json),
hiçbir kapı değeri hesaplanmadan önce commit'lendi (`4ddb650`). Kriterler sonradan değiştirilmedi.
[Değişiklik günlüğüne](../assurance/amendment-log.md) satır eklenmedi.

**Betik ve sonuç:** [`studies/phase17/scripts/f2_phase_gate.py`](../../studies/phase17/scripts/f2_phase_gate.py),
[`studies/phase17/results/f2_phase_gate.json`](../../studies/phase17/results/f2_phase_gate.json)
(parçalar `studies/phase17/results/f2_phase_gate_parts/`).

## Özet

| Kapı / adım | Sonuç | Kısa gerekçe |
|---|---|---|
| Sürücü onarımı kontrolü | **PASS** | emp = 0 iken onarılmış yayılım `propagate_state` ile bit bit eşit (721 epoch, en büyük fark 0.0) |
| P0 ön-koşu | **PASS** | F2o düzeltme listesi fit günlerinden tam 19 Doppler aralığı çıkarıyor (6851 → 6832) |
| C0 kontrol (3693519 kodu) | **PASS** | F2p kaydını yeniden üretti: menzil RMS göreli hata 0, Doppler RMS 2.2e-16 |
| C1 − C0 (main kodu, tarihsel sayısal profil, sabit parametre) | **değişmedi** (10/10 ölçüt) | menzil RMS +1.24e-5 m, Doppler RMS −6.1e-6 mm/s |
| C2 − C1 (nitelikli sayısal profil, sabit parametre) | **değişmedi** (10/10 ölçüt) | menzil RMS +7.0e-7 m, Doppler RMS +1.49e-4 mm/s |
| G1 yakınsama (C3) | **BEKLİYOR** | C3 yeniden fiti sürüyor (başlangıç 2026-12-05 22:06) |
| G2 fit sonrası (C3) | **BEKLİYOR** | — |
| G3 bozulma yok (C3 − F2p) | **BEKLİYOR** | — |

**Faz kapısı hükmü: BEKLİYOR (C3).** C0–C2 tamam. C3 bitince G1–G3 bu rapora eklenir.

## Temel çizgi (F2p)

- Kayıt: `studies/phase17/results/phase_f2p_lro_three_day_arc_edited.json` (`runs.S1`); ön-kayıt `ed71bfa`; kod `3693519`.
- Veri: geliştirme günleri 2009-260, 261, 262 fit; 2009-263 tahmin (yalnız rapor). Menziller düzeltmesiz.
  F2o'nun düzelttiği 23 sayılan-Doppler aralığı çıkarılır; 19'u fit günlerindedir.
- Model: F2h (GL1800F N = 300, `MOON_PA_DE440`, K_SRP, C_T/S_T, 1e-11 m/s² önselle sabitlenmiş C_N/S_N,
  PAD 103/105/126 menzil bias'ı, tek Doppler bias'ı).
- Sayısal profil: legacy LM, rtol/atol 1e-12/1e-13, 20 s ızgara, kuantize istasyon epoch'ları.
- Kayıtlı fit günü değerleri: menzil RMS 1.0303703 m, Doppler RMS 2.0353858 mm/s, 6832 Doppler aralığı.
- Bölüm: [`lro_data_partition.json`](../../studies/phase17/configs/lro_data_partition.json). Bu kapı mühürlü
  hold-out günlerini ve dışlanan manevra gününü okumaz, yüklemez ve adlandırmaz. 2009-285 kullanılmadı.

## Ön koşul: sürücü onarımı

`phase_f2_lro_od.Problem._propagate_empirical`, `dynamics._build_state_rhs`'i WP1.3'ün eklediği
`j2_rotation_at` / `j2_radius_m` argümanları olmadan çağırıyordu. Bu yüzden `main` üzerinde ampirik terimli
her yayılım (yani `--f2p`) `TypeError` verir. Onarım `*dynamics.lunar_j2_orientation(0.0)` geçirir. Bu satır
WP3.4 commit'i `96b1412` ile aynıdır (o commit henüz `main`'de değil). Çalışma `j2_moon = 0` geçirir; dönüş
kullanılmaz. Kontrol (`--repair-check`): F2p'nin durumu ve K'sı ile 2 saatlik yayda, emp = 0 iken onarılmış
yayılım ile üretim `propagate_state(method="DOP853", shadow_events=True)` arasındaki en büyük fark 0.0.

## Ölçüm modeli

Sürücünün `main` üzerinde çağırdığı varsayılan profil: `relativistic_light_time.solve_two_way` /
`counted_doppler`, `DSN_C2_LIGHT_TIME_MODEL` (SSB ışık zamanı + Shapiro), F2p bağlantı frekanslarında
`MediaModel`, katı gelgit istasyon yer değiştirmesi. Diğer argümanlar kütüphane varsayılanıdır.
Seçmeli (opt-in) F2 özellikleri açılmadı: rampalı uplink, transponder gecikmesi, alıcı zaman etiketi bias'ı
(WP2.3); EOP / Dünya yönelim profilleri (WP2.4); açı gözlemleri için kırılma (WP2.2); ΔDOR / optik (WP2.6);
görünürlük (WP2.7). Bu kapı bu özelliklerin LRO'ya etkisini ölçmez.

## Sonuçlar — sabit parametrede yeniden puanlama (C0, C1, C2)

Tüm satırlar F2p'nin son parametre vektörüyle, fit günlerinde hesaplandı. Menzil m, Doppler mm/s.
Artıklar uydurulmuş bias'lardan sonradır. Ortam: Python 3.13, numpy 2.4.3, scipy 1.17.1, spiceypy 8.2.0,
numba 0.65.1 (`requirements/windows.txt`).

| | C0 (3693519 kodu) | C1 (main, tarihsel sayısal) | C2 (main, nitelikli sayısal) |
|---|---|---|---|
| ızgara / istasyon epoch | 20 s / kuantize | 20 s / kuantize | 10 s / tam |
| menzil n / RMS / ortalama | 6989 / 1.0303703 / −4.0e-6 | 6989 / 1.0303827 / +7.6e-6 | 6989 / 1.0303834 / +1.87e-4 |
| Doppler n / RMS / ortalama | 6832 / 2.0353858 / −0.0011495 | 6832 / 2.0353797 / −0.0011796 | 6832 / 2.0355286 / −0.0012698 |
| menzil PAD 103 RMS / ort. | 1.01690 / +4e-5 | 1.01689 / +5e-5 | 1.01689 / +2.2e-4 |
| menzil PAD 105 RMS / ort. | 1.27336 / −2.8e-4 | 1.27337 / −2.7e-4 | 1.27338 / −9e-5 |
| menzil PAD 126 RMS / ort. | 0.93338 / +2e-5 | 0.93343 / +4e-5 | 0.93343 / +2.3e-4 |
| Doppler PAD 103 (n 4282) RMS / ort. | 2.35601 / +0.02628 | 2.35600 / +0.02626 | 2.35603 / +0.02620 |
| Doppler PAD 105 (n 790) RMS / ort. | 2.10799 / −0.26013 | 2.10795 / −0.26014 | 2.10984 / −0.26045 |
| Doppler PAD 126 (n 1760) RMS / ort. | 0.76302 / +0.04837 | 0.76305 / +0.04829 | 0.76203 / +0.04822 |
| beyazlık menzil: medyan / en büyük gecikme-1 (16 geçiş) | 0.3367 / 0.7331 | 0.3367 / 0.7333 | 0.3367 / 0.7333 |
| beyazlık Doppler: medyan / en büyük gecikme-1 (16 geçiş) | 0.1255 / 0.4452 | 0.1255 / 0.4451 | 0.1248 / 0.4468 |

**C0 kontrol:** menzil RMS kayıtla bit bit aynı (göreli hata 0). Doppler RMS göreli hata 2.2e-16.
Doppler aralık sayısı kayıtla aynı (6832). Kontrol geçtiği için F2p'nin tam ölçüt kümesi C0'dan alındı.

**Geçiş başına (yalnız rapor):** C1 − C0 ve C2 − C1'de hiçbir geçiş bayrak sınırını (menzil 0.05 m,
Doppler 0.10 mm/s) aşmadı. En büyük geçiş RMS değişimi: C1 − C0 menzil 1.7e-4 m, Doppler 1.9e-4 mm/s;
C2 − C1 menzil 1.8e-4 m, Doppler 4.8e-3 mm/s.

### Atıf

1. **C1 − C0 (3693519'dan beri `main`'e giren kod, varsayılan yol):** eşiğine göre en büyük değişim menzil
   PAD 126 RMS'indedir: +5.0e-5 m, eşiğin (0.010 m) %0.5'i. Doppler'de en büyüğü PAD 126 ortalamasıdır:
   |ortalama| 8.2e-5 mm/s azaldı, eşiğin (0.020 mm/s) %0.4'ü. Hiçbir ölçüt eşiği aşmadı. Ön-kayıt
   kuralına göre WP başına atıf gerekmez. F1 ve F2 kütüphane değişiklikleri bu sürücünün varsayılan yolunda
   fit günü artıklarını ölçülebilir biçimde değiştirmez.
2. **C2 − C1 (G4e-R / TRF sayısal profili):** en büyük değişim Doppler PAD 105 RMS'inde +1.9e-3 mm/s'dir
   (eşiğin %9.5'i). Menzil ortalamaları 1.8e-4 m kayar (eşiğin %1.9'u). Hiçbir ölçüt eşiği aşmadı.
3. **C3 − C2 (yeniden fitin soğurduğu):** BEKLİYOR.

## C3 — `main` üzerinde F2p yeniden fiti (BEKLİYOR)

Koşu: `phase_f2_lro_od.py --f2p --workers 8`, varsayılan çözücü (sınırlı TRF, sertifikalı durağanlık).
Veri, düzeltmeler, önseller, ağırlıklar, başlangıç (F2h S1 durumu, K0 = 0.01, ampirik terimler 0) ve tahmin
günü F2p ile aynıdır. Başlangıç 2026-12-05 22:06. İlk artık değerlendirmesi 4280 s sürdü. Aynı CPU'da WP3.4
dört fit koşuyor. Önceki 2 günlük TRF yeniden fitleri 5.3–22.5 saat sürdü. Tahmini süre (ölçülmüş değil):
1–3 gün.

## Uyumluluk

- Ön-kayıt hesaptan önce commit'lendi (`4ddb650`). Kural sonuç sonrası değişmedi.
- Fit ve puanlama günleri ayrıdır (REQ-DATA-001). Hold-out okunmadı (REQ-DATA-002).
- C0 için 3693519 kodu `git archive` ile geçici bir dizine çıkarıldı. Eski sürücü veriyi `REPO.parent/lro_data`
  altında aradığı için o dizine çalışma alanı `lro_data` klasörüne bir bağlantı (junction) eklendi.
  Bu bir yürütme ayrıntısıdır; kriter değişikliği değildir.
- Doğrulama matrisi değişmedi. REQ-MEAS-006 satırı "LRO gerçek veri betikleri (F5) açık" der; bu kapının
  bulgusu (seçmeli F2 özellikleri LRO sürücüsünde kullanılmıyor) bu durumla uyumludur.
