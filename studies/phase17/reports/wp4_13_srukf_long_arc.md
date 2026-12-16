# WP4.13 — SR-UKF'nin uzun yay iyimserliğinin tanısı

Tarih: 2026-12-14. Dal: `f4/wp4-13-srukf-long-arc`.
Ön-kayıt: [`wp4_13_srukf_long_arc_predeclaration.md`](../configs/wp4_13_srukf_long_arc_predeclaration.md)
(taslak `44b9d25`, sahip onayı `fee75ab`: K1–K4 = A). Onaydan sonra değişiklik kaydı yoktur.

## Özet

- Çalışma hükmü, hesaplandığı gibi: **`QUALIFIED_STM`**. Altı hücrenin altısı geçerlidir.
- Mekanizma hükmü: **`SUPPORTED`**. M1, M2 ve M3 sağlandı.
- SRUKF_STM altı hücrenin hepsinde iki kapıyı geçti: r 0.898–1.034, G2 üst sınırı en çok 1.0022.
- SRUKF_T13 yalnız L24'te G1'i geçmedi: ÇÖZÜLMEDİ, r = 1.233, aralık [1.140, 1.326]. Öteki beş hücrede iki kapıyı geçti.
- Üretim varsayılanı (SRUKF_T11, rtol 1e-11) uzun range-rate yaylarında İYİMSER: L24'te r = 232, saklı L12H'de 9.81,
  L12'de 1.59. Konum ölçümünde ve 4 saatlik yaylarda TUTARLI.
- Hipotezler: H1 doğru, H2 doğru, H3 yanlış, H4 doğru.
- Üretim kodu değişmedi.

## Koşu

Koşu `082509c` commit'inde, temiz ağaçtan, 44002 tabanıyla ve hücre başına 300 denemeyle yapıldı. Kaynak kimliği
`dff0c7879d17…` idi. Kayıt: [`wp4_13_srukf_long_arc_confirmation.json`](../results/wp4_13_srukf_long_arc_confirmation.json)
ve aynı adlı `.npz`.

**Kesintiler.** Bilgisayar iki gece hazırda bekletmeye geçti ve koşu durdu. Sürücü yalnız bitmiş hücreyi kaydeder; yarım hücre
kaydetmez. Her sürdürmede aynı komut, aynı commit ve aynı kaynak kimliği kullanıldı. Sürücü bitmiş hücreleri kayıttan okudu.
Tohumlar ve deneme sayısı değişmedi. Böylece her hücre tek bir parçada ve tek bir yorumlayıcıyla hesaplandı.

| Parça | Başlangıç | Yorumlayıcı | Süreç | Hesaplanan hücreler (bitiş) | Son |
|---|---|---|---:|---|---|
| 1 | 2026-12-12 23:45 | `python_port_est/.venv` | 8 | L12 (12-13 00:26) | 12-13 02:31, hazırda bekletme |
| 2 | 2026-12-13 22:49 | `python_port_est/.venv` | 6 | L24 (12-14 01:23), L12P (02:10), L12H (03:05) | 12-14 03:06 `BrokenProcessPool`; 03:07 hazırda bekletme |
| 3 | 2026-12-14 13:19 | `python_port_main_canonical/.venv` | 6 | S4 (15:31, 7866 s), S4P (15:48, 1029 s) | 15:48:36, çıkış kodu 0 |

- Kayıttaki `provenance` yalnız 3. parçayı gösterir (6 süreç). Önceki parçaları bu tablo verir.
- **Yorumlayıcı değişikliği.** 12-14 sabahı `python_port_est` çalışma ağacı ve sanal ortamı yoktu. Onu kimin sildiği BİLİNMİYOR.
  İlk sürdürme komutu yorumlayıcıyı bulamadı (çıkış kodu 127) ve hiçbir hücre hesaplamadı. 3. parça
  `python_port_main_canonical/.venv` ile koştu. Bu ortamın düzenlenebilir kurulumu ana dalın `src` klasörünü gösterir. Bu yüzden üç
  parça da bu çalışma ağacından `PYTHONPATH="src;.;studies/phase17/scripts"` ile başlatıldı (filtre oturumunun kaydı). Bu yolla
  `lunar_od` bu ağaçtan yüklenir; bunu ayrıca denetledim. Paket sürümleri aynıydı: Python 3.13.2, numpy 2.4.3, scipy 1.17.1, spiceypy 8.2.0, numba 0.65.1.
- **Yorumlayıcı denetimi.** Filtre oturumu L12'nin 0. denemesini yeni yorumlayıcıyla yeniden hesapladı. Altı kestiricinin 30 değeri
  `L12.npz` ile bit düzeyinde aynı çıktı.
- **Süreç sayısı.** Her deneme kendi tohumuyla hesaplanır (`SeedSequence([44002, deneme])`). Süreç sayısı sonucu değiştirmez.
- Hazırda bekletmeyi başlatan şey BİLİNMİYOR. Olay günlüğü `winlogon` kaynaklı bir kapatma isteği ve S4 durumu gösterir. 3. parça
  başladığında bilgisayar şebeke gücündeydi; makine başka oturumların testleriyle paylaşılıyordu.

**Bağımsız doğrulama.** Etiketleri, kapıları, mekanizma testlerini ve hükmü iki ayrı hesapla hücre dosyalarından
(`outputs/wp4_13/confirmation_300_dff0c7879d17/*.npz`, float64) yeniden hesapladık. Birini filtre oturumu yaptı. Ötekini
koordinasyon oturumu yalnız ön-kayıttan yazdı; sürücüyü ve değerlendirme modülünü kullanmadı. Sonuçlar:

- 36 etiketin hepsi, G1, G2, V0, V1, V4, V5, mekanizma ve hipotezler sürücüyle aynıdır.
- r, r sınırları ve aşma oranı alt sınırı en çok 2.8e-14 farklıdır.
- Ayrı bootstrap çekilişiyle G2 üst sınırları dört ondalıkta aynıdır.
- NEES'i saklanan yörünge çerçevesi hatasından ve kovaryansından yeniden hesapladık: en büyük göreli fark 1.0e-11.

Birleşik `.npz` kaydı NEES'i float64, öteki kayan sayıları float32 saklar (sürücü, `_write_record`). Hüküm float64 hücre
dosyalarından hesaplandı. İki kayıt arasındaki en büyük göreli fark 5.9e-8'dir.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır | Durum |
|---|---|---|---|
| V0, REF | 6 hücrenin 6'sında TUTARLI; r 0.892–1.023 | TUTARLI | PASS |
| V1, REF'in son adımı | her hücrede denemelerin %100'ü; en büyük adım 0.0497 σ (L24) | ≥ %99, ≤ 0.05 σ | PASS |
| V4, model kimliği | en çok 8.9e-3 σ (L24) | ≤ 0.01 σ | PASS |
| V5, tekrar (S4) | 3 deneme bit düzeyinde aynı | aynı | PASS |

V1 ve V4'ün L24'teki payı küçüktür (0.0497'ye karşı 0.05; 8.9e-3'e karşı 0.01). V4'ün 24 saatlik değeri ön-kayıtta da 8.9e-3 idi.
Hiçbir kestiricide başarısız deneme yoktur: her hücrede 0/300.

## Sonuçlar

Ortalama r (beklenen 1) ve etiket. T: TUTARLI, Ç: ÇÖZÜLMEDİ, İ: İYİMSER. Kalın sütunlar adaylardır.

| Hücre | REF | SRUKF_T11 | SRUKF_T12 | **SRUKF_T13** | **SRUKF_STM** | EKF |
|---|---|---|---|---|---|---|
| L12, 12 sa, range-rate | 1.02 T | 1.59 İ | 1.28 Ç | **1.04 T** | **1.03 T** | 1.03 T |
| L24, 24 sa, range-rate | 1.02 T | 232 İ | 5.22 İ | **1.23 Ç** | **1.03 T** | 1.03 T |
| L12P, 12 sa, konum | 0.93 T | 0.94 T | 0.92 T | **0.92 T** | **0.93 T** | 0.93 T |
| L12H, 12 sa, range-rate, saklı O4 | 0.93 T | 9.81 İ | 1.03 T | **0.93 T** | **0.93 T** | 0.93 T |
| S4, 4 sa, range-rate | 0.98 T | 0.97 T | 0.99 T | **0.99 T** | **0.99 T** | 0.99 T |
| S4P, 4 sa, konum | 0.89 T | 0.89 T | 0.89 T | **0.89 T** | **0.90 T** | 0.90 T |

**G2, doğruluk.** RMS konum hatasının REF'e oranı, eşli bootstrap %97.5 üst sınırı (sınır 1.10):

| Aday | L12 | L24 | L12P | L12H | S4 | S4P |
|---|---:|---:|---:|---:|---:|---:|
| SRUKF_STM | 1.0022 | 1.0017 | 1.0002 | 1.0014 | 1.0001 | 1.0011 |
| SRUKF_T13 | 1.0030 | 1.0043 | 1.0002 | 1.0000 | 1.0008 | 1.0007 |

**L24'te SRUKF_T13.** r = 1.233, aralık [1.140, 1.326]. Alt sınır 1.25'in altında ve aşma oranı alt sınırı 0.054 < 0.1216 olduğu için
İYİMSER değildir. Üst sınır 1.25'i aştığı için TUTARLI da değildir.

## Mekanizma

| Koşul | Sonuç | Durum |
|---|---|---|
| M1: SRUKF_T12, L24'te İYİMSER | r = 5.22, aralık [4.79, 5.65]; aşma oranı 0.853 | sağlandı |
| M2: L24'te log NEES, T11 > T12 | 300 çift, ortanca log oranı 3.85, Wilcoxon tek yanlı p = 3.1e-51 | sağlandı (< 0.025) |
| M2: L24'te log NEES, T12 > T13 | 300 çift, ortanca log oranı 1.48, p = 8.7e-51 | sağlandı (< 0.025) |
| M3: L24'te SRUKF_STM ile EKF'nin r farkı | −5.6e-5 | sağlandı (≤ 0.05) |

Mekanizma hükmü `SUPPORTED`'dır. Wilcoxon testi [wilcoxon1945] kaynağına dayanır.

## Hipotezler

| Hipotez | Sonuç |
|---|---|
| H1: SRUKF_STM altı hücrede iki kapıyı geçer | doğru |
| H2: SRUKF_T13, L24'te TUTARLI olmaz | doğru (ÇÖZÜLMEDİ, r = 1.233) |
| H3: SRUKF_T12, L12P'de TUTARLI olmaz | yanlış (TUTARLI, r = 0.924) |
| H4: mekanizma `SUPPORTED` çıkar | doğru |

## Okuma (keşifsel, hükmü değiştirmez)

**Ölçüm türü.** 12 saatlik konum yayında üç tolerans da TUTARLI çıktı. Etki bu kurulumda range-rate yaylarında görülür. Bir açıklama:
konum ölçümü her güncellemede üç konum yönünü doğrudan ölçer ve ince yönler oluşmaz. Bu açıklamayı sınamadım.

**Fazla hata kestirimdedir, kovaryansta değil.** SR-UKF'nin son kovaryansı EKF'ninkinden küçük değildir. EKF'ye göre genelleştirilmiş
özdeğerlerin denemeler üzerindeki ortancası, L24'te en küçük yönde 0.97–0.99'dur. Aynı hatalar ve kovaryanslar çapraz kullanılınca
(L24, ortalama r):

| Kestirici | kendi hatası, kendi kovaryansı | SR-UKF hatası, EKF kovaryansı | EKF hatası, SR-UKF kovaryansı |
|---|---:|---:|---:|
| SRUKF_T11 | 232 | 1140 | 0.88 |
| SRUKF_T12 | 5.22 | 11.7 | 0.93 |
| SRUKF_T13 | 1.23 | 1.41 | 0.98 |
| SRUKF_STM | 1.03 | 1.03 | 1.03 |

SR-UKF'nin kestirimi, kovaryansın kapsamadığı ince bir yönde fazla hata taşır. Bileşen başına RMS hata L24'te T12 için yalnız
%0.4–1.3 büyüktür; fazla hata tek bir bileşende değil, ince bir bileşimdedir. Bu fazla hatanın nasıl oluştuğu BİLİNMİYOR. Bir üretim
düzeltmesi kovaryans kadar ortalamanın yayılımını da ele almalıdır.

**STM tahmini.** SRUKF_STM ile EKF'nin r değerleri her hücrede üç ondalıkta aynıdır. Genelleştirilmiş özdeğerler üç anlamlı
basamakta 1'dir.

**Süre** (deneme başına ortalama, saniye; makine paylaşılıyordu, kaba değerlerdir):

| Hücre | REF | SRUKF_T11 | SRUKF_T12 | SRUKF_T13 | SRUKF_STM | EKF |
|---|---:|---:|---:|---:|---:|---:|
| L12 | 0.7 | 14.3 | 14.6 | 15.3 | 4.3 | 1.8 |
| L24 | 2.9 | 27.9 | 62.4 | 44.9 | 8.5 | 3.6 |
| S4 | 1.3 | 37.4 | 35.7 | 35.6 | 8.1 | 4.4 |

STM tahmini bu ölçümlerde sigma noktası yayılımından 3–7 kat hızlıdır.

## Ana dal ile ilişki

Kayıt `082509c` kodunu gösterir. Ana dal o zamandan beri SR-UKF'ye iki değişiklik aldı: EU M7 2. aşama (`0107cfc`, isteğe bağlı QR
kovaryans güncellemesi) ve EU M8 ek işi (`545b388`: NIS kapısı kuyruğu, Cholesky güncelleme korumaları, isteğe bağlı gürbüz ağırlık R).
Bu dal ana dalı `750028a` commit'inde birleştirdi.

**Birleşik ağaç denetimi (yalnız raporlanır).** L24'ün 0. denemesini `750028a` ağacında, `python_port_main_canonical/.venv` ile
yeniden hesapladım. Altı kestiricinin NEES, hata, yörünge çerçevesi hatası, kovaryans ve başarı değerlerinin 30'u da `L24.npz` ile bit
düzeyinde aynı çıktı. L24'ü 2. parça `python_port_est/.venv` ile hesaplamıştı; bu denetim yorumlayıcı değişikliğini de kapsar. Tek bir
deneme, öteki denemelerin ve hücrelerin aynı çıkacağını kanıtlamaz.

## Önceden yazılan sonuç

Hüküm `QUALIFIED_STM`. Ön-kayda göre:

1. SR-UKF tahmini için ayrı bir üretim iş paketi önerilir. Seçenekler: STM tahmini varsayılan olur, ya da bütün sigma noktaları
   ortak adımlı tek bir ODE'de yayılır. 1e-13 tolerans tek başına yetmedi (L24). Bu çalışma varsayılanı değiştirmez.
2. Mekanizma `SUPPORTED`: WP4.11 C6 ve WP4.12'deki SR-UKF iyimserliği tahmin integrasyonuna bağlanır.
3. "IEKS → SR-UKF, STM ile" sonraki bir çalışmanın adayıdır.

## Sınırlar

- Tek dönem, iki yörünge, tek istasyon ağı, altı durum, yalnız sentetik ölçüm. LRO verisi ve mühürlü günler okunmadı.
- Yalnız küçük öncül (20 m). STM tahmini, büyük öncülün gerektirdiği doğrusal olmayan yayılımı kaldırır. Hüküm büyük öncül için geçerli
  değildir; büyük öncülü WP4.12 kapsar.
- Model doğru, beyaz gürültü, süreç gürültüsü yok.
- Toleranslar m ve m/s birimindeki göreli ve mutlak değerlerdir. Başka bir durum ölçeklemesi sayıları değiştirebilir.
- Hücreler aynı rastgele sayıları kullanır; bağımsız kanıt değildirler.
- Koşu iki kez kesildi ve yorumlayıcı değişti (bkz. Koşu). Her hücre tek parçada hesaplandı.

## Dosyalar

- Sürücü: [`wp4_13_srukf_long_arc.py`](../scripts/wp4_13_srukf_long_arc.py); çekirdek:
  [`wp4_13_long_arc_core.py`](../scripts/wp4_13_long_arc_core.py); değerlendirme:
  [`wp4_13_long_arc_evaluation.py`](../scripts/wp4_13_long_arc_evaluation.py).
- Testler: `tests/test_wp4_13_long_arc_core.py` (L0, 20 test).
- Kayıt: [`wp4_13_srukf_long_arc_confirmation.json`](../results/wp4_13_srukf_long_arc_confirmation.json), `.npz`.
