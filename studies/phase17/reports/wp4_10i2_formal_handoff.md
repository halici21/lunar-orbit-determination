# WP4.10-I2 — WP4.10-I yay devrinin onarımı

Tarih: 2026-12-12. Dal: `f4/formal-handoff-i`, [PR #161](https://github.com/halici21/lunar-orbit-determination/pull/161).
Ön-kayıt: [`wp4_10i2_formal_handoff_predeclaration.md`](../configs/wp4_10i2_formal_handoff_predeclaration.md)
(sahip onayı 2026-12-11: K1 = A, K2 = A, K3 = A). Önceki çalışma: [WP4.10-I](wp4_10i_formal_handoff.md).

## Özet

- Hüküm, hesaplandığı gibi: **`NOT_QUALIFIED`**. Ön-kayda göre hiçbir şey birleştirilmez; `main` değişmez.
- Tek başarısız kapı G3'tür (doğruluk). Saklı P9 yörüngesinde NEW, BASE'ten daha büyük konum hatası verdi.
  Geometrik ortalama oran 1.317, %95 üst sınır 1.376; sınır 1.05.
- G1 (aşırı güven) on iki senaryonun on ikisinde geçti. WP4.10-I'deki P3, P5 ve P6 düşüşleri onarıldı:
  en büyük NEES/6 P3'te 0.96, P5'te 0.99, P6'da 1.35.
- Diğer bütün geçerlilik kontrolleri ve kapılar (V1, V2, G2, G4, G5, G6, G7) geçti.
- Bugünkü üretim devri aynı koşuda on iki senaryonun on ikisinde G1 sınırını aştı (en büyük NEES/6: 10.8 – 1 393 000).

## Koşu

Aday `2eb863c`, taban `2a21e55`; iki ağaç da temizdi. Tohum tabanı 41010 (yeni). P6 ve P10'da 400, P7'de 100 deneme
ve 112 yay, diğer senaryolarda 200 deneme ve 12 yay. Kayıt:
[`wp4_10i2_formal_handoff_confirmation.json`](../results/wp4_10i2_formal_handoff_confirmation.json) ve aynı adlı `.npz`.

**Süreç kaydı:** Koşu 2026-12-12'de P6 BASE'in 80. parçasından sonra durdu. Neden, koşuyu başlatan Bash kabuğunun yeni
süreç açamamasıydı (`fork: Resource temporarily unavailable`, çıkış kodu 4). Python kodu hata vermedi ve o ana kadar
hiçbir kapı sonucu yazılmamıştı. Koşuyu aynı commit, aynı tohumlar ve aynı tasarımla PowerShell'den yeniden başlattım.
Sürücü diske yazılmış 178 parçayı yeniden kullandı. İşçi sayısını 10'dan 8'e indirdim; işçi sayısı sonucu değiştirmez.

## Geçerlilik kontrolleri

| Kontrol | Sonuç | Sınır |
|---|---|---|
| V1, 1. yay NEW ile BASE | on iki senaryoda bit bit aynı | bit bit aynı |
| V2, WP4.10-R çözücüsü / prototip ile fark | 0.0037 σ / 0 σ | 0.05 σ |
| V3, bugünkü kusur | on iki senaryoda görüldü | en az birinde |
| Reddedilen deneme (P1–P12) | 0 | ≤ %1 |

## Kapılar

| Senaryo | Deneme | G1 en büyük NEES/6 (≤ 1.5) | G2 ortalama (≥ 0.5) | G3 BASE oranı / üst sınır (≤ 1.05; P7 ≤ 1.5) | G3 HOT üst sınırı (≤ 1.05) | G4 (≤ 1e-4) | G5 (≥ 0.95) |
|---|---:|---:|---:|---:|---:|---:|---:|
| P1 `range_rate` | 200 | 0.97 | 0.88 | 0.781 / 0.858 | 0.024 | 3.9e-9 | 1.00 |
| P2 `position` | 200 | 0.89 | 0.85 | 0.324 / 0.367 | 0.085 | 3.0e-9 | 1.00 |
| P3 eliptik | 200 | 0.96 | 0.85 | 1.010 / 1.038 | 0.008 | 1.0e-10 | 1.00 |
| P4 `two_way_range` | 200 | 0.87 | 0.84 | 0.287 / 0.339 | 0.037 | 1.2e-6 | 1.00 |
| P5 `global_full` sapma | 200 | 0.99 | 0.88 | 0.558 / 0.632 | 0.012 | 7.9e-9 | 1.00 |
| P6 aykırı ölçüm | 400 | 1.35 | 1.04 | 0.117 / 0.139 | 0.013 | 6.3e-9 | 1.00 |
| P7 28 gün, BLS-LM | 100 | 1.00 | 0.74 | 1.213 / 1.272 | 0.023 | 3.3e-9 | 1.00 |
| P8 200 km (harcanmış) | 200 | 0.91 | 0.81 | 0.884 / 0.944 | 0.004 | 1.0e-8 | 1.00 |
| **P9 saklı yörünge** | 200 | 0.89 | 0.79 | **1.317 / 1.376 FAIL** | 0.019 | 6.4e-10 | 1.00 |
| P10 saklı + aykırı ölçüm | 400 | 1.01 | 0.80 | 0.925 / 1.009 | 0.014 | 2.9e-8 | 1.00 |
| P11 `position` + aykırı ölçüm | 200 | 1.40 | 0.96 | 0.130 / 0.152 | 0.046 | 5.1e-7 | 1.00 |
| P12 eliptik + aykırı ölçüm | 200 | 1.32 | 0.91 | 0.825 / 0.959 | 0.008 | 3.4e-9 | 1.00 |

Önsel denetimi önseli P6'da 19, P10'da 41, P11'de 15, P12'de 13 kez düşürdü. Aykırı ölçüm olmayan senaryolarda hiç düşürmedi.

**G6 PASS:** değişmeyen modların 14 karşılaştırması bit bit aynıdır.

**G7 PASS** (`633e20d`, yerel, `-n 8`): `commit` 1777 test, `pr` 1137 test, `nightly` 3906 test; hata 0. Değişen test
beklentileri [`wp4_10i2_formal_handoff_tests.json`](../results/wp4_10i2_formal_handoff_tests.json) içindedir.

## Tanı senaryoları (kapı dışı)

| Senaryo | Deneme | Reddedilen | G1 en büyük NEES/6 | Not |
|---|---:|---:|---:|---|
| D1 `two_way_range` + aykırı ölçüm | 192 | 8 (iki ağaçta da) | 2.02 | Ön-kayıt G1 düşüşünü bekliyordu |
| D2 sapma + aykırı ölçüm | 199 | 1 (yalnız NEW) | hesaplanamadı | NEW'de 2 deneme başarısız |

D2'deki iki başarısız deneme `ArcHandoffError('arc 1: the refit of the first arc did not converge (MaxIter)')` verdi.
Kod tasarıma uygun olarak kapalı durdu. Sürücü başarısız denemeyi NaN ile yazar; bu yüzden D2 özetinde değerler NaN'dir.
K3 = A bu iki birleşimi "yeterliliği gösterilmedi" diye işaretler; bu sonuç o işareti destekler.

## Keşifsel tanı (hükümden sonra, hükmü değiştirmez)

Doğrulama tohumlarının `.npz` dizilerinden hesapladım. Yeni koşu yapmadım.

1. P9'da NEW, 200 denemenin 156'sında (%78) BASE'ten daha büyük RMS konum hatası verdi.
2. Yay başına ortanca konum hatası (m):

   | Yay | 2 | 4 | 6 | 8 | 10 | 12 |
   |---|---:|---:|---:|---:|---:|---:|
   | NEW | 0.93 | 0.56 | 0.28 | 0.22 | 0.28 | 0.29 |
   | BASE | 0.90 | 0.43 | 0.21 | 0.14 | 0.12 | 0.09 |

   NEW'in hatası 6. yaydan sonra yaklaşık 0.25 m'de durur. BASE'in hatası düşmeyi sürdürür.
3. BASE'in kovaryansı aynı yaylarda aşırı güvenlidir (NEES/6 12. yayda 13.6). NEW'inki tutarlıdır (0.76).
4. Aynı biçim P7'de (oran 1.21) ve P10'un son yaylarında da vardır (NEW 0.28–0.31 m, BASE 0.10–0.17 m).
   P7 için ön-kayıt bu kaybı öngördü ve sınırı 1.5 yaptı (karar I3). P9 için böyle bir sınır yoktur.
5. **Açıklama adayı:** M2 devri her yay geçişinde sabit süreç gürültüsü ekler (0.1 m, 1e-5 m/s, 1σ).
   Bu gürültü, yaylar boyunca biriken bilginin üst sınırını koyar. Aşağıdaki tanı bu adayı sınar.

## Süreç gürültüsü tanısı (2026-12-12, hükümden sonra, hükmü değiştirmez)

Sahip 2026-12-12 tarihinde süreç gürültüsü adayının sınanmasını istedi. Betik:
`studies/phase17/scripts/wp4_10i2_q_diagnosis.py`. Kayıt:
[`wp4_10i2_q_diagnosis.json`](../results/wp4_10i2_q_diagnosis.json). Tahminleri koşudan önce `4a25e7a` commit'inde
yazdım. Onarılmış devri aynı (artık harcanmış) doğrulama denemelerinde beş süreç gürültüsü ile koştum. Bugünkü devrin
değerleri doğrulama kaydından gelir.

**Geçerlilik:** `Q_DEFAULT` doğrulama koşusundaki NEW hatalarını dört senaryoda bit bit yeniden üretti.

| Senaryo | Q (konum σ, hız σ) | G3 oranı / üst sınır | En büyük NEES/6 | 12. yay ortanca hata (m) |
|---|---|---:|---:|---:|
| P9 saklı | bugünkü devir | 1 | 13.6 | 0.095 |
| P9 saklı | 0.1 m, 1e-5 m/s (üretim) | 1.317 / 1.376 | 0.89 | 0.294 |
| P9 saklı | 0.1 m, 0 | 1.319 / 1.378 | 0.90 | 0.296 |
| P9 saklı | 0.1 m, 1e-6 m/s | 1.319 / 1.378 | 0.90 | 0.296 |
| P9 saklı | 0.01 m, 1e-6 m/s | 0.962 / 0.987 | 0.95 | 0.102 |
| P9 saklı | 0, 0 | 0.952 / 0.978 | **1.65** | 0.091 |
| P10 saklı + aykırı | 0.01 m, 1e-6 m/s | 0.701 / 0.768 | 0.95 | 0.102 |
| P10 saklı + aykırı | 0, 0 | 0.703 / 0.770 | **1.63** | 0.089 |
| P3 eliptik | 0.01 m, 1e-6 m/s | 0.961 / 0.974 | 0.93 | 0.090 |
| P3 eliptik | 0, 0 | 0.969 / 0.981 | **397.8** | 0.305 |
| P1 `range_rate` | 0.01 m, 1e-6 m/s | 0.684 / 0.747 | 0.88 | 1.059 |
| P1 `range_rate` | 0, 0 | 0.653 / 0.712 | 1.38 | 0.729 |

Bütün varyantlarda başarısız deneme 0'dır; G5 her yerde 1.00'dır.

1. Ön-kayıtlı "neden" tahmini tuttu: `Q_ZERO` P9'da üst sınırı 0.978'e, 12. yay hatasını 0.091 m'ye indirdi.
2. Kaybın nedeni süreç gürültüsünün **konum** terimidir (0.1 m). Hız terimini 1e-5'ten 0'a indirmek sonucu değiştirmedi.
3. Süreç gürültüsünü tümüyle kaldırmak G1'i bozar: P9 1.65, P10 1.63, P3 397.8. Bu, WP4.10-R'deki M1 bulgusuyla uyumludur.
4. 0.01 m ve 1e-6 m/s, sınanan dört senaryoda G1 ve G3'ü birlikte geçti (en büyük NEES/6 0.95, en büyük üst sınır 0.987).
5. Bu değer harcanmış tohumlarla ve sonuçlara bakarak seçildi. Aykırı ölçümlü P6, P11, P12 ve 112 yaylık P7 sınanmadı.
   Bu senaryolarda G1 payı zaten dardır (1.35–1.40). Bir nitelik iddiası yeni bir ön-kayıt, yeni tohumlar ve yeni bir
   saklı yörünge gerektirir.

### İkinci bölüm: kalan sekiz senaryo

Sahip ikinci bölümü 2026-12-12 tarihinde istedi. Tahminleri koşudan önce `7db0602` commit'inde yazdım. Kayıt:
[`wp4_10i2_q_diagnosis_part2.json`](../results/wp4_10i2_q_diagnosis_part2.json). `Q_DEFAULT` sekiz senaryoda doğrulama
koşusunu bit bit yeniden üretti. Başarısız deneme 0'dır; G5 her yerde 1.00'dır.

| Senaryo | En büyük NEES/6: 0.1 m / 1e-5 (üretim) | 0.03 m / 1e-6 | 0.01 m / 1e-6 | G3 üst sınırı: üretim | 0.03 m | 0.01 m |
|---|---:|---:|---:|---:|---:|---:|
| P2 `position` | 0.89 | 0.97 | 1.01 | 0.367 | 0.362 | 0.358 |
| P4 `two_way_range` | 0.87 | 0.97 | 1.02 | 0.339 | 0.335 | 0.333 |
| P5 sapma | 0.99 | 0.95 | 0.91 | 0.632 | 0.599 | 0.555 |
| P6 aykırı ölçüm | 1.35 | 1.08 | 1.10 | 0.139 | 0.126 | 0.118 |
| P7 28 gün (sınır 1.5) | 1.00 | 0.96 | 0.92 | 1.272 | 1.083 | 0.979 |
| P8 200 km | 0.91 | 0.96 | 0.94 | 0.944 | 0.894 | 0.876 |
| **P11 `position` + aykırı** | 1.40 | **1.56** | **1.61** | 0.152 | 0.149 | 0.148 |
| P12 eliptik + aykırı | 1.32 | 1.01 | 0.96 | 0.959 | 0.963 | 0.962 |

1. Ön-kayıtlı "aday desteklenir" tahmini tutmadı: 0.01 m / 1e-6 m/s, P11'de G1'i aştı (1.61). Yedek 0.03 m da aştı (1.56).
2. P11'de aşım 2. yaydadır, yani ilk devirde. Üç sınanan değerin üçünde de en kötü yay 2. yaydır.
3. Aşım birkaç denemeden gelir. 0.01 m'de 2. yayın en büyük NEES/6 değerleri 57.6, 28.5 ve 19.2'dir; ortanca 0.97'dir.
   En kötü deneme çıkınca ortalama 1.33 olur. Yedi denemede bir yay 5'i aşar.
4. Üretimdeki 0.1 m bu kuyruğu 1.40'ın altına örter. Bu, 1e-14 özdeğer tabanının WP4.10'da yaptığına benzer bir örtmedir.
5. Sonuç: tek bir sabit Q değeri bu tohumlarda on iki senaryonun hepsinde G1 ve G3'ü birlikte geçmedi. P9'un doğruluk kaybı
   ve P11'in ilk devir kuyruğu ayrı iki sorundur. P11 kuyruğunun nedenini aşağıdaki üçüncü bölüm tanılar.

### Üçüncü bölüm: P11'in 2. yay kuyruğu

Sahip bu tanıyı 2026-12-12 tarihinde istedi. Betik:
[`wp4_10i2_p11_tail_diagnosis.py`](../scripts/wp4_10i2_p11_tail_diagnosis.py). Tahminleri koşudan önce `9727bb5`
commit'inde yazdım. Kayıt: [`wp4_10i2_p11_tail_diagnosis.json`](../results/wp4_10i2_p11_tail_diagnosis.json).

Betik P11'in ilk üç yayını aynı 200 harcanmış denemeyle ve 0.01 m / 1e-6 m/s ile yeniden koşar. Devrin içini kaydeder:
1. yayın yeniden çözümünü, 2. ve 3. yayın önselini, hangi eklenmiş aykırı ölçümün tutulduğunu, hangi iyi bileşenin
atıldığını ve önselin düşürülüp düşürülmediğini. İki karşı-olgusal koşu, eklenmiş aykırı ölçümleri yalnız 1. yaydan
(`CLEAN_ARC1`) ya da yalnız 2. yaydan (`CLEAN_ARC2`) çıkarır.

Süreç kaydı: tek denemeli ön sınamada bir sayım hatası buldum. Aykırı ölçüm sayısı on iki yayın hepsini kapsıyordu.
Tam koşudan önce tek satırlık düzeltmeyi yaptım (`arcs, hits = arcs[:ARCS], hits[:ARCS]`). Kayıttaki `git_dirty: true`
bu düzeltmeden gelir. Düzeltme tahminleri ve NEES hesabını değiştirmez.

Geçerlilik: `AS_RUN`, ikinci bölümün ilk üç yay NEES değerlerini 200 denemede bit bit yeniden üretti.

| Ölçü (200 deneme) | `AS_RUN` | `CLEAN_ARC1` | `CLEAN_ARC2` |
|---|---:|---:|---:|
| 2. yay ortalama NEES/6 | 1.611 | **1.019** | 1.331 |
| 2. yayda NEES/6 > 5 olan deneme | 5 | 1 | 4 |
| 1. yay kestirici NEES/6 ortalaması (G1 dışı) | 7.106 | 0.963 | 7.106 |
| 1. yay yeniden çözümü NEES/6 > 5 olan deneme | 16 | 0 | 16 |
| 1. yayda aykırı ölçüm tutan deneme | 17 | 0 | 17 |
| 1. yayda iyi bileşen atan deneme | 34 | 13 | 34 |
| 2. yayda önselini düşüren deneme | 12 | 0 | 12 |

Kuyruktaki beş deneme (`AS_RUN`, 2. yay NEES/6 > 5):

| Deneme | 1. yay yeniden çözüm NEES/6 | 2. yay önsel NEES/6 | 1. yay: tutulan aykırı / atılan iyi | 2. yay NEES/6: `AS_RUN` → `CLEAN_ARC1` |
|---:|---:|---:|---|---:|
| 1 | 61.9 | 61.6 (önsel düşürüldü) | 1 / 2 | 57.6 → 1.67 |
| 81 | 7.9 | 19.5 | 0 / 4 | 19.2 → 0.26 |
| 136 | 7.7 | 7.6 | 1 / 0 | 6.8 → 1.30 |
| 199 | 30.0 | 29.8 | 1 / 1 | 28.5 → 1.49 |
| 79 | 1.6 | 1.6 | 0 / 0 (1. yayda aykırı yok) | 5.10 → 5.10 |

1. Kuyruk, önselsiz 1. yayın sağlam (robust) çözümünde başlar. Beş denemenin dördünde (1, 81, 136, 199) bu çözüm bir
   aykırı ölçümü tutar ya da iyi bileşenleri atar. Çözüm yanlış bir duruma çok küçük bir kovaryansla oturur. Devir bu
   hatayı 2. yayın önseline taşır (önsel NEES/6 7.6–61.6).
2. 1. yaydaki aykırı ölçümler çıkınca 2. yay ortalaması 1.019 olur. Bu dört denemenin hepsi 1.7'nin altına iner.
   1. yay kestirici ortalaması da 7.106'dan 0.963'e iner. P11'de 1. yayın yüksek NEES değerinin hepsi aykırı ölçümden gelir.
3. Deneme 1'de önsel denetimi yanlış önseli doğru olarak düşürdü. Ama 2. yay tek başına çözülünce kendi maskesinde de
   bir aykırı ölçüm tuttu ve iki iyi bileşen attı. `CLEAN_ARC2` bu denemeyi 57.6'dan 1.32'ye indirir. Bu, deneme 1'in her
   Q değerinde aynı 57.6'yı vermesini açıklar: önseli düşürülen yayın çözümü Q'ya bağlı değildir.
4. Diğer üç denemede önsel denetimi yanlış önseli düşürmedi. Kısa bir `position` yayı, önselin zayıf yönlerindeki
   hatayı çürütecek kadar bilgi taşımaz.
5. Deneme 79 bu açıklamaya uymaz: 1. yayı temiz, önseli tutarlıdır (1.6), 2. yayda bütün aykırı ölçümler atılmıştır.
   NEES/6 5.10 eşiğin hemen üstündedir. Nedeni BİLİNMİYOR.

Tahminlerle karşılaştırma:
- H1 (1. yay) dört denemede doğrulandı. `CLEAN_ARC1` ortalamayı 1.2'nin altına indirdi (1.019), ama tahmindeki "5'in
  üstünde deneme kalmaz" koşulu deneme 79 yüzünden tutmadı.
- H2 (2. yayın kendi maskesi) reddedildi: `CLEAN_ARC2` kuyruğu kaldırmaz (5 yerine 4 deneme).
- H3 (önsel düşürüldü) deneme 1 için doğrulandı. H3'ün gerçek kusuru, önselsiz 2. yayın maske hatasıdır; bu, H1 ile
  aynı mekanizmadır.

Sonuç: P11'in kuyruğu süreç gürültüsünden gelmez. Kaynak, önselsiz kısa bir yayın aykırı ölçüm maskesidir: maske bazen
aykırı ölçümü tutar ya da iyi bileşen atar, ve kovaryans bunu göstermez. Üretimdeki 0.1 m bu hatayı örter. Aynı 1. yay
deseni P6'da (1. yay ortalama 7.40), P10 ve P12'de (3.94) de vardır; bu senaryolarda mekanizmayı sınamadım.

## Yorum

- Onarım, WP4.10-I'nin hedeflediği kusuru kapattı: yeni tohumlarda ve saklı yörüngede G1 her yerde geçti.
- Kalan sorun bir doğruluk ödünleşimidir. NEW tutarlı kovaryans verir, ama aykırı ölçüm olmayan uzun zincirlerde
  BASE'ten daha az doğru olabilir. BASE'in bu üstünlüğü, kovaryansı aşırı güvenli iken gelir.
- G3 "NEW, BASE'ten kötü olmaz" der. P9 bunu gizli bir yörüngede çürüttü. Sınırı geriye dönük değiştirmiyorum.

## Sonraki adım için seçenekler (sahip kararı)

1. Süreç gürültüsü adayını sınayan bir tanı (harcanmış tohumlarla), sonra yeni ön-kayıt ve yeni tohumlar.
   Tanı yapıldı (yukarıda). Küçük Q, P9'u onarır ama P11'in ilk devir kuyruğunu açığa çıkarır. Üçüncü bölüm bu kuyruğu
   önselsiz yayın aykırı ölçüm maskesine bağladı. Bir sonraki onarım o maskeyi hedeflemelidir; Q'yu değil.
2. G3'ü yeniden tanımlamak (örneğin tutarlı bir kovaryansla gelen doğruluk kaybına açık bir sınır). Bu bir gereksinim
   kararıdır ve yalnız sahip verir; bu raporun hükmünü değiştirmez.
3. `main` dalındaki toplu `formal` ve `sqrt_formal` modlarının durumu: bugünkü devir on iki senaryonun on ikisinde
   aşırı güvenlidir. Ön-kayda göre rapor modların geri çekilmesi konusunda bir öneri verir: bu modlar belgede
   "kovaryansı aşırı güvenli" diye işaretlenmeli, ya da bir onarım nitelikli olana kadar kullanıcıya uyarı yazmalıdır.

## Sınırlar

- Onarımı başarısız bir doğrulamadan sonra ve harcanmış tohumlarla tasarladım. Hükmü yeni tohumlar ve saklı P9 ile P10 korudu.
- Çok büyük bir aykırı ölçüm (örneğin 50 km) doğrusallaştırmayı bozar. Kod o zaman bütün bileşenleri tutar ve uyarı yazar.
- D1 ve D2 nitelikli değildir.
- Gerçek ve kestirimci aynı kuvvet modelini kullanır. Önsel denetimi bir kuvvet modeli sınaması değildir.
- Yalnız sentetik veri vardır. LRO verisi ve mühürlü günler okunmadı.
- Değişiklik kaydı: A1 (maske aramasının başlangıcı, `position` için aykırı ölçüm ayıklaması, prototip eşliği), sonuçtan
  önce [`amendment-log.md`](../../../docs/assurance/amendment-log.md) içine yazıldı.
