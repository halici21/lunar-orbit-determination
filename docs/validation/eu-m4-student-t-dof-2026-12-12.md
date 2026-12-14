# EU M4: ağır kuyruklu ölçüm gürültüsünün serbestlik derecesi kestirimi — sonuçlar (2026-12-12)

Ön-kayıt: [`eu_m4_student_t_dof_predeclaration.json`](../../studies/phase17/configs/eu_m4_student_t_dof_predeclaration.json)
(taslak `0320f26`, sahip onayı `2483856`; onay hesaptan önce kaydedildi).
Betik: `studies/phase17/scripts/eu_m4_student_t_dof.py`. Değerler:
[`eu_m4_student_t_dof.json`](../../studies/phase17/results/eu_m4_student_t_dof.json)
(provenance: `6735b10`, çalışma ağacı koşunun başında ve sonunda temiz; 8 işçiyle 1613 s). Program:
[ADR 0001](../adr/0001-estimation-uncertainty-programme.md), paket M4. Yalnız sentetik Level-0 verisi; LRO verisi
okunmadı.

## Özet

Soru: Student-t gürültünün serbestlik derecesi ν, bitmiş bir UKF koşusunun ölçüm farklarından (innovation) dürüst
kestirilir mi? Dayanıklı güncellemenin sabit değeri ν = 5 yeterli mi?

Model: her ölçüm farkı bileşeni = Gauss tahmin hatası (varyans S_ii − R_ii) + s · σ · t_ν. σ istasyon sigmasıdır.
Olabilirlik bu iki terimin evrişimidir. Bir boyutlu integrali gamma karışım değişkeninin logaritmasında yamuk
kuralıyla hesapladım. Basit bir t uyumu tahmin hatasını da gürültü sayar ve ν'yü büyük verir (H1).

Yay 1 saat, 61 epok, 3 istasyon ve 183 güncellemedir. Süreç gürültüsü q = 1e-8 m²/s³, filtre CKF3 SR-UKF'dir. Konum
türünde 549, menzil hızı türünde 732 değer var. Her hücrede 200 deneme var; toplam 2000 deneme.

| Hücre | Gürültü |
|---|---|
| T3, T5, T8 | bileşen başına bağımsız t_ν, ölçek = istasyon sigması |
| G | Gauss |
| S | Gauss, değerlerin %2'si 20 σ kaydırılmış (yalnız rapor) |

| Kapı | Sonuç | Ölçülen | Sınır |
|---|---|---|---|
| G1 dürüst %95 aralık, 14 test | **PASS** | gerçek değer 184 – 195 kez aralıkta | ≥ 179 / 200 |
| G2 ağır kuyruk bulunur (T3, T5) | **PASS** | 196 – 200 | ≥ 190 / 200 |
| G2 yanlış bulgu (G) | **PASS** | 3 ve 4 | ≤ 10 / 200 |

**Hüküm: PASS.** Hüküm kestirim aracı içindir; dayanıklı filtre için değildir.

## G1 ayrıntısı (aralığın gerçeği içerdiği deneme sayısı, 200 üzerinden)

| Hücre | ν, konum | s, konum | ν, menzil hızı | s, menzil hızı |
|---|---|---|---|---|
| T3 | 189 | 185 | 191 | 193 |
| T5 | 187 | 184 | 195 | 190 |
| T8 | 190 | 189 | 190 | 194 |
| G | – | 186 | – | 189 |

T hücrelerinde 1200 uyumdan biri yakınsamadı (konum T8, deneme 97: ν üst sınırda). Kural gereği o deneme iki testte
ıska sayıldı. G hücresinde ν uyumların 97 / 200 (konum) ve 123 / 200 (menzil hızı) kadarında üst sınırda (1000)
kaldı. Bu uyumlarda s, ν = 1000 ile yakınsadı.

## Hipotezler

| Hipotez | Durum | Gerekçe |
|---|---|---|
| H1: basit t uyumu medyan ν'yü büyük verir | **SUPPORTED** | 6 hücrenin hepsinde; tablo aşağıda |
| H2: varsayılan yeterli: ν = 5 ile konum hatası tahminden en çok %5 büyük | **SUPPORTED** | oran 0.983 – 1.012 |
| H3: menzil hızı T3'te dayanıklı filtre iyimser kalır | **SUPPORTED** | ortalama NEES 11.56 (ν = 5) ve 11.05 (kestirim); üst sınır 6.84 |

## Kestirimler (medyan; %10 – %90)

| Hücre | ν, konum | ν, menzil hızı | basit t uyumu ν, konum / menzil hızı | s, konum | s, menzil hızı |
|---|---|---|---|---|---|
| T3 | 2.98 (2.52 – 3.79) | 3.01 (2.53 – 3.65) | 3.24 / 3.53 | 1.023 | 1.010 |
| T5 | 4.99 (3.84 – 7.28) | 5.10 (4.10 – 7.37) | 5.54 / 5.94 | 1.008 | 1.006 |
| T8 | 8.27 (5.81 – 17.8) | 8.51 (5.98 – 13.6) | 9.47 / 10.16 | 1.017 | 1.012 |
| G | 553 (18.8 – 1000) | 1000 (23.7 – 1000) | 913 / 1000 | 0.978 | 0.981 |
| S | 2.18 (1.76 – 2.76) | 2.14 (1.77 – 2.62) | 2.37 / 2.63 | 0.767 | 0.774 |

Ağır kuyruk bulguları (yalnız rapor): T8'de 150 ve 164, S'de 200 ve 200.

## Filtre sonuçları (son konum hatasının RMS değeri [m]; ortalama NEES, beklenen 6)

| Hücre | Gauss güncelleme | ν = 5 | kestirim |
|---|---|---|---|
| konum T3 | 1.348; 12.67 | 0.962; 7.61 | 0.977; 7.37 |
| konum T5 | 0.953; 7.56 | 0.920; 6.76 | 0.924; 6.68 |
| konum T8 | 0.881; 7.01 | 0.862; 6.68 | 0.860; 6.64 |
| konum G | 0.775; 6.14 | 0.799; 6.16 | 0.774; 6.30 |
| konum S | 2.349; 37.22 | 0.772; 5.67 | 0.809; 7.91 |
| menzil hızı T3 | 0.486; 16.49 | 0.386; 11.56 | 0.393; 11.05 |
| menzil hızı T5 | 0.343; 8.88 | 0.329; 7.76 | 0.329; 7.66 |
| menzil hızı T8 | 0.332; 8.36 | 0.324; 7.72 | 0.320; 7.71 |
| menzil hızı G | 0.283; 6.14 | 0.295; 6.05 | 0.283; 6.31 |
| menzil hızı S | 0.813; 56.09 | 0.376; 21.50 | 0.554; 31.17 |

Bulgular:

1. Dayanıklı güncelleme ağır kuyrukta Gauss güncellemeden iyidir. Sabit ν = 5 kestirilen ν kadar iyidir.
2. S hücresinde (seyrek büyük aykırı değer) kestirimi filtreye vermek sonucu kötüleştirir. Model t gürültüsü varsayar.
   Seyrek aykırı değeri küçük ν ve küçük s (0.77) ile açıklar. Küçük s istasyon sigmasını küçültür ve filtreyi iyimser
   yapar. Kestirimi o durumda filtreye verme.
3. Menzil hızında filtrenin tahmin varyansı R'nin 57 katıdır (medyan, 30. güncellemeden sonra; konumda 0.35 katı).
   Ağırlık formülü ölçüm farkını S ile karşılaştırır. Bu nedenle menzil hızı aykırı değerini neredeyse görmez ve filtre
   iyimser kalır (H3). ν'yü kestirmek bunu düzeltmez; düzeltme `filters.py` içindeki ağırlık formülündedir.

## Kullanım

1. UKF'yi dayanıklı güncellemeyle (ya da onsuz) koş. Uyarlamalı R ölçeği ve kapılama (gating) kapalı olsun.
2. Her güncellemenin nominal R matrisini kur ve `robust_ukf_components` çağır.
3. `fit_student_t_dof` çağır. `heavy_tails` False ise gürültü Gauss sayılabilir.
4. ν ve s'yi yalnız raporla. Varsayılan `robust_student_t_dof = 5.0` değişmez.

## Ön-kayıttan sapma

Yoktur. Kapıdan önceki duman koşusunda (tohum 7, hücre başına 10 deneme) G2 sınırları 200 deneme için yazıldığından
FAIL gösterdi; bu beklenen bir durumdur ve puanlamayı etkilemez. Aynı duman koşusunda kök bulmayla hesaplanan aralık
ile gerçek değerdeki olabilirlik oranı istatistiği 0 durumda ayrıştı. Test L0'da quadrature farkı 1.1e-12 ölçüldü
(ön-kayıttaki pilot değeri 2.5e-7 idi; fark, pilot kâhininin dar integral penceresinden geliyordu).

## Sınırlar

- Kuvvet modeli ve süreç gürültüsü doğrudur. Yanlış Q, S'yi değiştirir ve gürültü olarak okunur.
- Bir çağrıda tek ν ve tek s vardır; bileşenler bağımsız sayılır. Bir güncellemenin bütün bileşenlerine birlikte
  vuran aykırı değerler kapsanmaz.
- Seyrek büyük aykırı değer t modeline uymaz (S hücresi). Araç ağır kuyruğu bulur, ama s değeri istasyon sigması
  olarak kullanılamaz.
- Yay, istasyon geometrisi ve ölçüm aralığı tektir. Gerçek LRO ölçüm farklarında kullanım ayrı bir sahip kararıdır.

## Değişmeyenler

`filters.py`, `noise_mle.py`, korumalı dosyalar ve senaryo varsayılanları değişmedi. Sonuç görüldükten sonra hiçbir
ölçüt, eşik ya da tohum değişmedi.
