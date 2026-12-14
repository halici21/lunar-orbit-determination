# WP4.10 — yaylar arası kovaryans devri (`formal`, `sqrt_formal`)

Tarih: 2026-12-10. Dal: `f4/formal-handoff-predeclaration`, taban `origin/main` `b5b6edb`.
Ön-kayıt: [`wp4_10_formal_handoff_predeclaration.md`](../configs/wp4_10_formal_handoff_predeclaration.md)
(taslak `847ccac`, sahip onayı `8819c5b`: D1 = A, D2 = A, D3 = A).

## Özet

- Hüküm, hesaplandığı gibi: **`INVALID_SETUP`**. S1'de V0 kontrolü FAIL verdi: 1.160, üst sınır 1.155.
- Ön-kayıt kuralı gereği hiçbir aday için hüküm yoktur. Üretim kodu değişmez.
- V0 geçseydi de hiçbir aday seçilmezdi. Her aday en az bir senaryoda G1'de FAIL verdi.
- Kusur yeniden üretildi. Bugünkü devirde (A) yay başına NEES/6 en çok 23.2 (S1) ve 4497 (S2) oldu.
- C3 ve C4, S1'de bütün kapıları geçti. S2'de ilk devirde (2. yay) FAIL verdiler.
- Keşifsel bulgu: C3 ve C4'ün S2 hatası, yeniden doğrusallaştırmanın döngüye girmesiyle birlikte görülür.

## Koşu

100 deneme, senaryo başına 12 yay, 7 varyant, SRIF, taban tohum 41002. Koşu temiz ağaçta `8819c5b` ile yapıldı ve
48 dakika sürdü. Kayıt: [`wp4_10_formal_handoff_confirmation.json`](../results/wp4_10_formal_handoff_confirmation.json)
ve aynı adlı `.npz`. NEES ortalamaları ve G3 oranları `.npz` dizilerinden ayrı bir hesapla doğrulandı.

## Geçerlilik kontrolleri

| Kontrol | S1 `range_rate` | S2 `position` | Sınır |
|---|---:|---:|---:|
| V0, 1. yay NEES/6 | **1.160 FAIL** | 0.923 PASS | 0.858 – 1.155 |
| V1, üretim döngüsüyle bit eşitliği | PASS | PASS | eşit |
| V2, `sqrt_formal` önsel maliyet farkı | 1.2e-4 PASS | 1.9e-7 PASS | 1e-2 |
| V3, kusur görüldü | evet | evet | |

## Kapılar (hüküm değildir, yalnız kayıt)

G1 sütunu 2–12. yayların en büyük NEES/6 değeridir (sınır 1.5). G3 sütunu %95 üst sınırların büyüğüdür (sınır 1.05).

| Varyant | S1 G1 | S1 G3 | S2 G1 | S2 G3 | FAIL olan kapılar |
|---|---:|---:|---:|---:|---|
| B taban yok | 1.96e6 | 25.7 | 14849 | 1.34 | S1 G1, G3; S2 G1, G3 |
| C1 B + Qsmall | 25.1 | 1.64 | 24.0 | 0.78 | S1 G1, G3; S2 G1 |
| C2 B + Qmedium | 4.15 | 1.22 | 1.54 | 0.51 | S1 G1, G3; S2 G1 |
| C3 yörünge çerçevesi | 1.13 | 0.60 | **6.89** | 0.43 | S2 G1 |
| C4 C3 + Qsmall | 0.96 | 0.75 | **2.06** | 0.41 | S2 G1 |

G2, G4 ve G5 bütün varyantlarda PASS oldu. En büyük G4 değeri 2.1e-5'tir (sınır 1e-4).
A'nın G1 değeri 23.2 ve 4497'dir. Aday değildir.

G5 bir zayıflığı gizler. C3 ve C4'te yakınsama oranı S2'de 0.9775'tir. Yakınsamayan 27 çözümün hepsi 2. yaydadır.
Bu yayda yakınsamama oranı %27'dir. Kapı bütün yayların ortalamasını aldığı için PASS verdi.

Medyan RMS konum hatası:

| | A | C2 | C3 | C4 | H |
|---|---:|---:|---:|---:|---:|
| S1 (m) | 3.72 | 4.74 | 2.30 | 2.96 | 124 |
| S2 (m) | 268 | 126 | 101 | 100 | 1308 |

BLS-LM ile SRIF farkı (tanı, 20 deneme): medyan C3'te 0.012 σ (S1) ve 0.0006 σ (S2). En büyük fark A'da 13.9 σ, C3'te
1.3 σ'dır (ikisi S1). BLS-LM yakınsama oranı S1'de 0.925'tir.

## Keşifsel tanı (hükümden sonra, hükmü değiştirmez)

Betik: `studies/phase17/scripts/wp4_10_exploratory.py`.
Kayıt: [`wp4_10_formal_handoff_exploratory.json`](../results/wp4_10_formal_handoff_exploratory.json).

1. **V0 FAIL yalnız şans değildir.** 1000 yeni tohumda 1. yay NEES/6 ortalaması S1'de 1.058 ± 0.022 oldu (χ² p = 0.002).
   S2'de 0.976 ± 0.018 oldu (p = 0.19). S1 sonsalı devir olmadan da NEES'te yaklaşık %6 aşırı güvenlidir.
   1.160 değeri bu ortalamanın yaklaşık 1.4 standart hata (100 deneme için 0.071) üstündedir. Nedeni BİLİNMİYOR.
   Doğrusal olmama olası bir nedendir; sınanmadı.
2. **Yeniden doğrusallaştırma döngüye girer.** İzlenen 10 denemenin 8'i 60 geçişte de durmadı. Adım 0.3–5.3 σ
   düzeyinde kaldı. Çözüm bu 8 denemede iki nokta arasında gidip geldi. Geçiş sınırını artırmak bu hatayı gidermez.
3. **Yarım adım yetmez.** Her geçişte adımın yarısı alınınca 60 geçiş içinde duran deneme oranı C3'te %82, C4'te %84 oldu.
   2. yay NEES/6 ortalaması bütün denemelerde C3 için 4.52, C4 için 1.79 kaldı (sınır 1.5).
4. 2. yayda duran 73 denemede C3'ün en büyük yay ortalaması 1.03'tür. Bu değer bir kanıt değildir: zor denemeler seçimle
   dışarıda kalır.

## Yorum

- Yörünge çerçevesi önseli S1'de kusuru giderdi ve konum hatasını A'ya göre yaklaşık yarıya indirdi.
- S2'de ilk devrin sayısal çözümü güvenilir değildir. Kaybın nedeninin yalnız çözücü mü, yoksa önselin biçimi mi olduğu
  BİLİNMİYOR. Duran bir çözücü ile ayrıca sınanması gerekir.
- `formal` ve `sqrt_formal` sonsal σ değerleri bugün aşırı güvenlidir. Bu sentetik yaylarda onları belirsizlik
  beyanı olarak kullanmayın.

## Olası sonraki adım (sahip kararı)

Yeni bir ön-kayıt gerekir. Bu tohumlar (41001, 41002, 41004) artık yalnız geliştirme içindir. Önerilen değişiklikler:

1. C3 ve C4 önselini tek bir çözücünün içine koyun. Çözücü gerçek MAP maliyetini adım denetimiyle azaltsın.
2. V0'ı eşdeğerlik sınırı olarak yazın (örneğin 1. yay NEES/6 ≤ 1.15, 1000 deneme). Katı χ² aralığı, deneme sayısı
   arttıkça küçük sapmalarda da FAIL verir.
3. G5'i yay başına uygulayın.

## Sınırlar

Ön-kayıttaki sınırlar geçerlidir: aynı dinamik, sentetik veri, altı durum, tek yörünge ve tek dönem.
