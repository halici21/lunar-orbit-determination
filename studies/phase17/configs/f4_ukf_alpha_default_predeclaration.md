# SR-UKF varsayılan α = 0.35 — ön-kayıt (sahip onaylı 2026-12-10)

Makine okunur kayıt: [`f4_ukf_alpha_default_predeclaration.json`](f4_ukf_alpha_default_predeclaration.json).
Konu: `origin/main` `d4a5e6f`. Onay hesaptan önce kaydedildi.

**Soru:** SR-UKF, α = 0.35 ile yeni denemelerde ki-kare tutarlı mı ve şimdiki varsayılan α = 1e-3'ten
daha az mı aşırı güvenli? Kütüphane varsayılanı yalnız iki yanıt da "evet" ise değişir.

Kaynak: [F4 faz kapısı](../../../docs/validation/f4-phase-gate-2026-12-06.md) G3b bulgusu. Sahip 2026-12-10'da
seçenek A'yı seçti. F4 hükmü (G6 nedeniyle PARTIAL) bu çalışmaya bağlı değildir.

## Tasarım

- Problem: F4 G3 probleminin aynısı (1 saatlik yay, 3 istasyon, P0 = diag(200 m, 0.2 m/s)², Q = 0).
- Değişen tek ayar: α (0.35 ve 1e-3). İki ayar aynı 500 gürültü ve başlangıç hatasını kullanır.
- Tohum: yeni taban 20261211. Görülmüş tabanlar (7, 20261102, 20261206, 20261209, 20261210) kullanılmaz.
- Veri: yalnız sentetik Level-0. LRO verisi okunmaz.

| Kapı | Ne hesaplanır | Eşik |
|---|---|---|
| G1 sağlamlık | α = 0.35 ile 500 koşu | 0 istisna, 0 sonlu olmayan sonuç, tüm güncellemeler kabul |
| G2 tutarlılık | α = 0.35 ANEES ve ANIS | ikisi de istatistik başına iki taraflı %99 χ² aralığında (ANEES [5.6085, 6.4066]) |
| G3 iyileşme | eşli fark NEES(1e-3) − NEES(0.35) | z > 2.326 (tek taraflı %99) |

**Hüküm:** G1, G2 ve G3 geçerse PASS, aksi halde FAIL.
Yalnız raporlanır: α = 1e-3 istatistikleri, BLS-LM ANEES, %95 aralıkları, konum hatası, geri dönüş uyarıları, süre.

## Geçme olasılığı

Önceki iki tohumun (200 deneme) birleşik α = 0.35 ortalaması 6.352, standart sapması 3.857'dir.
G2'nin ANEES koşulunu geçme olasılığı gerçek ortalamaya bağlıdır (normal yaklaşıklık):

| Gerçek ANEES | 6.0 | 6.1 | 6.2 | 6.352 |
|---|---|---|---|---|
| Geçme olasılığı | 0.98 | 0.96 | 0.88 | 0.62 |

G2 FAIL gerçekçi bir sonuçtur. Daha az deneme kapıyı kolaylaştırır ama daha az şey söyler; bu nedenle
deneme sayısı düşürülmedi.

## Sonuçtan sonra

- **PASS:** `UnscentedTransformConfig.alpha` 1e-3 → 0.35. Uygulama kapıları: tek varsayılan testi (I1),
  hedefli testler (I2), kernel'lı tam regresyon (I3). Bir beklenen değer, tolerans ya da altın kayıt değişecekse iş durur
  ve sahibe sorulur.
- **FAIL:** Varsayılan 1e-3 kalır, üretim kodu değişmez. Sonuç hesaplandığı gibi raporlanır; α taraması (seçenek C)
  ayrı bir ön-kayıt olarak önerilir.
- **Re-freeze:** `filters.py` korumalı dosyadır (REQ-SW-007). Şimdiki kimliği `cb70043b…`. Değişiklik eklemeli re-freeze
  ister; sahip bu yetkiyi yalnız bu değişiklik ve yalnız PASS hükmü için verdi (2026-12-10). PR #147 aynı dosyayı yeniden dondurur; ikinci gelen PR
  birleşik kimlik üretmek zorundadır.

## Sınırlar

- Tek problem. Sonuç daha uzun yaylara, daha büyük başlangıç hatasına ya da dinamik model hatasına genellenmez.
- α = 1e-3'teki aşırı güvenin kök nedeni burada sınanmaz (BİLİNMİYOR).

Sonuç görüldükten sonra yapılan her ölçüt değişikliği `docs/assurance/amendment-log.md`'ye yazılır ve o kapı
keşifsel sayılır.
