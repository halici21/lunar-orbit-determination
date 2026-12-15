# Windows kurulum ve kullanım

## İlk kurulum

Python kurmadan kullanmak için [GitHub Releases](https://github.com/halici21/lunar-orbit-determination/releases) sayfasından
`v0.1.0-alpha.6` taşınabilir ZIP'ini indirin, tamamını yazılabilir bir klasöre çıkarın ve `LunarOD.cmd`
dosyasını açın. Bu kılavuzdaki sayfalar o pakette de vardır. Kaynak koddan kurmak için:

1. Python.org üzerinden **64 bit Python 3.13** kurun. Python Launcher seçeneğini açık bırakın.
2. Repoyu klonlayın veya GitHub'da **Code → Download ZIP** ile `main` dalını indirip bir klasöre çıkarın.
3. Klasördeki setup_windows.cmd dosyasına çift tıklayın.
4. Kurulum tamamlanınca launch_lunar_od.cmd dosyasına çift tıklayın.

Kurulum bu klasörün içinde .venv oluşturur ve sabitlenmiş bağımlılıkları yükler.
`src/lunar_od` paketini düzenlenebilir kurulumla yükler. Güncel kaynakları
aldıktan sonra mevcut ortamda da `setup_windows.cmd` komutunu yeniden çalıştırın.
İnternet bağlantısı gerekir. Bilgisayarınızdaki genel Python paketlerini değiştirmez.
Mevcut .venv kullanılamıyorsa onu otomatik silmez; hata mesajındaki yönlendirmeyi izleyin.
Kurulum dosyası her çalıştırıldığında bağımlılık profilini yeniden uygular.

Bu paket Python gerektiren bir kaynak dağıtımıdır. Python içeren bağımsız bir EXE
kurulum paketi değildir. Başlatıcı yeni klonda veya ZIP'ten çıkarılmış klasörde
çalışır; geliştiricinin bilgisayarına ait mutlak yollar içermez.

## Uygulamayı kullanma

- **Senaryo:** ayarları düzenleyin. Sağdaki **Önizleme** kestiriciyi, ölçümü, epoku, kuvvet modelini ve yay planını gösterir. Yeni koşu ayrı bir kimlik alır.
- **Koşu:** aşamaları ve biten yayları izleyin; işlem günlüğü alttaki çekmecededir. Hesaplama ayrı süreçte çalışır.
- **Çözüm:** güven özeti, grafikler ve kayıtlar. **Genel görünüm** sekmesi yörüngeyi, Dünya istasyonlarını ve kayıtlı ölçüm Gantt’ını birlikte gösterir.
- **Çözüm → Hata ve kovaryans** altında **Gösterge** ile konum hatası, hız hatası veya normalize NIS’i seçin. Grafik, kayıt tablosu ve yörünge aynı epok seçimini izler.
- **Arşiv:** önceki sonuç klasörünüzü seçin. Dosyalar yerinde okunur; taşınmaz.
- **Karşılaştır** için arşivde Ctrl ile iki koşu seçin veya Çözüm sayfasında **Bu epoku karşılaştır…** düğmesini kullanın. Karşılaştırma seçili zaman aralığını açar ve epok, yay, istasyon tam eşleştiğinde farkı gösterir. Raporu dışa aktarabilir ve yeniden açabilirsiniz.
- **İstasyonlar / Görünürlük:** istasyon kataloğu; ayrı görünürlük hesabı (**Temas planı**) ve Ay yüzeyindeki izdüşüm (**Ay yüzey izi**).

[Bütün sayfaların güncel ekran görüntüleri](images/README.md)

Kaynak kopyasında **Örnek → Kayıtlı sentetik eğitimi aç** ile SPICE olmadan hazır koşuyu inceleyin. İsteğe bağlı 3B görünüm için aynı ortamda `.\.venv\Scripts\python.exe -m pip install vispy==0.17.0` komutunu çalıştırın ve **Yörünge → 3B · VisPy** seçin. OpenGL açılamadığında Qt yörünge görünümü açılır. [Masaüstü eğitimi](tutorials/desktop.md#explore-a-stored-run)

İlk kurulumda sonuç klasörü bulunmayabilir; arşiv boş görünür.
Geliştiricinin sekiz deneme koşusu pakete dahil değildir.
Seçilen arşiv klasörü normal kapanıştan sonra hatırlanır.

**İstasyonlar** sayfasında ad veya ağ koduyla (DSN, ESA…) arayın. **Ctrl+F**
arama alanına geçer ve sorguyu seçer; alanın temizleme düğmesi tüm satırları
geri getirir. Alt metin görünen/toplam ve seçili istasyon sayısını gösterir.
**CSV aktar…**, seçili satırları değil, filtrelenmiş tablonun tamamını aktarır;
eşleşme yoksa düğme devre dışıdır. Bu sayfadaki harita tüm kataloğu gösterir.

Dar pencerede istasyon araçları iki satıra yerleşir: arama/CSV/ekleme ve
düzenleme/silme. Sayfayı aşağı kaydırarak tabloya erişin;
koordinat ve hata sütunları için tablonun kendi yatay kaydırıcısını kullanın.
Pencere boyutu değiştiğinde arama ve seçili istasyon korunur.

Haritanın altındaki **Ağlar** satırı nokta renklerini açıklar; arama sırasında
da tüm haritanın anahtarıdır. **★ Özel istasyon** işaretin türünü belirtir;
yıldızın rengi yine ait olduğu ağı gösterir.

Haritadaki **noktaya veya istasyon adına** tıklayarak tablodaki kaydı seçin.
Adlar birbirini ve noktaları kapatmadan yerleşir; ince çizgiler adın ait olduğu
konumu gösterir. Noktaların koordinatları değişmez. Çok yoğun/uzun özel adlar
sığmazsa gizlenebilir; bütün istasyonlara tablodan erişebilirsiniz.

Tablo başlıklarına tıklayarak görünümü sıralayabilirsiniz. Düzenleme ve silme
işlemleri ekranda seçili istasyonları kullanır. Aramayı
değiştirdiğinizde seçim temizlenir; işlemden önce satırı yeniden seçin.

Enlem/boylam ve belirsizlik sütunları kayıtlı sayısal duyarlıkla sıralanır.
Hücrenin üzerine gelerek tam değeri ve birimini görün. **—**, tanımlı olmayan
değerdir; artan sıralamada sonda, azalan sıralamada baştadır. Sıfırdan ayrıdır.

## Bağımsız temas planı

**Temas planı**, sabit örnek başlangıç yörüngesinden SPICE ile ayrı görünürlük
hesabı yapar (10 dk örnekleme). İstasyonları ve birimli ayarları seçip
**Görünürlüğü hesapla** düğmesine basın. Alt+S/E/B ilgili parametreye geçer.
Hesap sürerken girişler kilitlenir. Sonuç başlığı T0/UTC ve kullanılan ayarları
gösterir; istasyon adları başlığın araç ipucunda bulunur. Ayarları değiştirirseniz
grafik/dışa aktarımın önceki hesaba ait olduğu belirtilir. Hesap veya grafik
hatasında önceki eşleşen sonuç korunur. Grafik/CSV ham görünürlük maskesidir.
Kayıtlı koşunun ölçüm Gantt’ını **Çözüm → Genel görünüm** sekmesinden açın.
Dar pencerede ayarlar ve Gantt alt alta yerleşir; aşağı kaydırarak hesaplama,
dışa aktarım ve grafiğin alt eksenine erişin. Bu sayfada sağa-sola kaydırmak gerekmez.
İstasyon listesinin kendi kaydırıcısı korunur. Geniş pencerede paneller yan yanadır.

## Yörünge, harita ve Gantt

Bu ekran `v0.1.0-alpha.6` ve sonraki sürümlerde vardır; daha eski paketler bu sayfaları içermez.
Yeni kurulumda **Senaryo** açılır. Geçerli kaydedilmiş oturum varsa son
Çözüm, Karşılaştır veya Arşiv sayfası geri açılabilir.

Bu bölüm **Çözüm → Genel görünüm** sekmesini anlatır. Henüz koşu açılmamışsa
haritadaki noktalar istasyon kataloğudur. **Arşivden aç** mevcut sonuçları gösterir. Bir sonuç yüklendikten sonra
"durum vektörü bulunmuyor" veya "ölçüm zamanları kaydedilmemiş" yazıyorsa,
o sonuçta ilgili veri eksiktir.

1. **Çözüm → Arşivden aç** ile arşive gidin; sonuç klasörünü seçin.
2. Bir koşu seçip **Çözüm'de aç** düğmesine basın.
   Koşu adının altında işlem durumu ve kaynak CSV’deki yay başarı alanları görünür.
   **İşlem tamamlandı**, tamamlanma kaydının bulunduğunu gösterir; yakınsama veya
   bilimsel doğruluk onayı değildir. **Ayrıntılar**, aynı sonucun hatalarını,
   duruş nedenlerini, ayarlarını ve kaynaklarını açar.
3. İstasyonu listeden seçin veya haritadaki noktasına / Gantt satır adına
   tıklayın: üç seçim eşleşir. Listede ok tuşlarıyla da seçim yapabilirsiniz.
   **Tüm istasyonlar** vurguyu kaldırır. Alt metin, seçili epokta ölçüm kaydı
   olup olmadığını gösterir; eski koşularda veri eksikliği ayrıca belirtilir.
4. Gantt’ın zaman alanına tıklayın veya kaydırıcıyı hareket ettirin:
   en yakın kayıtlı epok seçilir. Satır adına tıklamak zamanı değiştirmez.
5. **Oynat / Duraklat**, hız seçimi ve **Başa dön** aynı zaman imlecini yönetir.
   Başka sayfaya geçmek oynatmayı durdurur. Yörüngeyi sürükleyerek döndürün;
   tekerlekle yakınlaştırın.
6. **Bu görünüm ne gösteriyor?** açıklamasını açın: yükseklik,
   eğim, yarı büyük eksen, dışmerkezlik ve periyot tanımları gösterilir.

Dar pencerede yörünge ve harita alt alta yerleşir; aşağı kaydırarak haritaya,
Gantt’a ve oynatma kontrollerine erişin. Geniş pencerede yan yana gösterilir.

Dolu istasyon noktası, seçili epokun kaydedilmiş ölçüm aralığında olduğunu
belirtir. Gantt, hazırlanmış yaylarda üretilen ölçüm örneklerini gösterir;
tüm süre boyunca geometrik/radyo görünürlüğü veya kestirim başarısı değildir.
Yeni koşular istasyon adlarını ve ölçüm aralıklarını ayrıca kaydeder.
Eski kayıtlar için eksik veri mesajı görünür; yay sınırları istasyon teması
olarak kullanılmaz. **Görünürlük sayfası**, ayrı bir hesaplama aracını açar;
sonuçlarını tarihsel koşunun temas takvimi olarak etiketlemez.

Kayıtlı durum ve kuvvet manifesti yoksa yörünge/periyot uydurulmaz. Eğim J2000
kaydı için J2000 XY düzlemine göredir; Ay ekvatoruna göre eğim değildir.
Truth yörüngesi senaryonun referans hareketidir, gerçek görev telemetrisi değildir.

## Yüzey izi: iki ayrı model

**Yörünge tasarımı**, analitik iki cisim ön incelemesidir. Ay dönüşü yaklaşık,
sabit hızlı Z dönüşüdür; t=0 yerel başlangıçtır ve UTC epoku yoktur. İstasyon
görünürlüğü hesaplanmaz. Bu nedenle “Görünürlük hesaplanmadı” gösterilir;
analitik CSV iletişim uygunluğu için kullanılamaz.
**Senaryoya gönder**, elemanları Senaryo sayfasına başlangıç yörüngesi olarak
aktarır. Koşu bu elemanları epokta Ay asal eksenlerine (MOON_PA_DE440) göre
alır ve MCI J2000 durumunu SPICE ile hesaplar. Senaryo sayfasındaki
**Fikstüre dön** düğmesi fikstürün epokunu ve başlangıç durumunu geri getirir.

**SPICE örneğini hesapla**, sabit örnek başlangıçtan ayrı bir hesap yapar;
tasarımcıdaki elemanları devralmaz. Kaynak epok, IAU_MOON ve 4 dk örnekleme
grafiğin üstünde belirtilir. “Görünür örnek”, görünür bulunan geometrik
örneklerin oranıdır; kesintisiz temas süresi veya gerçek görev telemetrisi değildir.
Kayıtlı koşunun yörüngesini **Çözüm → Genel görünüm** üzerinden inceleyin.
Yüzey izi sayfasında dar pencerede mevcut yatay/dikey kaydırıcılar kullanılır.
Sayfa veya sekme değiştirince yüzey izi oynatması durur; dönüşte **Oynat** ile
aynı konumdan devam edin. **Yörünge tasarımı** önizlemesi yalnız sayfası açıkken döner;
**Ayarlar**’da hareketler azaltılmışsa durağan başlar. **Başa al**, oynatmayı durdurup başa alır.
Yeni hesap veya grafik oluşturma başarısızsa ekrandaki grafik ve CSV/PNG önceki
sonuç olarak korunur; hata metni bunu belirtir. **Oynat** önceki konumdan devam eder.
Henüz başarılı sonuç yoksa dışa aktarım ve oynatma kapalı kalır.

SPICE hesabı sürerken istek ayarları ve yeni analitik yüzey izi üretimi bekler;
3B tasarım önizlemesi kullanılabilir. Sonuç başlığı görünen hesabın ayarlarını
gösterir; istasyon adları ve analitik elemanlar araç ipucundadır. Ayarları
değiştirince grafik/CSV’nin önceki sonuca ait olduğu belirtilir. Boşluk ayarı
hesaba aktarılır; yüzey izi ve CSV ham örnek görünürlüğünü gösterir.

## Ortam kontrolü

Açılışta alt çubuktaki **Ortam** düğmesi kontrol durumunu gösterir.
Düğmeye tıklayın veya **Ayarlar → Hesaplama ortamı** bölümünü açın.

- **Kernel klasörü seç:** seçimi kaydeder; sonraki masaüstü hesaplamaları bu yolu kullanır.
- **Otomatik bul:** kayıtlı seçimi kaldırır; uygulamanın açılışında devraldığı ortam
  değişkeni ve yükleyicinin standart arama sırası yeniden kullanılır.
- **Yeniden kontrol et:** paket importlarını, referans sürümleri, gerekli on bir dosyanın
  okunabilirliğini ve SPICE yükleme/örnek epok sorgularını ayrı süreçte denetler.

Kayıtlı özel klasör yoksa başka klasöre sessizce geçilmez; eksik olarak raporlanır.
Dosya adı ve okunabilirlik kontrolü tek başına başarılı SPICE yüklemesi sayılmaz.
Referans paket sürümünden farklılık uyarıdır; import veya kernel hatası koşuyu engeller.
Kontrol sürerken arşiv ve sonuç ekranları kullanılabilir.

**Senaryo → Koşuyu başlat**, seçilen süre ve örnek adımlarıyla yeni bir kontrol yapar.
Başarısızsa koşu klasörü oluşturmadan rapora yönlendirir. Çıktı yolunda yalnızca
mevcut üst klasörün izinleri kontrol edilir; yazma başarısı gerçek koşu oluşturulurken
ayrıca doğrulanır. Devam eden hesaplamanın kernel seçimi değiştirilmez.

SPICE kontrolü başlangıç, orta ve son örnek epoklara bakar; tüm zaman aralığında
kesintisiz kernel kapsamını, bilimsel doğruluğu veya çözücü yakınsamasını kanıtlamaz.
Yüksek dereceli çekim ve dış kampanya verileri bu başlangıç kontrolünün kapsamına girmez.

## SPICE kernels

Arayüzü açmak ve kayıtlı sonuçları incelemek için kernel gerekmez.
SPICE kullanan bilimsel koşular için kernel dosyalarını ayrıca hazırlayın.

PowerShell'de:

    $env:LUNAR_OD_KERNEL_DIR = "C:\path\to\kernels"
    .\.venv\Scripts\python.exe desktop_app/main.py

Çift tıklayarak başlatmada **Ayarlar → Hesaplama ortamı → Kernel klasörü seç**
üzerinden seçim yapabilirsiniz. Bu masaüstü tercihi LUNAR_OD_KERNEL_DIR değerinden
önceliklidir; komut satırı araçları kendi ortam değişkenlerini kullanır.

| Dosya | Görev |
| --- | --- |
| naif0012.tls.txt | Artık saniyeler |
| moon_de440_220930.txt | DE440 Ay principal-axis çerçevesi |
| moon_pa_de440_200625.bpc | DE440 Ay principal-axis yönelimi |
| de440.bsp | Gezegen efemerisi (DE421 profilinde de421.bsp) |
| earth_assoc_itrf93.tf.txt | Dünya ITRF93 çerçevesi |
| moon_080317.tf.txt | Ay çerçevesi |
| earth_000101_270128_261102.bpc | Ölçülmüş Dünya yönelimi (IERS EOP; 2000-2024 için, `MEASURED` profilinde önceliklidir) |
| earth_2025_250826_2125_predict.bpc | Uzun dönem tahmini Dünya yönelimi (2025 sonrası, varsayılan `PREDICT` profilinde önceliklidir) |
| earthstns_itrf93_260814.bsp | DSN anten konumları; yalnız `lunar_od.dsn_stations` doğrulama testi kullanır, varsayılan yükleyici yüklemez |
| moon_pa_de421_1900-2050.bpc | Ay principal-axis yönelimi |
| gm_de440.tpc | Çekim sabitleri (DE421 profilinde gm_de431.tpc.txt) |
| pck00010.tpc.txt | Gezegen sabitleri |

Liste, [güncel yükleyicideki](../src/lunar_od/spice_loader.py) REQUIRED_KERNELS sırasını izler.

Dünya yönelimi profili `LUNAR_OD_EARTH_ORIENTATION` ortam değişkeniyle (`PREDICT` varsayılan, `MEASURED`) ya da `load_spice_kernels(earth_orientation=...)` ile seçilir. Gerçek veride `MEASURED` kullanılır ve `station_frames.require_measured_earth_orientation` tahmini yönelimi reddeder.
DE440 çerçeve ve yönelim dosyaları birlikte gereklidir; iki Ay gerçekleşimini
koruyan yükleme sırasını uygulamanın yükleyicisi yönetir.

Değişken ayarlanmadığında yükleyici önce ~/Documents/mice/kernels, sonra
projenin kernels klasörünü arar. Kernel dosyaları GitHub paketinde bulunmaz.
Dış kampanya ve yüksek dereceli çekim verilerinin yolları için
[doğrulama rehberine](validation/verification.md) bakın.

## Sorun giderme

- **Python bulunamadı:** 64 bit Python 3.13 kurun; setup_windows.cmd dosyasını tekrar çalıştırın.
- **Kurulum başarısız:** konsoldaki pip hata mesajını inceleyin; ağ/proxy ayarını kontrol edin.
- **Arayüz açılmıyor:** setup_windows.cmd dosyasını tekrar çalıştırın. Komut satırında
  launch_lunar_od.cmd --check ile sürüm ve bağımlılık importlarını denetleyin.
- **Kayıt yok:** Arşiv → Klasör seç… ile kendi sonuç klasörünüzü açın.
- **Koşu bitti fakat başarı “Hayır”:** süreç tamamlanması, çözücünün operasyonel
  başarı veya yakınsama ölçütünü sağlaması anlamına gelmez. Kaydedilmiş duruş nedenini inceleyin.

Normal masaüstü kullanımında QT_QPA_PLATFORM=offscreen ayarlamayın; bu ayar
görünür pencere oluşturmayan otomatik testler içindir.
