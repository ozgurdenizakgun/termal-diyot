# Isıyı tek yöne geçiren termal diyot panel

**Sayısal tasarım çalışması: Python + ANSYS Mechanical APDL 2027 R1 Student**

## Özet

Isıyı bir yönde kolay, ters yönde zor geçiren iki panel tasarlandı. İkisi de n-oktadekan (28 °C'de eriyen parafin) kullanıyor ve 20/40 °C yüz sıcaklıklarında incelendi. Başarı ölçütü doğrultma oranı: R = ileri akı / geri akı.

| Tasarım | İleri [W/m²] | Geri [W/m²] | R (Python) | R (ANSYS 3B) |
|---|---|---|---|---|
| Düz panel: 5 mm oktadekan + 4 mm PMMA | 548 | 375 | 1,463 | 1,463 |
| Temas anahtarlı panel | 14 972 | 1 234 | 12,1 | 12,2 |

1. Düz panelde R'yi malzeme sınırlıyor: tavan √(k oranı) = 1,48.
2. Fraktal veya parmaklı arayüz düz panelde R'yi **düşürüyor**. Topoloji optimizasyonu da düz arayüzü seçiyor.
3. Oktadekanın erirken genleşmesi bir hava boşluğunu kapatacak şekilde kullanılırsa R yaklaşık 12'ye çıkıyor. Parmaklı geometri burada gerekli: kanatsız haznede R = 1,04.

Sonuçlar hesaba dayanır, deneyle doğrulanmadı.

## 1. Literatürdeki yeri

| Çalışma | Bulgu |
|---|---|
| Cottrill ve Strano 2015 [1] | Faz değiştiren + değişmeyen malzeme eklemi diyot gibi davranır |
| Cottrill vd. 2018 [2] | Tek faz değiştirende R, iletkenlik oranının kareköküyle ölçeklenir; iki faz değiştirenle R = 2,6 |
| Meng vd. 2018 [3] | Parafin + CaCl₂·6H₂O ile R = 3,0 |
| Kommandur vd. 2022 [4] | PNIPAM + CaCl₂·6H₂O ile R ≈ 3,5 |
| Sadat ve Le Dez 2016 [5] | k sıcaklıkla doğrusal değişirse (tek değişken katman) R en fazla 1,618 |
| Vozel ve Kitanovski 2025 [6] | Temas direnci ihmal edilebilirken arayüz şeklinin doğrultmaya etkisi az; sabit temas direnci doğrultmayı genelde düşürür |
| Sunada vd. 2002 [7] | Mars gezginindeki parafinli ısı anahtarı: kapalı > 1,2 W/K, açık < 0,018 W/K |

**Yeni olan ve olmayan:** √(k oranı) bağıntısı bilinen bir sonuçtur; burada yeniden türetildi ve sayısal olarak sınandı. Arayüz şekli [6] ve parafinli ısı anahtarı [7] da daha önce çalışılmış. Bu çalışmanın olası katkısı üç parça: faz değiştiren bir diyotta serbest topoloji optimizasyonunun düz arayüze varması, genleşmeli anahtarın panel diyot olarak tasarlanması ve kilitlenme sınırının çıkarılması. Kısa taramada bunların aynısına rastlanmadı, ama tarama kapsamlı değildi; "ilk" iddiası için yeterli değil.

[1], [2], [4], [6] ve [7] için yalnızca özet veya tanıtım sayfası görülebildi. Atıf yapmadan önce tam metinler okunmalı.

## 2. Malzeme verileri

| Özellik | Değer | Kaynak |
|---|---|---|
| Oktadekan k, katı | 0,334 W/mK (%95 aralık 0,281–0,387) | [8] |
| Oktadekan k, sıvı (28 °C) | 0,152 W/mK | [8] bağıntısından |
| Erime sıcaklığı | 27,98 °C | [8] |
| Yoğunluk, katı / sıvı | 868 / 777 kg/m³ | [8] |
| Erimede hacim artışı | %11,7 (katı yoğunluğu alt sınırıyla %8,9) | [8] yoğunluklarından hesaplandı |
| PMMA 0,19; alüminyum 167; hava 0,026; ısıl ped 3 W/mK | | Tipik değer, kaynaktan teyit edilmedi |

Erime, 28 °C çevresinde 1 K genişliğinde bir geçiş olarak modellendi.

## 3. Düz panel

### 3.1 Kuramsal tavan

r = iki fazın iletkenlik oranı, x = katının direnci / oktadekanın düşük iletkenlikteki direnci. Tam doğrultmada R = (1+x)/(1/r+x). Oktadekanın bir yönde tamamen katı, öbür yönde tamamen sıvı kalması x ≥ 1/√r gerektirir. R, x ile azaldığından en iyi nokta x = 1/√r ve **R_max = √r** olur. Sayısal optimizasyon r = 1,5–100 arasında aynı değeri verdi.

En iyi tasarım: 4,22 mm PMMA, yüzler 20,0/40,0 °C, R = 1,468. Tavanla arasındaki küçük fark, erimenin 1 K'lik genişliğinden geliyor.

![Tasarım haritası](grafik_1_tasarim_haritasi.png)

### 3.2 Arayüz geometrisi

Her şekil için hacim oranı ve sıcaklık yeniden optimize edildi.

| Arayüz (girinti ±%20) | R |
|---|---|
| Düz | **1,469** |
| Üçgen diş | 1,371 |
| Fraktal, 3 seviye | 1,356 |
| Kare parmak | 1,288 |

PMMA ile topoloji optimizasyonu, ikisi rastgele dört başlangıçtan da düz arayüze vardı. Girintiler oktadekanın bir kısmını erime sıcaklığının yanlış tarafına taşıdığı için o kısım faz değiştirmiyor. Katının iletkenliği 1 ve 10 W/mK yapıldığında da tavan aşılmadı (en iyi 1,44), ama bu koşular yerel çözümlerde kaldı. Bu yüzden sonuç genel bir kanıt değil, sayısal bir gözlemdir.

![Geometri](grafik_2_geometri.png)
![Topoloji](grafik_3_topoloji.png)

### 3.3 ANSYS ağ bağımsızlığı

| Düğüm | qi [W/m²] | qg [W/m²] | R düz | R 3B parmaklı |
|---|---|---|---|---|
| 250 | 555,21 | 370,73 | 1,498 | 1,268 |
| 1 539 | 548,41 | 373,06 | 1,470 | 1,245 |
| 10 693 | 548,41 | 374,49 | 1,464 | 1,244 |
| 79 497 | 548,37 | 374,76 | **1,463** | **1,243** |
| Analitik | 548,27 | 374,84 | 1,463 | – |

En ince ağda analitik çözümden fark %0,03'ün altında. Parmaklı durum bu geometri için ayrıca optimize edilmedi.

![ANSYS](grafik_4_ansys_ag.png)

## 4. Temas anahtarlı panel

### 4.1 Çalışma ilkesi

Oktadekan, A yüzüne bağlı kanatlı bir haznede durur. Üstündeki kapağın iç yüzünde karşı kanatlar vardır; kapak ile B yüzü arasında 0,40 mm boşluk bulunur.

- **İleri (A sıcak):** Oktadekan erir, 0,64 mm'ye kadar yükselme sağlar, boşluk kapanır.
- **Geri (A soğuk):** Oktadekan katı kalır, hava boşluğu ısıyı keser.

Düz panelde oktadekan ısı yolunun asıl direncidir ve R'yi kendi iletkenlik oranı sınırlar. Burada ise anahtarı çalıştırır; R'yi boşluğun açık ve kapalı dirençleri belirler. √r tavanı bu yüzden geçerli değildir.

![Kesit](grafik_5_anahtar_kesit.png)

Boyutlar: 2 mm alüminyum taban, 10 mm hazne, 0,5 mm kanat ve 0,5 mm aralık, 1 mm kapak, 2 mm ısıl ped, 1 mm alüminyum plaka. Boşluk, erime oranıyla birlikte kendi içinde tutarlı çözüldü.

### 4.2 ANSYS doğrulaması

| Düğüm | qi [W/m²] | qg [W/m²] | R |
|---|---|---|---|
| 1 188 | 15 025 | 1 233,8 | 12,178 |
| 6 681 | 15 008 | 1 233,7 | 12,165 |
| 43 065 | 15 005 | 1 233,7 | **12,162** |
| Python, en ince ağ | 14 987 | 1 233,7 | 12,15 |

ANSYS zor yönden başlatıldı (ileri için açık, geri için kapalı boşluk) ve iki durumda da doğru konuma geçti. Bu karşılaştırma çözücüyü doğrular; iki model aynı fiziksel varsayımları paylaştığı için varsayımları doğrulamaz.

### 4.3 Duyarlılık

| Değişken | R |
|---|---|
| Kanat aralığı 0,25 / 0,5 / 1 / 2 mm | 15,2 / 12,1 / 7,5 / 4,6 |
| Kanatsız hazne, aynı oktadekan hacmi | 1,04 |
| Temas direnci 2·10⁻⁵ / 10⁻⁴ / 3·10⁻⁴ / 10⁻³ m²K/W | 12,9 / 12,1 / 10,7 / 7,7 |
| Hacim artışı %6 / %7 / %8,9 / %11,7 | 4,0 / 8,5 / 12,1 / 12,1 |
| Kenar kaçağı 0 / 5 / 20 W/m²K | 12,3 / 11,5 / 9,5 |
| Vakumda, kenar kaçağı 5 / 20 W/m²K | 146 / 38 |

Vakum değerleri temas direncinin havadakiyle aynı kaldığını varsayar; gerçekte vakumda temas kötüleşir, bu yüzden iyimserdir.

### 4.4 İki kullanım sınırı

- **Sıcaklık penceresi:** ΔT = 20 K için soğuk yüz 14–24 °C arasında R ≈ 12. 26 °C'de diyot **kilitlenebiliyor**: boşluk kapalıyken yön değişirse oktadekan sıvı kalıyor ve R ≈ 1 oluyor.
- **Dış direnç:** İki yüzde doğal taşınım varsa (10 W/m²K) sistemin oranı 1,07'ye iner. Sıvı soğutmada (2000 W/m²K) yaklaşık 7,4'tür. Tasarım batarya soğutma plakası gibi yerlere uygun; **bu haliyle bina cephesine uygun değil.**

![Sınırlar](grafik_6_anahtar_sinirlar.png)

### 4.5 Tepki süresi

Gizli ısıyı içeren zamana bağlı modelde panel bir yönde kararlı haldeyken yüz sıcaklıkları aniden yer değiştiriyor.

| Durum | Boşluk kapanır | Boşluk %90 açılır |
|---|---|---|
| Temel tasarım, yüz sıcaklıkları sabit | 14 s | 33 s |
| Kanat aralığı 0,25 mm / 1 mm | 8,5 s / 34 s | 22 s / 64 s |
| Donma 2 K / 4 K gecikirse (aşırı soğuma) | 14 s | 45 s / 77 s |
| Sıvı soğutma, iki yüzde 2000 W/m²K | 54 s | 164 s |

İleri akının kalıcı olarak kararlı değerin %90'ına oturması yaklaşık 50 s sürüyor. Zaman adımı 1 s'den 0,25 s'ye indiğinde kapanma 15,0 s'den 13,75 s'ye geliyor; süreler yaklaşık ±1–2 s belirsiz.

Boşluk sabit tutularak yapılan ANSYS karşılaştırmasında iki model, boşluğun kapandığı erime oranına (%62) 13–14 s'de ulaşıyor. Donmada erime oranı farkı en fazla 4 puan. Hareketli boşluk yalnız Python'da çözüldü.

**Sonuç:** Yön sık değişiyorsa kazanç azalıyor. Yarım çevrim 1 dakika iken etkin oran 2,6, 5 dakikada 7,6, 30 dakikada 11,1.

![Tepki süresi](grafik_8_tepki_suresi.png)

## 5. Karşılaştırma

![Karşılaştırma](grafik_7_karsilastirma.png)

Literatürdeki değerler farklı malzeme ve sıcaklık farklarıyla bildirilmiş, bu çalışmanınkiler ise hesaplanmıştır; grafik doğrudan bir yarışma değildir. Gerçek bir anahtarda R'nin hesaplanandan düşük çıkması beklenir.

## 6. Sınırlamalar

- Tepki süresinde yüz sıcaklıklarının aniden değiştiği varsayıldı; gerçekte ısı kaynağı ve soğutucu bunu yavaşlatır. Aşırı soğuma, donma sıcaklığını düşürerek yaklaşık ele alındı.
- Sıvı oktadekanda yalnız iletim var. Düz panel alttan ısıtılırsa doğal taşınım beklenir (Ra ≈ 30 000, eşik 1 708) ve R düşer; düz panel sonuçları sıcak yüz üstteyken geçerlidir.
- Mekanik çözüm yapılmadı. Haznenin sızdırmaz ve tam dolu olduğu, kapağın dik yükseldiği, donarken yayla geri çekildiği varsayıldı. Fazla yükselmeyi (0,24 mm) ped veya yayın karşılaması gerekir.
- Kapak hareketinin kanat örtüşmesine etkisi (%8'e kadar) ihmal edildi.

## 7. Sonuç

Başlangıçtaki "fraktal arayüz doğrultmayı artırır" fikri düz panelde doğrulanmadı. Aynı malzeme, ısıyı taşıyan katman yerine anahtarı çalıştıran eleman olarak kullanıldığında hesaplanan R 1,5'ten 12'ye çıkıyor. Parmaklı geometri de burada işe yarıyor, çünkü oktadekanın düşük iletkenliğini telafi ediyor.

## Kaynaklar

1. Cottrill, Strano, *Adv. Energy Mater.* 5(23), 2015. [doi:10.1002/aenm.201500921](https://advanced.onlinelibrary.wiley.com/doi/10.1002/aenm.201500921)
2. Cottrill vd., *Adv. Energy Mater.*, 2018. [doi:10.1002/aenm.201702692](https://advanced.onlinelibrary.wiley.com/doi/abs/10.1002/aenm.201702692)
3. Meng vd., 2018. [arXiv:1810.06901](https://arxiv.org/pdf/1810.06901)
4. Kommandur vd., *Adv. Mater. Technol.*, 2022. [doi:10.1002/admt.202101060](https://advanced.onlinelibrary.wiley.com/doi/abs/10.1002/admt.202101060)
5. Sadat, Le Dez, *Mech. Res. Commun.* 76, 48–50, 2016. [arXiv:1808.06593](https://arxiv.org/abs/1808.06593)
6. Vozel, Kitanovski, *iScience* 28(11), 113724, 2025. [doi:10.1016/j.isci.2025.113724](https://doi.org/10.1016/j.isci.2025.113724), [tanıtım sayfası](https://lahde.fs.uni-lj.si/en/numerical-study-of-macroscopic-thermal-diodes-influence-of-interface-topography-and-contact-resistance-2/)
7. Sunada vd., SAE 2002-01-2275, 2002. [SAE](https://saemobilus.sae.org/papers/design-flight-qualification-a-paraffin-actuated-heat-switch-mars-surface-applications-2002-01-2275)
8. Faden vd., *Materials* 12(18), 2974, 2019. [PMC6766243](https://pmc.ncbi.nlm.nih.gov/articles/PMC6766243)

## Ek: çalıştırma

Dosyalar numara sırasıyla çalışır (1–10). Python için ANSYS ile gelen Python yeterlidir. Kullanıcı adındaki "Ö" harfi ANSYS lisans istemcisini bozduğu için `.ps1` betikleri `C:\Users\Public\termal_diyot` klasörünü kullanır.
