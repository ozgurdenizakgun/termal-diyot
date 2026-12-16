# Termal diyot panel

Isıyı bir yönde kolay, ters yönde zor geçiren panelin sayısal tasarımı. Python ve ANSYS Mechanical APDL 2027 R1 Student kullanıldı.

![Temas anahtarlı panelin kesiti ve sıcaklık dağılımı](grafik_5_anahtar_kesit.png)

## Sonuçlar

Yüz sıcaklıkları 20/40 °C. R = ileri ısı akısı / geri ısı akısı.

| Tasarım | İleri [W/m²] | Geri [W/m²] | R (Python) | R (ANSYS 3B) |
|---|---|---|---|---|
| Düz panel: 5 mm oktadekan + 4 mm PMMA | 548 | 375 | 1,463 | 1,463 |
| Temas anahtarlı panel | 14 972 | 1 234 | 12,1 | 12,2 |

- Düz panelde R'nin tavanını malzeme belirliyor: √(k oranı) = 1,48. Fraktal veya parmaklı arayüz R'yi düşürüyor.
- Oktadekanın erirken genleşmesi bir hava boşluğunu kapatmak için kullanılınca R yaklaşık 12'ye çıkıyor.
- Yön değişince boşluk 14 saniyede kapanıyor, 33 saniyede %90 açılıyor.

Sonuçlar hesaba dayanır, deneyle doğrulanmadı. Varsayımlar ve sınırlamalar [RAPOR.md](RAPOR.md) içinde.

## Belgeler

- [RAPOR.md](RAPOR.md): yöntem, doğrulama, duyarlılık ve kaynaklar
- [Termal_Diyot_Proje_Tanitimi.pdf](Termal_Diyot_Proje_Tanitimi.pdf): proje tanıtımı
- [termal_diyot_cad.html](termal_diyot_cad.html): etkileşimli 3B model; indirip tarayıcıda açın

## Çalıştırma

```bash
pip install numpy scipy matplotlib
python 1_dogrula_ve_optimize.py
```

Dosyalar numara sırasıyla çalışır (1–10). `.ps1` betikleri Windows ve ANSYS 2027 R1 gerektirir; ANSYS sonuçları `sonuc_*mapdl.csv` dosyalarında hazır bulunur.

| Dosya | İçerik |
|---|---|
| `termal_diyot.py` | Çekirdek model: 1B yarı analitik ve 2B sonlu hacim çözümü |
| `1`, `2` | Doğrulama, kalınlık ve arayüz geometrisi optimizasyonu |
| `5`, `8` | Temas anahtarı ve tepki süresi |
| `3`, `6`, `9` ve `.inp` | ANSYS doğrulamaları |
| `4`, `7`, `10` | Grafikler |
