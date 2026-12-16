"""Tepki suresi grafigi (sonuc_zaman.json ve sonuc_zaman_mapdl.csv gerekir)."""
import csv, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gorsel
MAVI, TURUNCU, GRI = "#257de0", "#f47230", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": GRI, "xtick.color": GRI, "ytick.color": GRI,
    "axes.titlelocation": "left", "axes.titlesize": 11, "lines.linewidth": 2, "figure.dpi": 150, "savefig.bbox": "tight"})
c = json.load(open("sonuc_zaman.json")); t = c["temel"]
v = [{k: float(x) for k, x in s.items()} for s in csv.DictReader(open("sonuc_zaman_mapdl.csv"))]
i, g = np.array(t["ileri"]), np.array(t["geri"])
fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.9), constrained_layout=True)
a.plot(np.r_[0, i[:, 0]], np.r_[.4, i[:, 2]], color=MAVI); a.plot(np.r_[0, g[:, 0]], np.r_[0, g[:, 2]], color=TURUNCU)
a.text(16, .025, "kapanıyor (ileri yöne dönünce)", va="bottom"); a.text(41, .36, "açılıyor (geri yöne dönünce)", va="top")
a.set(xlim=(0, 100), ylim=(0, .42), xlabel="Yön değişiminden sonra geçen süre [s]", ylabel="Hava boşluğu [mm]", title="Boşluk 14 s'de kapanıyor, 33 s'de açılıyor")
k = c["kiyas"]
for ad, yon, renk in (("erime", 1, MAVI), ("donma", 2, TURUNCU)):
    b.plot(k["t"], 100 * np.array(k[ad]), color=renk)
    s = [q for q in v if q["n"] == 2 and q["yon"] == yon]
    b.plot([q["t"] for q in s], [100 * q["erime"] for q in s], "o", ms=6, mfc="white", mec=renk, mew=1.5)
b.text(22, 92, "erime", ha="right"); b.text(24, 30, "donma")
b.plot([], [], color=GRI, label="Python"); b.plot([], [], "o", mfc="white", mec=GRI, label="ANSYS"); b.legend(frameon=False, loc="center right")
b.set(xlim=(0, 61), ylim=(0, 105), xlabel="Süre [s]", ylabel="Erimiş oktadekan [%]", title="Python ve ANSYS (boşluk sabitken)")
fig.savefig("grafik_8_tepki_suresi.png")
