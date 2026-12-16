"""Sonuc grafikleri + siniri asma yollari + prototip olcum belirsizligi."""
import csv, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gorsel
from matplotlib.colors import LinearSegmentedColormap
from termal_diyot import *

MAVI, TURUNCU, YESIL = "#257de0", "#f47230", "#00b894"
INK, GRI = "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": GRI, "xtick.color": GRI, "ytick.color": GRI,
    "text.color": INK, "axes.titlelocation": "left", "axes.titlesize": 11, "lines.linewidth": 2,
    "figure.dpi": 150, "savefig.bbox": "tight"})
SEQ = LinearSegmentedColormap.from_list("b", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
b1 = json.load(open("sonuc_1b.json")); g = json.load(open("sonuc_geometri.json"))
sinir = g["sinir"]

# 1) Tasarim haritasi
h = b1["harita"]; o = b1["optimum"]
fig, ax = plt.subplots(figsize=(6.4, 4.2))
c = ax.contourf(h["Lk_mm"], h["Tc"], h["R"], levels=np.arange(1, 1.56, .05), cmap=SEQ, extend="min")
cb = fig.colorbar(c); cb.set_label("Doğrultma oranı R"); cb.outline.set_visible(False)
ax.plot(o["Lk_mm"], o["Tc"], "o", ms=9, mfc="white", mec=INK)
ax.annotate(f"en iyi: R = {o['R']:.2f}", (o["Lk_mm"], o["Tc"]), xytext=(12, 10), textcoords="offset points", color="white")
ax.set(xlabel="PMMA kalınlığı [mm]", ylabel="Soğuk yüz sıcaklığı [°C]",
       title="5 mm parafin, ΔT = 20 K: en iyi tasarım noktası")
fig.savefig("grafik_1_tasarim_haritasi.png"); plt.close(fig)

# 2) Geometri
fig, ax = plt.subplots(figsize=(7.2, 4.2))
duz = g["sekiller"][0]["R"]
for ad, renk, dy in (("ucgen dis", MAVI, 5), ("fraktal (3 seviye)", TURUNCU, -5), ("parmak", YESIL, 0)):
    s = [q for q in g["sekiller"] if q["ad"] == ad]
    ax.plot([0] + [q["genlik"] * 100 for q in s], [duz] + [q["R"] for q in s], "-o", color=renk, ms=6)
    ax.annotate({"ucgen dis": "üçgen diş", "parmak": "kare parmak"}.get(ad, ad), (30, s[-1]["R"]),
                xytext=(8, dy), textcoords="offset points", va="center")
ax.axhline(sinir, color=GRI, lw=1, ls="--")
ax.text(30, sinir + .006, "kuramsal sınır √(k oranı)", color=GRI, ha="right", va="bottom")
ax.set(xlim=(-.5, 37), ylim=(1.15, 1.55), xlabel="Arayüz girinti genliği [toplam kalınlığın %'si]",
       ylabel="Doğrultma oranı R", title="Arayüz girintili oldukça doğrultma düşüyor (0 = düz arayüz)")
fig.savefig("grafik_2_geometri.png"); plt.close(fig)

# 3) Topoloji: once / sonra
tt = [t for t in g["topoloji"] if t["k"] == .19]
fig, axs = plt.subplots(2, 4, figsize=(7.6, 7), constrained_layout=True)
for j, t in enumerate(tt):
    for i, (r, R) in enumerate(((t["rho0"], t["gecmis"][0]), (t["rho"], t["gecmis"][-1]))):
        a = axs[i, j]; a.imshow(r, origin="lower", cmap=SEQ, vmin=0, vmax=1, aspect="equal")
        a.set_xticks([]); a.set_yticks([]); a.set_title(f"{['Başlangıç','Sonuç'][i]}\nR = {R:.2f}", fontsize=9)
fig.suptitle("Topoloji optimizasyonu 4 başlangıçtan da düz arayüze varıyor (koyu: parafin, açık: PMMA)", fontsize=11)
fig.savefig("grafik_3_topoloji.png"); plt.close(fig)

# 4) ANSYS ag calismasi
with open("sonuc_mapdl.csv") as f:
    v = [{k: float(x) for k, x in s.items()} for s in csv.DictReader(f)]
R_an, qi_an, qg_an = dogrultma_1b(PARAFIN, PMMA, 5e-3, 4e-3, 40, 20)
fig, ax = plt.subplots(figsize=(6.8, 4))
for gg, renk, ad in ((0, MAVI, "düz arayüz"), (2, TURUNCU, "3B parmaklı (±2 mm)")):
    s = [q for q in v if q["genlik_mm"] == gg]
    ax.plot([q["dugum"] for q in s], [q["R"] for q in s], "-o", color=renk, ms=6)
    ax.annotate(f"{ad}: {s[-1]['R']:.3f}", (s[-1]["dugum"], s[-1]["R"]), xytext=(0, -16), textcoords="offset points", ha="right")
ax.axhline(R_an, color=GRI, lw=1, ls="--")
ax.text(250, R_an - .006, "1B analitik (düz)", color=GRI, va="top")
ax.set(xscale="log", xlabel="Düğüm sayısı", ylabel="Doğrultma oranı R", title="ANSYS MAPDL 3B ağ bağımsızlığı")
ax.margins(y=.15)
fig.savefig("grafik_4_ansys_ag.png"); plt.close(fig)
for q in v:
    if q["genlik_mm"] == 0:
        print(f"duz n={q['n']:.0f}: qi hata %{100*(q['qi']/qi_an-1):+.3f} qg hata %{100*(q['qg']/qg_an-1):+.3f} R={q['R']:.4f} (analitik {R_an:.4f})")

# 5) Siniri asma: iki katman da zit yonde anahtarlarsa sinir r olur
r = PARAFIN.k_soguk / PARAFIN.k_sicak
ikinci = Malzeme(.152, .334, 28, 1)     # varsayimsal: isininca k artan es malzeme
en = max(dogrultma_1b(PARAFIN, ikinci, 5e-3, L, 28 + 20 * (1 - p), 28 - 20 * p)[0]
         for L in np.linspace(3e-3, 8e-3, 26) for p in np.linspace(.3, .7, 21))
print(f"cift anahtarli (varsayimsal) R={en:.3f}; tek anahtar siniri {r**.5:.3f}; cift sinir r={r:.3f}")

# 6) Prototip belirsizligi: k: Faden 2019 guven araligi, PMMA +-%10, kalinlik +-%3, sicaklik +-0.3 K, erime +-0.5 K
rng = np.random.default_rng(0); R = []
for _ in range(3000):
    e = rng.normal(size=8)
    f = Malzeme(.334 + .027 * e[0], .152 + .0015 * e[1], 28 + .5 * e[2], 1)
    kk = .19 * (1 + .1 * e[3])
    R.append(dogrultma_1b(f, Malzeme(kk, kk), 5e-3 * (1 + .03 * e[4]), 4e-3 * (1 + .03 * e[5]), 40 + .3 * e[6], 20 + .3 * e[7])[0])
print(f"prototip beklentisi R: medyan {np.median(R):.2f}, %95 aralik {np.percentile(R,2.5):.2f}-{np.percentile(R,97.5):.2f}")
# Alttan isitilirsa sivi parafinde dogal tasinim (yaklasik sivi ozellikleri)
_, _, qg = dogrultma_1b(PARAFIN, PMMA, 5e-3, 4e-3, 40, 20)
dTs = qg * 5e-3 / .152
print(f"geri yonde parafinde dT={dTs:.1f} K, Ra={9.81*9e-4*dTs*(5e-3)**3/(5.1e-6*8.8e-8):.0f} (esik 1708)")
