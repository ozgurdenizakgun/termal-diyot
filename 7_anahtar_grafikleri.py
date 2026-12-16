"""Temas anahtari grafikleri (sonuc_anahtar.json gerekir)."""
import importlib, json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import gorsel
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
A = importlib.import_module("5_temas_anahtari")
MAVI, TURUNCU, INK, GRI = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#bbbbbb", "axes.labelcolor": GRI, "xtick.color": GRI, "ytick.color": GRI,
    "text.color": INK, "axes.titlelocation": "left", "axes.titlesize": 11, "lines.linewidth": 2,
    "figure.dpi": 150, "savefig.bbox": "tight"})
SEQ = LinearSegmentedColormap.from_list("b", ["#cce3fd", "#6aabf1", "#257de0", "#0e3d7e"])
c = json.load(open("sonuc_anahtar.json"))

# 5) Kesit ve sicaklik alanlari (iki periyot aynalanarak)
s = A.Anahtar(nx=32, hy=.0625e-3)
def ayna(z): return np.hstack([z, z[:, ::-1]] * 2)
tur = np.where(s.par, 1, np.where(s.k0 == A.K_PED, 2, 0)).reshape(s.ny, s.nx)
fig, axs = plt.subplots(1, 3, figsize=(8.6, 5.6), constrained_layout=True)
ek = [0, 4, 0, 16]
axs[0].imshow(ayna(tur), origin="lower", extent=ek, aspect="auto", cmap=ListedColormap(["#c9c9c9", "#f7b48f", "#7a7a7a"]), interpolation="nearest")
axs[0].set_title("Yapı"); axs[0].set_ylabel("Yükseklik [mm]")
for y, t in ((1, "alüminyum (A yüzü)"), (7, "oktadekan + kanatlar"), (14, "ısıl ped"), (15.5, "alüminyum (B yüzü)")):
    axs[0].text(2, y, t, ha="center", va="center", fontsize=9, bbox=dict(fc="white", ec="none", alpha=.85, pad=1.5))
for ax, ta, tb, g, ad in ((axs[1], 40, 20, 0, "İleri: boşluk kapalı"), (axs[2], 20, 40, s.g0, "Geri: boşluk açık")):
    q, f = s.coz(ta, tb, g)
    im = ax.imshow(ayna(s.T), origin="lower", extent=ek, aspect="auto", cmap=SEQ, vmin=20, vmax=40)
    ax.set_title(f"{ad}\n{abs(q)/1000:.1f} kW/m², erime %{100*f:.0f}")
for ax in axs:
    ax.axhline(13, color=INK, lw=1, ls="--"); ax.set_xlabel("Genişlik [mm]")
axs[0].text(4.05, 13, "boşluk", fontsize=8, color=INK, va="center")
cb = fig.colorbar(im, ax=axs[1:], shrink=.8); cb.set_label("Sıcaklık [°C]"); cb.outline.set_visible(False)
fig.savefig("grafik_5_anahtar_kesit.png"); plt.close(fig)

# 6) Calisma siniri ve dis direnc
fig, (a, b) = plt.subplots(1, 2, figsize=(9.4, 3.9), constrained_layout=True)
p = c["pencere"]
a.plot([q["x"] for q in p], [q["R"] for q in p], "-o", color=MAVI, ms=6)
a.axhline(1, color=GRI, lw=1, ls="--"); a.text(10, 1.25, "doğrultma yok (R = 1)", color=GRI, fontsize=9)
a.annotate("kilitlenme", (26, p[-1]["R"]), xytext=(-8, 22), textcoords="offset points", ha="right")
a.set(xlabel="Soğuk yüz sıcaklığı [°C] (ΔT = 20 K)", ylabel="Doğrultma oranı R", ylim=(0, 14), title="Çalışma penceresi: soğuk yüz 14–24 °C")
h, r = zip(*c["dis"])
b.plot(h, r, "-o", color=MAVI, ms=6); b.axhline(1, color=GRI, lw=1, ls="--")
for x, t, dy, ha in ((10, "doğal taşınım", 10, "center"), (100, "fan", 10, "center"), (2000, "sıvı soğutma", 4, "right")):
    b.annotate(t, (x, dict(zip(h, r))[x]), xytext=(-8 if ha == "right" else 0, dy), textcoords="offset points", ha=ha)
b.set(xscale="log", ylim=(0, 14), xlabel="İki yüzdeki taşınım katsayısı [W/m²K]", ylabel="Sistemin doğrultma oranı", title="Dış direnç panelin kazancını örtebiliyor")
fig.savefig("grafik_6_anahtar_sinirlar.png"); plt.close(fig)

# 7) Yontemlerin karsilastirmasi
ad = ["Düz oktadekan + PMMA (bu çalışma, hesap)", "Çift FDM, Cottrill 2018 (deney)", "Çift FDM, Meng 2018 (makalenin bildirdiği)",
      "Çift FDM, Kommandur 2022 (makalenin bildirdiği)", "Temas anahtarı (bu çalışma, hesap)"]
R = [1.46, 2.6, 3.0, 3.5, c["temel"]["R"]]
fig, ax = plt.subplots(figsize=(8, 2.9))
ax.barh(ad[::-1], R[::-1], color=[TURUNCU if "bu çalışma" in x else "#b5b5b5" for x in ad[::-1]], height=.55)
for i, x in enumerate(R[::-1]): ax.text(x + .15, i, f"{x:.1f}".replace(".", ","), va="center")
ax.set(xlim=(0, 13.5), xlabel="Doğrultma oranı R", title="Doğrultma oranı: bu çalışma ve taranan literatür"); ax.tick_params(axis="y", length=0, labelcolor=INK)
fig.savefig("grafik_7_karsilastirma.png"); plt.close(fig)
