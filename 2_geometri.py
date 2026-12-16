"""Arayuz geometrisi: duz / parmakli / fraktal karsilastirmasi + topoloji optimizasyonu.
Cikti: sonuc_geometri.json"""
import json, time
import numpy as np
from scipy.optimize import minimize
from termal_diyot import *

dT, L, W = 20.0, 9.2e-3, 4e-3
NX, NY = 32, 72
SINIR = (PARAFIN.k_soguk / PARAFIN.k_sicak) ** .5
x = (np.arange(NX) + .5) / NX


def kare(x, n): return np.where(np.floor(2 * n * x + .5) % 2 == 0, 1.0, -1.0)
def ucgen(x): return 4 * np.abs(x - .5) - 1

SEKIL = {  # sifir ortalamali, genligi 1'e olcekli arayuz profilleri
    "duz": 0 * x,
    "ucgen dis": ucgen(x),
    "parmak": kare(x, 1),
    "fraktal (2 seviye)": (kare(x, 1) + .5 * kare(x, 4)) / 1.5,
    "fraktal (3 seviye)": (kare(x, 1) + .5 * kare(x, 4) + .25 * kare(x, 8)) / 1.75,
}

def yogunluk(sekil, f, genlik):
    """Parafin hacim orani ~f; arayuz hucresi kesirli degil, kesirli satirda karisim."""
    y = np.arange(NY)[:, None]
    return np.clip((f + genlik * SEKIL[sekil]) * NY - y, 0, 1)

def en_iyi(sekil, genlik, Rk=0.0):
    """Her geometri icin hacim orani ve sicaklik yeniden optimize edilir (adil kiyas)."""
    m = Model2B(NX, NY, W, L, PARAFIN, PMMA)
    m.Rk = Rk
    def f(p):
        if not genlik + .03 < p[0] < .97 - genlik: return 0
        return -m.dogrultma(yogunluk(sekil, p[0], genlik), 28 + (1 - p[1]) * dT, 28 - p[1] * dT)[0]
    s = minimize(f, [.55, .39], method="Nelder-Mead",
                 options=dict(xatol=2e-3, fatol=1e-4, maxiter=60, initial_simplex=[[.55, .39], [.6, .39], [.55, .45]]))
    r = m.dogrultma(yogunluk(sekil, s.x[0], genlik), 28 + (1 - s.x[1]) * dT, 28 - s.x[1] * dT)
    return dict(R=r[0], qi=r[1], qg=r[2], f=s.x[0], Tc=28 - s.x[1] * dT)

cikti = {"sinir": SINIR, "sekiller": []}
print(f"ust sinir sqrt(r) = {SINIR:.4f}")
for ad in SEKIL:
    for g in ([0] if ad == "duz" else [.05, .1, .2, .3]):
        t = time.time(); r = en_iyi(ad, g)
        cikti["sekiller"].append(dict(ad=ad, genlik=g, **r))
        print(f"{ad:20s} genlik/L={g:.2f} R={r['R']:.4f} qi={r['qi']:.0f} qg={r['qg']:.0f} f={r['f']:.3f} Tc={r['Tc']:.2f} ({time.time()-t:.0f}s)", flush=True)

# --- Topoloji optimizasyonu: max ln(qi/qg), her hucre serbest ---
def topoloji(rho, kati, iters=150):
    ny, nx = rho.shape
    m = Model2B(nx, ny, W, L, PARAFIN, kati)
    Tc = 19.95; Ts = Tc + dT
    def J(r):
        qi, gi = m.coz(r, Tc, Ts, True); qg, gg = m.coz(r, Ts, Tc, True)
        return np.log(-qi) - np.log(qg), gi / qi - gg / qg, -qi
    deger, g, qi = J(rho); gec = [np.exp(deger)]; adim = .2
    for _ in range(iters):
        yeni = np.clip(rho + adim * g / np.abs(g).max(), 0, 1)
        d, gy, q = J(yeni)
        if d > deger: rho, deger, g, qi = yeni, d, gy, q; adim = min(adim * 1.3, 1)
        else: adim /= 2
        gec.append(np.exp(deger))
        if adim < 1e-5: break
    return rho, gec, qi

rng = np.random.default_rng(1)
nx, ny = 20, 46
baslangic = {
    "rastgele-1": rng.uniform(0, 1, (ny, nx)),
    "rastgele-2": rng.uniform(.2, .8, (ny, nx)),
    "homojen+gurultu": .5 + rng.normal(0, .02, (ny, nx)),
    "parmakli": np.array([[float(y < ny * (.55 + (.25 if c < nx // 2 else -.25))) for c in range(nx)] for y in range(ny)]),
}
cikti["topoloji"] = []
for kk in (0.19, 1.0, 10.0):
    for ad, r0 in baslangic.items():
        rho, gec, qi = topoloji(r0.copy(), Malzeme(kk, kk))
        ara = np.mean((rho > .05) & (rho < .95))
        dalga = np.std(rho, axis=1).mean()
        print(f"topoloji k_kati={kk:5} {ad:16s}: R {gec[0]:.3f} -> {gec[-1]:.4f}  qi={qi:.0f} ara yogunluk %{100*ara:.0f} yanal degisim={dalga:.3f}", flush=True)
        cikti["topoloji"].append(dict(k=kk, ad=ad, gecmis=gec, rho0=r0.tolist(), rho=rho.tolist(), qi=qi))
json.dump(cikti, open("sonuc_geometri.json", "w"))
