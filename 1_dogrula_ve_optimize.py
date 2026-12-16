"""1B dogrulama + kalinlik/sicaklik optimizasyonu. Cikti: sonuc_1b.json"""
import json
import numpy as np
from scipy.optimize import minimize
from termal_diyot import *

cikti = {}
dT, Lp = 20.0, 5e-3

# --- 1. Sonlu hacim ile yari analitik cozumun farki (3 ag) ---
Ts, Tc, Lk = 40.0, 20.0, 4e-3
R, qi, qg = dogrultma_1b(PARAFIN, PMMA, Lp, Lk, Ts, Tc)
print(f"analitik: R={R:.5f} qi={qi:.3f} qg={qg:.3f}")
for ny in (18, 36, 72, 144):
    m = Model2B(2, ny, 1e-3, Lp + Lk, PARAFIN, PMMA)
    rho = np.zeros((ny, 2)); rho[:ny * 5 // 9] = 1
    r = m.dogrultma(rho, Ts, Tc)
    print(f"  ny={ny:4d} R={r[0]:.5f} hata qi %{100*(r[1]/qi-1):+.4f} qg %{100*(r[2]/qg-1):+.4f}")
# k sabitken dogrultma olmamali
sabit = Malzeme(0.3, 0.3)
print("sabit k kontrolu R =", dogrultma_1b(sabit, PMMA, Lp, Lk, Ts, Tc)[0])

# --- 2. Turev kontrolu ---
rng = np.random.default_rng(0)
m = Model2B(6, 12, 4e-3, 9e-3, PARAFIN, PMMA)
rho = rng.uniform(.2, .8, (12, 6)); yon = rng.normal(size=rho.shape)
_, g = m.coz(rho, Ts, Tc, turev=True)
e = 1e-5
sf = (m.coz(rho + e * yon, Ts, Tc) - m.coz(rho - e * yon, Ts, Tc)) / (2 * e)
print(f"eslenik turev {np.sum(g*yon):.6f}  sonlu fark {sf:.6f}")

# --- 3. Kalinlik orani ve sicaklik konumu optimizasyonu ---
def optimum(fdm, kati, dT, Lp):
    def f(p):
        Lk, Tc = np.exp(p[0]) * Lp, fdm.Tm - p[1] * dT
        if not .02 < p[1] < .98: return 1.0
        return -dogrultma_1b(fdm, kati, Lp, Lk, Tc + dT, Tc)[0]
    s = min((minimize(f, [a, b], method="Nelder-Mead", options=dict(xatol=1e-6, fatol=1e-10))
             for a in (-1.5, 0, 1) for b in (.3, .5, .7)), key=lambda s: s.fun)
    return -s.fun, np.exp(s.x[0]) * Lp, fdm.Tm - s.x[1] * dT

print("\nr = k orani; teori: R_max = sqrt(r)")
tablo = []
for r in (1.5, 2, 2.2, 3, 5, 10, 30, 100):
    f = Malzeme(.358, .358 / r, 28, 1e-3)
    Rm = optimum(f, PMMA, dT, Lp)[0]
    tablo.append((r, Rm)); print(f"  r={r:6.2f} sayisal={Rm:.4f} sqrt(r)={r**.5:.4f}")
cikti["sqrt_yasasi"] = tablo

Rm, Lk, Tc = optimum(PARAFIN, PMMA, dT, Lp)
_, qi, qg = dogrultma_1b(PARAFIN, PMMA, Lp, Lk, Tc + dT, Tc)
print(f"\nOPTIMUM (parafin 5 mm, dT=20): PMMA={Lk*1e3:.2f} mm, Tsoguk={Tc:.2f}, Tsicak={Tc+dT:.2f}")
print(f"  R={Rm:.4f} qi={qi:.1f} qg={qg:.1f} W/m2")
cikti["optimum"] = dict(R=Rm, Lk_mm=Lk * 1e3, Tc=Tc, qi=qi, qg=qg)

# yapilabilir nokta: 4 mm PMMA, 20/40 C
for L_, a, b in ((4e-3, 40, 20), (4e-3, 38, 18), (4e-3, 42, 22), (4e-3, 45, 15), (3e-3, 40, 20), (5e-3, 40, 20)):
    x = dogrultma_1b(PARAFIN, PMMA, Lp, L_, a, b)
    print(f"  PMMA {L_*1e3:.0f} mm, {b}-{a} C: R={x[0]:.3f} qi={x[1]:.0f} qg={x[2]:.0f}")
for rk in (0, 1e-3, 5e-3, 1e-2):
    print(f"  temas direnci {rk:g}: R={dogrultma_1b(PARAFIN, PMMA, Lp, 4e-3, 40, 20, rk)[0]:.3f}")

# harita
Lks = np.linspace(.5e-3, 12e-3, 93); Tcs = np.linspace(9, 27.5, 75)
cikti["harita"] = dict(Lk_mm=(Lks * 1e3).tolist(), Tc=Tcs.tolist(),
    R=[[dogrultma_1b(PARAFIN, PMMA, Lp, l, t + dT, t)[0] for l in Lks] for t in Tcs])

# VO2 (Tm~68 C, k ~3.5 -> ~5.5, yaklasik): isinirken k artar, yon ters
vo2 = Malzeme(3.5, 5.6, 68, 1.0)
# simetri: R_max yalniz k oranina bagli
print(f"VO2 + sabit kati icin ust sinir ~ {(5.6/3.5)**.5:.2f}")
json.dump(cikti, open("sonuc_1b.json", "w"))
