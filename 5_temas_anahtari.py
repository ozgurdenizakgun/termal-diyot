"""Parafin genlesmesiyle calisan temas anahtarli termal diyot (2B birim hucre).

Katmanlar (alttan uste):  A yuzu | Al taban 2 mm + kanatlar | oktadekan haznesi H |
  Al kapak 1 mm (karsi kanatlar) | BOSLUK (acik/kapali) | ped | Al plaka 1 mm | B yuzu
Ileri: A sicak -> oktadekan erir, hacmi artar, kapak yukselir, bosluk kapanir.
Geri : A soguk -> oktadekan kati, bosluk acik.
Bosluk, erime oraniyla kendi icinde tutarli cozulur; birden cok denge (kilitlenme) aranir.

Varsayimlar: kararli hal; siviyla yalniz iletim; kapak hareketi kanat ortusmesini degistirmez
(strok / kanat boyu < %8); hazne tam dolu ve sizdirmaz; kapak dik kalir; histerezis/asiri soguma yok.
"""
import json
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from termal_diyot import PARAFIN

K_AL, K_HAVA, K_PED = 167.0, 0.026, 3.0          # tipik degerler
GEN = 867.9 / 776.8 - 1                           # %11.7, Faden 2019 yogunluklarindan
GEN_DUSUK = 846.2 / 776.8 - 1                     # %8.9, kati yogunlugu %95 alt siniri
SIGMA = 5.67e-8


class Anahtar:
    def __init__(s, aralik=.5e-3, kanat=.5e-3, H=10e-3, ortusme=8e-3, ped=2e-3, bosluk=.40e-3,
                 Rtemas=1e-4, kacak=1.0, gen=GEN, gaz=K_HAVA, eps=.05, nx=16, hy=.125e-3, kanatli=True):
        s.H, s.g0, s.Rt, s.kacak, s.gen, s.gaz = H, bosluk, Rtemas, kacak, gen, gaz
        s.hrad = 4 * SIGMA * 303.0**3 / (2 / eps - 1)
        W = aralik + kanat; s.W = W                # yarim periyot: simetri duzlemleri kanat ortalari
        tab, kap, pla = 2e-3, 1e-3, 1e-3
        L = tab + H + kap + ped + pla
        ny = round(L / hy); hx = W / nx
        s.nx, s.ny, s.hx, s.hy = nx, ny, hx, hy
        y = (np.arange(ny) + .5) * hy; x = (np.arange(nx) + .5) * hx
        X, Y = np.meshgrid(x, y)
        k = np.full((ny, nx), K_AL)
        haz = (Y > tab) & (Y < tab + H)
        par = haz.copy()
        if kanatli:
            pay = (H - ortusme) / 2                # kanat ucu ile karsi yuz arasi
            par &= ~((X < kanat / 2) & (Y < tab + H - pay))
            par &= ~((X > W - kanat / 2) & (Y > tab + pay))
        k[(Y > tab + H + kap) & (Y < tab + H + kap + ped)] = K_PED
        s.par, s.k0 = par.ravel(), k.ravel()
        s.hacim = par.mean() * L                   # oktadekan hacmi / panel alani [m]
        s.iy_b = round((tab + H + kap) / hy)       # bosluk yuzunun ustundeki ilk satir
        i = np.arange(nx * ny).reshape(ny, nx)
        s.a = np.r_[i[:, :-1].ravel(), i[:-1].ravel()]
        s.b = np.r_[i[:, 1:].ravel(), i[1:].ravel()]
        nh = ny * (nx - 1)
        s.h = np.r_[np.full(nh, hx), np.full(nx * (ny - 1), hy)]
        s.A = np.r_[np.full(nh, hy), np.full(nx * (ny - 1), hx)]
        s.by = np.zeros(len(s.a), bool); s.by[nh + (s.iy_b - 1) * nx: nh + s.iy_b * nx] = True
        s.alt, s.ust = i[0], i[-1]

    def Rbosluk(s, g):
        """g=0: yalniz temas direnci; g>0: gaz iletimi + isinim (surekli gecis)."""
        return 1 / (s.gaz / (g + s.gaz * s.Rt) + s.hrad) if s.gaz else (s.Rt if g <= 1e-7 else 1 / s.hrad)

    def coz(s, TA, TB, g):
        """Verilen boslukta aki [W/m2, A->B] ve erimis oktadekan orani."""
        N = s.nx * s.ny; T = np.linspace(TA, TB, s.ny).repeat(s.nx)
        Rg = s.Rbosluk(g) * s.by
        for it in range(200):
            k = np.where(s.par, PARAFIN.k(T), s.k0)
            G = s.A / (s.h / 2 / k[s.a] + s.h / 2 / k[s.b] + Rg)
            c = 2 * s.hx / s.hy
            d = np.bincount(s.a, G, N) + np.bincount(s.b, G, N)
            d[s.alt] += c * k[s.alt]; d[s.ust] += c * k[s.ust]
            r = np.zeros(N); r[s.alt] = c * k[s.alt] * TA; r[s.ust] += c * k[s.ust] * TB
            M = sp.csc_matrix((np.r_[d, -G, -G], (np.r_[np.arange(N), s.a, s.b], np.r_[np.arange(N), s.b, s.a])), (N, N))
            Y = spla.spsolve(M, r)
            fark = np.abs(Y - T).max(); T = T + (.7 if it > 20 else 1) * (Y - T)
            if fark < 1e-7: break
        else:
            raise RuntimeError("Picard yakinsamadi")
        q = c * np.sum(k[s.alt] * (TA - T[s.alt])) / s.W + s.kacak * (TA - TB)
        f = np.clip((T[s.par] - PARAFIN.Tm) / PARAFIN.w + .5, 0, 1).mean() if s.par.any() else 0
        s.T = T.reshape(s.ny, s.nx)
        return q, f

    def istenen(s, TA, TB, g):
        return max(s.g0 - s.gen * s.hacim * s.coz(TA, TB, g)[1], 0.0)

    def denge(s, TA, TB, kapalidan):
        """Baslangic durumundan (kapali/acik) ulasilan denge boslugu."""
        g = 0.0 if kapalidan else s.g0
        # monoton yurume: istenen(g) - g isaret degisimini bul, sonra ikiye bol
        ag = np.linspace(0, s.g0, 9); ag = ag if kapalidan else ag[::-1]
        onceki = ag[0]; e0 = s.istenen(TA, TB, onceki) - onceki
        if abs(e0) < 1e-9: return onceki
        for g in ag[1:]:
            e = s.istenen(TA, TB, g) - g
            if e * e0 <= 0:
                a, b = onceki, g
                for _ in range(22):
                    m = (a + b) / 2; em = s.istenen(TA, TB, m) - m
                    if em * e0 > 0: a = m
                    else: b = m
                return (a + b) / 2
            onceki, e0 = g, e
        return ag[-1]

    def diyot(s, Ts=40.0, Tc=20.0):
        o = {}
        for ad, TA, TB in (("ileri", Ts, Tc), ("geri", Tc, Ts)):
            for bas, kap in (("acik", False), ("kapali", True)):
                g = s.denge(TA, TB, kap); q, f = s.coz(TA, TB, g)
                o[f"{ad}_{bas}"] = dict(g_mm=g * 1e3, q=abs(q), erime=f)
        # tasarim degeri: en kotu yol (ileride en dusuk, geride en yuksek aki)
        qi = min(o["ileri_acik"]["q"], o["ileri_kapali"]["q"]); qg = max(o["geri_acik"]["q"], o["geri_kapali"]["q"])
        o.update(R=qi / qg, qi=qi, qg=qg, kilitlenme=o["geri_kapali"]["g_mm"] < o["geri_acik"]["g_mm"] - .01)
        return o


def yaz(ad, o):
    print(f"{ad:34s} R={o['R']:7.2f} qi={o['qi']:8.0f} qg={o['qg']:7.1f} | ileri g={o['ileri_acik']['g_mm']:.3f}/{o['ileri_kapali']['g_mm']:.3f} "
          f"erime={o['ileri_acik']['erime']:.2f} | geri g={o['geri_acik']['g_mm']:.3f}/{o['geri_kapali']['g_mm']:.3f} kilit={o['kilitlenme']}", flush=True)
    return dict(ad=ad, **o)


if __name__ == "__main__":
    c = {}
    t = Anahtar(); print(f"oktadekan {t.hacim*1e3:.2f} mm esdeger; strok {GEN*t.hacim*1e3:.3f} mm (dusuk {GEN_DUSUK*t.hacim*1e3:.3f}), bosluk {t.g0*1e3:.2f} mm")
    print("ag:");  c["ag"] = [yaz(f"  nx={n} hy={h}", Anahtar(nx=n, hy=h * 1e-3).diyot()) for n, h in ((8, .25), (16, .125), (32, .0625))]
    c["temel"] = yaz("temel", Anahtar().diyot())
    print("ped kalinligi:"); c["ped"] = [dict(x=p, **yaz(f"  ped={p} mm", Anahtar(ped=p * 1e-3).diyot())) for p in (0.5, 1, 1.5, 2, 3, 4)]
    print("kanat araligi (=kanat kalinligi):")
    c["kanat"] = [dict(x=a, **yaz(f"  aralik={a} mm", Anahtar(aralik=a * 1e-3, kanat=a * 1e-3).diyot())) for a in (.25, .5, 1, 2)]
    c["duz"] = yaz("  kanatsiz (duz) hazne 5.5 mm", Anahtar(H=5.5e-3, kanatli=False).diyot())
    print("temas direnci:"); c["temas"] = [dict(x=r, **yaz(f"  Rt={r:g}", Anahtar(Rtemas=r).diyot())) for r in (2e-5, 1e-4, 3e-4, 1e-3)]
    print("genlesme:"); c["gen"] = [dict(x=e, **yaz(f"  gen=%{100*e:.1f}", Anahtar(gen=e).diyot())) for e in (.06, .07, GEN_DUSUK, GEN)]
    print("kenar kacagi:"); c["kacak"] = [dict(x=h, **yaz(f"  kacak={h} W/m2K", Anahtar(kacak=h).diyot())) for h in (0, 1, 5, 20)]
    print("sicaklik penceresi:"); c["pencere"] = [dict(x=a, **yaz(f"  {a}-{a+20} C", Anahtar().diyot(a + 20, a))) for a in (10, 12, 14, 16, 18, 20, 22, 24, 26)]
    print("vakum:"); c["vakum"] = [dict(x=h, **yaz(f"  vakum kacak={h}", Anahtar(gaz=0, kacak=h).diyot())) for h in (1, 5, 20)]
    b = c["temel"]; Ri, Rg = 20 / b["qi"], 20 / b["qg"]
    c["dis"] = [(h, (Rg + 2 / h) / (Ri + 2 / h)) for h in (5, 10, 25, 100, 500, 2000, 10000)]
    print("dis yuzey tasinimiyla sistem orani (yaklasik, panel direncleri sabit):", [(h, round(r, 2)) for h, r in c["dis"]])
    json.dump(c, open("sonuc_anahtar.json", "w"), default=lambda v: v.item())
