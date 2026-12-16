"""Temas anahtarinin zamana bagli cozumu: entalpi yontemi (gizli isi) + erimeyle hareket eden bosluk.

Senaryo: panel bir yonde kararli haldeyken yuz sicakliklari aniden yer degistirir.
Kutle korunumu icin hazne, kati yogunluguyla dolu kabul edilir. Cikti: sonuc_zaman.json
"""
import importlib, json, sys
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from termal_diyot import PARAFIN
A = importlib.import_module("5_temas_anahtari")

RHO, CP, LAT = 867.9, 2070.0, 236980.0      # oktadekan, Faden 2019 (cp: kati/sivi ortalamasi)
C_AL, C_PED = 2700 * 900.0, 2500 * 1000.0   # tipik degerler


class Zaman(A.Anahtar):
    def entalpi(s, T, Tm):
        f = np.clip((T - Tm) / PARAFIN.w + .5, 0, 1)
        C0 = np.where(s.par, RHO * CP, np.where(s.k0 == A.K_PED, C_PED, C_AL))
        return C0 * T + np.where(s.par, RHO * LAT * f, 0), f

    def T_den(s, H, Tm):
        """H(T) tersinin acik ifadesi (parcali dogrusal)."""
        C0 = np.where(s.par, RHO * CP, np.where(s.k0 == A.K_PED, C_PED, C_AL))
        T = H / C0
        T1, T2 = Tm - PARAFIN.w / 2, Tm + PARAFIN.w / 2
        H1, H2 = C0 * T1, C0 * T2 + RHO * LAT
        ara = s.par & (H > H1) & (H < H2); ust = s.par & (H >= H2)
        T = np.where(ara, T1 + (H - H1) * PARAFIN.w / (H2 - H1), T)
        return np.where(ust, (H - RHO * LAT) / C0, T)

    def yuru(s, T0, TA, TB, dt, sure, Tm=28.0, sabit_bosluk=None, h_dis=None):
        N = s.nx * s.ny; V = s.hx * s.hy
        C0 = np.where(s.par, RHO * CP, np.where(s.k0 == A.K_PED, C_PED, C_AL))
        T = T0.ravel().copy(); H, f = s.entalpi(T, Tm); H0 = H.sum() * V
        kayit = []; E = 0.0; ij = np.arange(N)
        for n in range(int(round(sure / dt))):
            Hn = H.copy()
            # iletkenlik ve bosluk adim basindaki durumdan (yari ortuk), entalpi tam ortuk
            fp = np.clip((T - Tm) / PARAFIN.w + .5, 0, 1)
            phi = fp[s.par].mean()
            g = max(s.g0 - s.gen * s.hacim * phi, 0) if sabit_bosluk is None else sabit_bosluk
            k = np.where(s.par, .334 + (.152 - .334) * fp, s.k0)
            G = s.A / (s.h / 2 / k[s.a] + s.h / 2 / k[s.b] + s.Rbosluk(g) * s.by)
            # yuz iletkenligi; h_dis verilirse TA/TB akiskan sicakligidir
            Ub = lambda i: s.hx / (s.hy / 2 / k[i] + (1 / h_dis if h_dis else 0))
            for it in range(300):
                fp = np.clip((T - Tm) / PARAFIN.w + .5, 0, 1)
                # gorunur isi kapasitesi
                Cg = np.where(s.par & (fp > 0) & (fp < 1), C0 + RHO * LAT / PARAFIN.w, C0)
                d = np.bincount(s.a, G, N) + np.bincount(s.b, G, N) + Cg * V / dt
                r = (Cg * T - H + Hn) * V / dt
                d[s.alt] += Ub(s.alt); r[s.alt] += Ub(s.alt) * TA
                d[s.ust] += Ub(s.ust); r[s.ust] += Ub(s.ust) * TB
                M = sp.csc_matrix((np.r_[d, -G, -G], (np.r_[ij, s.a, s.b], np.r_[ij, s.b, s.a])), (N, N))
                Y = spla.spsolve(M, r)
                Hy = H + (1 if it < 40 else .5) * Cg * (Y - T); Ty = s.T_den(Hy, Tm)
                fark = np.abs(Hy - H).max() / (RHO * LAT); H, T = Hy, Ty
                if fark < 1e-6: break
            else:
                raise RuntimeError(f"t={n*dt:.1f}s yakinsamadi, fark={fark:.1e}")
            phi = np.clip((T - Tm) / PARAFIN.w + .5, 0, 1)[s.par].mean()
            qA = np.sum(Ub(s.alt) * (TA - T[s.alt])) / s.W
            qB = np.sum(Ub(s.ust) * (T[s.ust] - TB)) / s.W
            E += (qA - qB) * s.W * dt
            kayit.append(((n + 1) * dt, phi, g * 1e3, qA, qB))
        s.son = T.reshape(s.ny, s.nx)
        s.enerji_hatasi = abs(E - (H.sum() * V - H0)) / max(abs(E), 1e-12)
        return np.array(kayit)


def senaryo(dt=.5, Tdonma=28.0, sure=(400, 600), **kw):
    s = Zaman(**{**dict(nx=16, hy=.25e-3), **kw})
    s.coz(20, 40, s.g0); T_geri = s.T.copy()
    qi, _ = s.coz(40, 20, 0.0); T_ileri = s.T.copy(); qi -= s.kacak * 20
    qg, _ = s.coz(20, 40, s.g0); qg = abs(qg) - s.kacak * 20
    a = s.yuru(T_geri, 40, 20, dt, sure[0]); e1 = s.enerji_hatasi
    b = s.yuru(T_ileri, 20, 40, dt, sure[1], Tm=Tdonma); e2 = s.enerji_hatasi
    def ilk(k, kosul): i = np.argmax(kosul); return float(k[i, 0]) if kosul.any() else None
    def kalici(k, kosul): i = len(k) - np.argmin(kosul[::-1]) if not kosul.all() else 0; return float(k[i, 0]) if i < len(k) else None
    o = dict(kapanma=ilk(a, a[:, 2] <= 1e-6), ileri90=kalici(a, a[:, 4] >= .9 * qi),
             acilma_bas=ilk(b, b[:, 2] > 1e-6), acilma90=ilk(b, b[:, 2] >= .9 * s.g0 * 1e3),
             geri2x=ilk(b, np.abs(b[:, 4]) <= 2 * qg), enerji=(e1, e2), ileri=a.tolist(), geri=b.tolist())
    # yarim cevrim suresine gore etkin oran: B yuzunden gecen net isilarin orani + kenar kacagi
    Qi = np.cumsum(a[:, 4]) * dt + 20 * a[:, 0] * s.kacak; Qg = np.cumsum(-b[:, 4]) * dt + 20 * b[:, 0] * s.kacak
    o["etkin"] = []
    for t in (30, 60, 120, 300, 600, 1800, 3600, 14400):
        def top(Q, K, q): return Q[min(int(t / dt), len(Q)) - 1] + max(t - K[-1, 0], 0) * q
        o["etkin"].append((t, top(Qi, a, qi + 20 * s.kacak) / top(Qg, b, qg + 20 * s.kacak)))
    return o


if __name__ == "__main__":
    c = {}
    def yaz(ad, o):
        print(f"{ad:26s} kapanma={o['kapanma']} s, ileri aki %90={o['ileri90']} s | acilma baslar={o['acilma_bas']} s, %90 acik={o['acilma90']} s, "
              f"geri aki<2x={o['geri2x']} s | enerji hata {o['enerji'][0]:.1e} {o['enerji'][1]:.1e}", flush=True); return o
    print("zaman adimi / ag:")
    for dt in (1, .5, .25): yaz(f"  dt={dt}", senaryo(dt))
    yaz("  ince ag hy=.125 nx=32", senaryo(.5, hy=.125e-3, nx=32))
    c["temel"] = yaz("temel", senaryo(.5))
    print("etkin R (yarim cevrim [s]):", [(t, round(r, 2)) for t, r in c["temel"]["etkin"]])
    c["kanat"] = [dict(x=a, **yaz(f"  aralik={a} mm", senaryo(.5, aralik=a * 1e-3, kanat=a * 1e-3, sure=(900, 1500)))) for a in (.25, .5, 1)]
    c["asiri"] = [dict(x=d, **yaz(f"  donma {28-d} C", senaryo(.5, Tdonma=28 - d, sure=(400, 2000)))) for d in (0, 2, 4)]
    # sivi sogutmali yuzler (h=2000): baslangic, ayni sinir kosuluyla kararli hale getirilir
    s = Zaman(nx=16, hy=.25e-3)
    k0 = s.yuru(np.full((s.ny, s.nx), 22.0), 20, 40, 1.0, 600, h_dis=2000); T1 = s.son.copy()
    ki = s.yuru(T1, 40, 20, .5, 600, h_dis=2000); T2 = s.son.copy()
    kg = s.yuru(T2, 20, 40, .5, 900, h_dis=2000)
    kap = float(ki[np.argmax(ki[:, 2] <= 1e-6), 0]) if (ki[:, 2] <= 1e-6).any() else None
    ac = float(kg[np.argmax(kg[:, 2] >= .36), 0]) if (kg[:, 2] >= .36).any() else None
    c["sivi"] = dict(kapanma=kap, acilma90=ac, qi=ki[-1, 4], qg=-kg[-1, 4], R=(ki[-1, 4] + 20) / (20 - kg[-1, 4]))
    print("sivi sogutma h=2000:", c["sivi"])
    # ANSYS kiyasi: bosluk sabit tutulur
    s.coz(20, 40, s.g0); e = s.yuru(s.T.copy(), 40, 20, .25, 60, sabit_bosluk=s.g0)
    s.coz(40, 20, 0.0); d = s.yuru(s.T.copy(), 20, 40, .25, 60, sabit_bosluk=0.0)
    c["kiyas"] = dict(t=e[:, 0].tolist(), erime=e[:, 1].tolist(), donma=d[:, 1].tolist())
    print("kiyas t, erime, donma:", [(t, round(e[int(t * 4) - 1, 1], 3), round(d[int(t * 4) - 1, 1], 3)) for t in (5, 10, 15, 20, 30, 40, 60)])
    for L in ("kanat", "asiri"):
        for o in c[L]: o.pop("ileri"); o.pop("geri")
    json.dump(c, open("sonuc_zaman.json", "w"))
