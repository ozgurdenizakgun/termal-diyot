"""Termal diyot cekirdek modeli: faz degistiren malzeme (FDM) + sabit iletkenlikli kati.

Yon tanimi (FDM = parafin, erirken k duser):
  ileri : FDM soguk tarafta -> kati, k yuksek
  geri  : FDM sicak tarafta -> sivi, k dusuk
Dogrultma orani R = q_ileri / q_geri.  Birimler SI, sicakliklar derece C.
Varsayimlar: kararli hal, yalniz iletim (sivida dogal tasinim yok), kayipsiz yan yuzeyler.
"""
from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.optimize import brentq


@dataclass
class Malzeme:
    k_soguk: float      # Tm altinda k [W/mK]
    k_sicak: float      # Tm ustunde k [W/mK]
    Tm: float = 0.0     # gecis merkezi [C]
    w: float = 1.0      # gecis genisligi [K] (dogrusal rampa)

    def k(self, T):
        s = np.clip((T - self.Tm) / self.w + 0.5, 0, 1)
        return self.k_soguk + (self.k_sicak - self.k_soguk) * s

    def dk(self, T):
        ic = np.abs(T - self.Tm) < self.w / 2
        return (self.k_sicak - self.k_soguk) / self.w * ic

    def K(self, T):
        """Kirchhoff integrali: Tm'den T'ye k dT (tam)."""
        z = T - self.Tm
        u = np.clip(z, -self.w / 2, self.w / 2)
        ort = (self.k_soguk + self.k_sicak) / 2
        egim = (self.k_sicak - self.k_soguk) / self.w
        return (ort * u + egim * u**2 / 2
                + self.k_soguk * np.minimum(z + self.w / 2, 0)
                + self.k_sicak * np.maximum(z - self.w / 2, 0))


# Oktadekan: Faden vd. 2019, Materials 12(18):2974, onerilen degerler (erime noktasinda).
# PMMA: tipik deger, kaynakla teyit edilmedi.
PARAFIN = Malzeme(0.334, 0.152, Tm=28.0, w=1.0)   # n-oktadekan
PMMA = Malzeme(0.19, 0.19)


def aki_1b(a, b, La, Lb, Ta, Tb, Rk=0.0):
    """a|b iki katmanli duvarda a'dan b'ye isi akisi [W/m2], yari analitik."""
    def q_a(Ti): return (a.K(Ta) - a.K(Ti)) / La
    def kapanis(Ti):
        q = q_a(Ti)
        return q - (b.K(Ti - q * Rk) - b.K(Tb)) / Lb
    lo, hi = sorted((Ta, Tb))
    return q_a(brentq(kapanis, lo, hi, xtol=1e-12))


def dogrultma_1b(fdm, kati, Lp, Lk, Tsicak, Tsoguk, Rk=0.0):
    qi = -aki_1b(fdm, kati, Lp, Lk, Tsoguk, Tsicak, Rk)
    qg = aki_1b(fdm, kati, Lp, Lk, Tsicak, Tsoguk, Rk)
    return qi / qg, qi, qg


class Model2B:
    """Sonlu hacim, Newton cozum ve eslenik (adjoint) turev.

    rho[iy, ix]: 1 = FDM, 0 = kati.  iy=0 FDM tarafindaki (alt) yuz.
    """
    def __init__(self, nx, ny, W, L, fdm, kati, Rk=0.0):
        self.nx, self.ny, self.W, self.L = nx, ny, W, L
        self.fdm, self.kati, self.Rk = fdm, kati, Rk
        hx, hy = W / nx, L / ny
        id_ = np.arange(nx * ny).reshape(ny, nx)
        self.a = np.r_[id_[:, :-1].ravel(), id_[:-1].ravel()]
        self.b = np.r_[id_[:, 1:].ravel(), id_[1:].ravel()]
        n_yatay = ny * (nx - 1)
        self.h = np.r_[np.full(n_yatay, hx), np.full(nx * (ny - 1), hy)]
        self.A = np.r_[np.full(n_yatay, hy), np.full(nx * (ny - 1), hx)]
        self.alt, self.ust = id_[0], id_[-1]
        self.hx, self.hy, self.N = hx, hy, nx * ny

    def _kur(self, T, rho, Talt, Tust):
        k = rho * self.fdm.k(T) + (1 - rho) * self.kati.k(T)
        dkT = rho * self.fdm.dk(T) + (1 - rho) * self.kati.dk(T)
        a, b, h = self.a, self.b, self.h
        temas = self.Rk * np.abs(rho[a] - rho[b])
        g = 1 / (h / 2 / k[a] + h / 2 / k[b] + temas)
        dT = T[a] - T[b]
        Q = self.A * g * dT
        Qa = self.A * dT * g**2 * h / 2 / k[a]**2     # dQ/dk_a
        Qb = self.A * dT * g**2 * h / 2 / k[b]**2
        F = np.bincount(a, Q, self.N) - np.bincount(b, Q, self.N)
        c = 2 * self.hx / self.hy
        F[self.alt] += c * k[self.alt] * (T[self.alt] - Talt)
        F[self.ust] += c * k[self.ust] * (T[self.ust] - Tust)
        Ja, Jb = self.A * g + Qa * dkT[a], -self.A * g + Qb * dkT[b]
        d = np.zeros(self.N)
        d[self.alt] = c * (k[self.alt] + dkT[self.alt] * (T[self.alt] - Talt))
        d[self.ust] = c * (k[self.ust] + dkT[self.ust] * (T[self.ust] - Tust))
        tum = np.arange(self.N)
        J = sp.csc_matrix((np.r_[Ja, Jb, -Ja, -Jb, d],
                           (np.r_[a, a, b, b, tum], np.r_[a, b, a, b, tum])),
                          shape=(self.N, self.N))
        return F, J, k, dkT, Qa, Qb, c

    def coz(self, rho2, Talt, Tust, turev=False):
        """Alt yuzden giren ortalama aki [W/m2]; istenirse d(aki)/d(rho)."""
        rho = np.asarray(rho2, float).ravel()
        y = (np.arange(self.ny) + .5) / self.ny
        T = np.repeat(Talt + (Tust - Talt) * y, self.nx)
        olcek = abs(Tust - Talt) * self.fdm.k_soguk * self.W / self.L
        for _ in range(200):
            F, J, k, dkT, Qa, Qb, c = self._kur(T, rho, Talt, Tust)
            norm = np.linalg.norm(F)
            if norm < 1e-10 * olcek:
                break
            adim = spla.spsolve(J, -F)
            s = 1.0
            while s > 1e-3:      # geri izlemeli Newton
                if np.linalg.norm(self._kur(T + s * adim, rho, Talt, Tust)[0]) < norm:
                    break
                s /= 2
            T = T + s * adim
        else:
            raise RuntimeError(f"Newton yakinsamadi, artik={norm:.2e}")
        q = c * np.sum(k[self.alt] * (Talt - T[self.alt])) / self.W
        self.T = T.reshape(self.ny, self.nx)
        if not turev:
            return q
        if self.Rk:
            raise NotImplementedError("turev yalniz Rk=0 icin")
        dkr = self.fdm.k(T) - self.kati.k(T)
        qT = np.zeros(self.N)
        qT[self.alt] = c * (dkT[self.alt] * (Talt - T[self.alt]) - k[self.alt]) / self.W
        lam = spla.spsolve(J.T.tocsc(), qT)
        dl = lam[self.a] - lam[self.b]
        Fk = np.bincount(self.a, Qa * dl, self.N) + np.bincount(self.b, Qb * dl, self.N)
        Fk[self.alt] += lam[self.alt] * c * (T[self.alt] - Talt)
        Fk[self.ust] += lam[self.ust] * c * (T[self.ust] - Tust)
        qk = np.zeros(self.N)
        qk[self.alt] = c * (Talt - T[self.alt]) / self.W
        return q, ((qk - Fk) * dkr).reshape(self.ny, self.nx)

    def dogrultma(self, rho, Tsicak, Tsoguk):
        qi = -self.coz(rho, Tsoguk, Tsicak)
        qg = self.coz(rho, Tsicak, Tsoguk)
        return qi / qg, qi, qg
