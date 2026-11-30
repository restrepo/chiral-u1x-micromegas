"""Decoupling of the dark sector from the SM by inverse decay and off-shell scattering.

The dark sector stays in contact with the SM while Gamma_ID + Gamma_I,off > H, with
both rates per SM fermion of Q_Y = 1, as in Appendices A and B of the draft:

* Gamma_ID: inverse decay with the factors of Fig. 1 of arXiv:2506.04718 (the same
  as analyze.py), so that without scattering T_dec is the T1 of the paper;
* Gamma_I,off: f fbar -> Z'* -> nu_D nubar_D, the exact Maxwell-Boltzmann average
  (Gondolo-Gelmini) minus its resonant part Gamma_ID BR(Z' -> nu_D nubar_D), which is
  inverse decay already counted.  It scales as eps^2 g_X^2 Q_X^2 M_Z' f(M_Z'/T), with
  Q_X^2 = 100 for nu_D; f is tabulated once in x = M_Z'/T.

T_dec(M, eps, gX) is the lowest temperature at which the total rate exceeds H, so
Delta N_eff = (10.75/g*s(T_dec))^(4/3).

Usage as a script: python decoupling.py DHS.thg  (prints a comparison table)
"""
import sys

import numpy as np
from scipy import integrate
from scipy.optimize import brentq
from scipy.special import k1, zeta

MP, GSTAR, GY = 2.435e18, 106.75, 0.357
ALPHA_Y = GY**2 / (4 * np.pi)
QX2 = 100.0
NF = 3 * zeta(3) / (2 * np.pi**2)     # n_f,eq/T^3, g_f = 2


def hubble(T):
    return np.sqrt(np.pi**2 * GSTAR / 90) * T**2 / MP


def gamma_id(T, M, eps):
    x = M / T
    g0 = ALPHA_Y * eps**2 * M / 6
    return np.where(x < 1, 0.4636 * g0 * x, 1.076 * g0 * x**1.5 * np.exp(-np.minimum(x, 700)))


def _offshell_unit(x, gX_ref=0.01):
    """Off-shell scattering rate for M = 1, eps = 1, g_X = 1, Q_X^2 = 1 at T = 1/x."""
    M, T = 1.0, 1.0 / x
    G = gX_ref**2 * QX2 * M / (24 * np.pi)          # width into nu_D at the reference g_X
    gf2, gp2 = GY**2, 1.0
    sig = lambda s: gf2 * gp2 / (12 * np.pi) * s / ((s - M * M)**2 + (M * G)**2)
    f = lambda s: 2 * s * sig(s) * np.sqrt(s) * k1(np.sqrt(s) / T)
    smax = (M + 80 * T)**2 if T < M / 4 else 600 * T * T
    edges = [0.0] + [p for p in (M * M - 50 * M * G, M * M, M * M + 50 * M * G) if 0 < p < smax] + [smax]
    I = sum(integrate.quad(f, a, b, limit=400, epsabs=0)[0] for a, b in zip(edges[:-1], edges[1:]))
    exact = T / (64 * np.pi**4) * I / (NF * T**3)
    res = 3 * M * M * T * (gf2 * M / (24 * np.pi)) * k1(M / T) / (2 * np.pi**2) / (NF * T**3)
    return max(exact - res, 0.0)


# table of f(x) = Gamma_I,off / (eps^2 g_X^2 Q_X^2 M) on a log grid of x = M/T
_X = np.logspace(-2, np.log10(400), 200)
_F = np.array([_offshell_unit(x) for x in _X])
_F = np.where(_F > 0, _F, np.nan)
_ok = np.isfinite(_F)


def gamma_i_off(T, M, eps, gX):
    x = M / np.asarray(T, float)
    X, lF = np.log(_X[_ok]), np.log(_F[_ok])
    lf = np.interp(np.log(x), X, lF)
    # beyond the table (T < M/400) the contact limit Gamma ~ T^5/M^4, i.e. f ~ x^-5,
    # which the table already follows at its end
    lf = np.where(np.log(x) > X[-1], lF[-1] - 5 * (np.log(x) - X[-1]), lf)
    return eps**2 * gX**2 * QX2 * M * np.exp(lf)


def T_dec(M, eps, gX, scattering=True):
    """Lowest T with Gamma_ID (+ Gamma_I,off) > H; nan if never thermalized."""
    Ts = np.logspace(np.log10(M / 1e5), np.log10(M * 5), 1200)
    r = gamma_id(Ts, M, eps) + (gamma_i_off(Ts, M, eps, gX) if scattering else 0)
    above = r > hubble(Ts)
    if not above.any():
        return np.nan
    i = np.argmax(above)
    if i == 0:
        return Ts[0]
    g = lambda T: np.log(gamma_id(T, M, eps) + (gamma_i_off(T, M, eps, gX) if scattering else 0)) - np.log(hubble(T))
    return brentq(g, Ts[i - 1], Ts[i])


if __name__ == "__main__":
    d = np.loadtxt(sys.argv[1]); d = d[d[:, 0] > 0][::-1]
    hs = lambda T: np.interp(np.log(T), np.log(d[:, 0]), d[:, 1])
    dn = lambda T: (10.75 / hs(T))**(4 / 3)
    print("M_Zp   eps     g_X    T1(ID)  T_dec   dN(ID)  dN(dec)")
    for M, e, g in ((30, 1e-3, 1e-2), (30, 1e-3, 1e-3), (5, 1e-3, 1e-3), (10, 1e-6, 1e-2),
                    (100, 6e-5, 0.06), (30, 5e-6, 0.02)):
        t1, td = T_dec(M, e, g, False), T_dec(M, e, g)
        print(f"{M:4g} {e:7.1e} {g:6.3g}  {t1:6.3g}  {td:6.3g}  {dn(t1):.3f}   {dn(td):.3f}")
