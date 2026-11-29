"""Dark kinetic decoupling T2 (Eq. (28) of arXiv:2506.04718 with the full rate
of the companion notes): Gamma = kappa*alpha_X^2*Qi^2*sum_j Qj^2*T_DS^5/MZp^4,
T_DS = xi*T, xi = (g*s(T)/g*s(T1))^(1/3), H with g*(T) of Drees-Hajkarim-Schmitz.
Usage: python T2.py DHS.thg"""
import sys
import numpy as np
from scipy.optimize import brentq
from scipy.special import zeta

d = np.loadtxt(sys.argv[1]); d = d[d[:, 0] > 0][::-1]
lt = np.log(d[:, 0])
hs = lambda T: np.interp(np.log(T), lt, d[:, 1])
ge = lambda T: np.interp(np.log(T), lt, d[:, 2])
MP, kappa = 2.435e18, 49 * np.pi**7 / (12150 * zeta(3))


def T2(M, T1, gX, Qi2, SQ2):
    a = gX**2 / (4 * np.pi)
    f = lambda T: np.log(kappa * a**2 * Qi2 * SQ2 * ((hs(T) / hs(T1))**(1 / 3) * T)**5 / M**4
                         / (np.sqrt(np.pi**2 * ge(T) / 90) * T**2 / MP))
    return brentq(f, 1e-6, T1)


bench = [(5, 1e-3, 0.159), (10, 1e-3, 0.326), (10, 1e-6, 0.708), (30, 1e-3, 1.02), (30, 1e-6, 2.37)]
print("MZp eps T1  T2_old(Qi=8)[MeV]  T2_new(Q=10)[MeV]   (gX = 0.01)")
for M, e, T1 in bench:
    print(M, e, T1, "%.2f" % (1e3 * T2(M, T1, 0.01, 64, 113)), "%.2f" % (1e3 * T2(M, T1, 0.01, 100, 100)))
