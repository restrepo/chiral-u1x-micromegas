"""Entropy of the dark sector at decoupling and the heating of nu_D by the states that
are still relativistic at T_dec.

After T_dec the dark sector (nu_D, Psi_A, Psi_B, A') conserves its own entropy, so the
entropy of the massive states ends up in nu_D:
    Delta N_eff = (10.75/g*s,SM(T_dec))^(4/3) * (g*s,DS(T_dec)/(7/4))^(4/3),
the generalization of Eq. (DR-32) of the draft.  The dark scalar is taken heavier than
T_dec, as in the draft.  Degrees of freedom: nu_D 2 (Weyl), Psi_A and Psi_B 4 (Dirac),
A' 3 (massive vector).

The dark bath below T_dec has T_DS = xi T with
    xi(T) = [g*s,SM(T)/g*s,SM(T_dec) * g*s,DS(T_dec)/g*s,DS(T_DS)]^(1/3),
where g*s,DS(T_DS) is evaluated with the masses over T_DS (xi_T).
"""
import numpy as np
from scipy.integrate import quad

_X = np.concatenate(([0.0], np.logspace(-3, np.log10(60), 400)))


def _gs1(x, fermion):
    """g*s of one internal degree of freedom of mass x T (massless boson: 1, fermion: 7/8)."""
    sgn = 1 if fermion else -1
    f = lambda u: (u * u * np.sqrt(u * u + x * x) + u**4 / (3 * np.sqrt(u * u + x * x))) / \
        (np.exp(min(np.sqrt(u * u + x * x), 700)) + sgn)
    return quad(f, 0, 80 + x, limit=200)[0] * 45 / (4 * np.pi**4)


_F = np.array([_gs1(x, True) for x in _X])
_B = np.array([_gs1(x, False) for x in _X])
gs_f = lambda x: np.interp(x, _X, _F, right=0.0)
gs_b = lambda x: np.interp(x, _X, _B, right=0.0)
G_NU = 2 * 7 / 8


def gs_ds(T, MA, MB, MZ):
    """g*s of the dark sector at dark temperature T (scalar heavy)."""
    return G_NU + 4 * gs_f(MA / T) + 4 * gs_f(MB / T) + 3 * gs_b(MZ / T)


def heating(T, MA, MB, MZ):
    """Factor multiplying (10.75/g*s(T_dec))^(4/3) for decoupling at T."""
    return (gs_ds(T, MA, MB, MZ) / G_NU)**(4 / 3)


def xi_T(T, Tdec, hs, MA, MB, MZ):
    """xi = T_DS/T at SM temperature T < T_dec, with the heating of the dark bath."""
    g1 = gs_ds(Tdec, MA, MB, MZ)
    x = 1.0
    for _ in range(60):
        xn = (hs(T) / hs(Tdec) * g1 / gs_ds(x * T, MA, MB, MZ))**(1 / 3)
        if abs(xn - x) < 1e-6:
            break
        x = 0.5 * (x + xn)
    return xn


if __name__ == "__main__":
    print("massless fermion", gs_f(0), "boson", gs_b(0))
    for x in (0.5, 1, 3, 5, 10, 20):
        print(x, gs_f(x), gs_b(x))
