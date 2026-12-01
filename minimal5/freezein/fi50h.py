"""Freeze-in of heavier dark matter, M_A > M_A'/2, and the combined figure, for the M_A' of the inputs.

Usage: python fi50h.py fih.txt fo50.txt fi50.txt DHS.thg OUT_DIR   (M_A' = 50 GeV)
       python fi50h.py fih500.txt fo500.txt fi500.txt DHS.thg OUT_DIR   (M_A' = 500 GeV)
fih.txt:  fi5a.c (micrOMEGAs darkOmegaFi, SM bath, dark sector feeble, sin(theta) = 1e-14) at
          eps = 1e-10, g_X = 0.01; Omega scales as (eps g_X)^2.
fo50.txt: scan5.c freeze-out scan at the same M_A' (relic line g_FO, for the reannihilation bound).
fi50.txt: fi5d.c on-shell line (M_A < M_A'/2), for the light part of the figure and Gamma(A'->SM).
For each M_A it prints (eps g_X)_FI, the largest g_X (no reannihilation, 0.6 g_FO), the largest eps
(the nu_D bath filled by f fbar -> A' -> nu_D nu_D stays too cold to thermalize Psi), and the
Delta N_eff reached there. Writes fi<M_A'>.pdf and fi<M_A'>h_band.txt.
"""
import sys
import numpy as np
from scipy.special import kn
from scipy.integrate import quad
from scipy.optimize import brentq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fih, fo, fil, thg, out = sys.argv[1:6]
t = np.loadtxt(thg)
t = t[t[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 1])
ge = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 2])
MP = 1.22e19
MZ = np.loadtxt(fil)[0, 3]
TAG = f"fi{MZ:.0f}"
s = lambda T: 2 * np.pi**2 / 45 * hs(T) * T**3
H = lambda T: 1.66 * np.sqrt(ge(T)) * T**2 / MP
rho = lambda T: np.pi**2 / 30 * ge(T) * T**4
neq = lambda g, M, T: g * M**2 * T * kn(2, M / T) / (2 * np.pi**2)
emin = 1.8e-8 * np.sqrt(MZ)

# heavy freeze-in line: Omega = K (eps g_X)^2
h = np.array([list(map(float, l.split()[:12])) for f in [fih] for l in open(f)
              if l[0].isdigit() and len(l.split()) >= 12])
h = h[np.argsort(h[:, 0])]
K = (h[:, 6] + h[:, 7]) / (h[:, 4] * h[:, 2])**2
eg = np.sqrt(0.12 / K)
fA = h[:, 6] / (h[:, 6] + h[:, 7])

# freeze-out relic line at the same M_A'
d = np.loadtxt(fo)
gfo = []
for m in h[:, 0]:
    x = d[d[:, 0] == m] if np.any(d[:, 0] == m) else None
    if x is None:
        gfo.append(np.nan)
        continue
    lg, lo = np.log10(x[:, 2]), np.log(x[:, 5] / 0.12)
    i = np.where(np.diff(np.sign(lo)) != 0)[0][-1]
    gfo.append(10**(lg[i] + lo[i] / (lo[i] - lo[i + 1]) * (lg[i + 1] - lg[i])))
gfo = np.array(gfo)
ok = np.isfinite(gfo)
gfo[~ok] = 10**np.interp(np.log(h[~ok, 0]), np.log(h[ok, 0]), np.log10(gfo[ok]))
gmax = 0.6 * gfo   # n <sigma v> < H at production, sigma v ~ g^4: (x_p/x_f)^(1/4) with x_p ~ 3, x_f ~ 20

# energy put into nu_D by f fbar -> A' -> nu_D nu_D (BR = 1 above M_A'/2), per eps^2
l = np.loadtxt(fil)
GSM1 = l[0, 6] / l[0, 4]**2           # Gamma(A'->SM)/eps^2
X1 = quad(lambda lT: GSM1 * MZ * neq(3, MZ, np.exp(lT)) / s(np.exp(lT))**(4 / 3) / H(np.exp(lT)),
          np.log(MZ / 100), np.log(1e3))[0]
rho1 = 7 / 8 * 2 * np.pi**2 / 30 * (4 / 11)**(4 / 3) / (2 * np.pi**2 / 45 * 3.938)**(4 / 3)
dN = lambda e: X1 * e**2 / rho1
TI = MZ / 3                               # injection temperature
xi = lambda e: (X1 * e**2 * s(TI)**(4 / 3) / rho(TI) * ge(TI) / 1.75)**0.25   # nu_D bath, T_D = xi T


def eps_c(MA, Yobs):
    """eps at which the nu_D bath could hold a density Yobs of Psi_A in equilibrium."""
    f = lambda le: np.log(neq(4, MA, xi(10**le) * TI) / s(TI) / Yobs)
    return 10**brentq(f, -14, -5)


rows = []
for MA, e, g, a in zip(h[:, 0], eg, gmax, fA):
    ec = min(eps_c(MA, 0.1 * 0.12 * a / (2.744e8 * MA)), emin)   # bath holds < 10% of Psi_A
    elo = e / g
    rows.append((MA, e, g, elo, ec, e / ec, dN(elo), dN(ec)))
    print(f"MA={MA:5.0f} (eps gX)_FI={e:.2e} fA={a:.2f} gX_FO={g/0.6:.3f} -> eps in [{elo:.1e}, {ec:.1e}]"
          f" gX in [{e/ec:.1e}, {g:.1e}] dNeff {dN(elo):.0e}..{dN(ec):.0e} xi_c={xi(ec):.3f}")
rows = np.array(rows)
np.savetxt(f"{out}/{TAG}h_band.txt", rows, fmt="%.4e",
           header=f"MA epsgX_FI gX_max eps_low eps_up gX_low dNeff(eps_low) dNeff(eps_up)   (M_A'={MZ:.0f} GeV)")

# light part: eps_FI from fi50.txt
OA, OB = l[:, 12], l[:, 13]
el = l[:, 4] * np.sqrt(0.12 / (OA + OB))

plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(6.4, 4.6))
ax.plot(l[:, 0], el, "k", lw=1.8, label=r"$f\bar f\to A'\to\Psi\bar\Psi$, $g_D\lesssim 10^{-4}$" if MZ < 100 else r"$f\bar f\to A'\to\Psi\bar\Psi$")
ax.fill_between(rows[:, 0], rows[:, 3], rows[:, 4], where=rows[:, 4] > rows[:, 3], color="C0", alpha=0.35, lw=0,
                label=r"$f\bar f\to Z^*/A^{\prime *}\to\Psi\bar\Psi$, $\epsilon g_D$ fixed")
ax.plot(rows[:, 0], rows[:, 3], color="C0", lw=1)
ax.plot(rows[:, 0], rows[:, 4], color="C0", lw=1)
ax.axhline(emin, color="0.4", ls="--", lw=1.2, label=r"$\epsilon_{\min}$ (thermalization)")
marks = [(MZ / 3, r"$m_2=M_{A'}/2$", 1.5e-10, True), (MZ / 2, r"$m_1=M_{A'}/2$", 1e-9, False)]
if MZ < 91.19:
    marks.append((91.19 / 2, r"$m_1=M_Z/2$", 3e-12, False))
for x, lab, y, left in marks:
    ax.axvline(x, color="0.5", ls=":", lw=0.8)
    ax.text(x * (0.96 if left else 1.04), y, lab, rotation=90, ha="right" if left else "left", va="bottom",
            fontsize=11, color="0.3")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(1, rows[-1, 0])
ax.set_ylim(1e-12, 1e-6)
ax.set_xlabel(r"$m_1$ (GeV)")
ax.set_ylabel(r"$\epsilon$")
ax.legend(frameon=False, loc="upper left", fontsize=12, bbox_to_anchor=(0, 0.86))
ax.set_title(rf"freeze-in, chiral, $m_2=1.5\,m_1$, $M_{{A'}}={MZ:.0f}\,$GeV", fontsize=16)
fig.tight_layout()
fig.savefig(f"{out}/{TAG}.pdf")
