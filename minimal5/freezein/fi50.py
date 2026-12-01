"""Freeze-in of the chiral model through on-shell Z' (M_A < M_Z'/2), for the M_Z' of the input.

Usage: python fi50.py fi50.txt DHS.thg OUT_DIR
fi50.txt (or fi500.txt) is the output of fi5d.c (micrOMEGAs decayAbundance with the SM width of Z', eps = 1e-11).
Prints, for each M_A: eps_FI (Omega_A + Omega_B = 0.12), the nu_D contribution to Delta N_eff,
and the largest g_X for which the dark sector does not equilibrate through Z' <-> pairs.
Writes fi<M_Z'>_line.txt (and fi<M_Z'>.pdf, superseded by fi50h.py).
"""
import sys
import numpy as np
from scipy.special import kn
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

f, thg, out = sys.argv[1:4]
d = np.loadtxt(f)
t = np.loadtxt(thg)
t = t[t[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 1])
ge = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 2])
MP = 1.22e19
s = lambda T: 2 * np.pi**2 / 45 * hs(T) * T**3
H = lambda T: 1.66 * np.sqrt(ge(T)) * T**2 / MP
EPS0 = 1e-11


def neq(g, M, T):   # Maxwell-Boltzmann number density
    return g * T**3 / np.pi**2 if M == 0 else g * M**2 * T * kn(2, M / T) / (2 * np.pi**2)


# fraction of the freeze-in yield produced above T (x = M_Z'/T)
Fx = lambda x: quad(lambda y: y**3 * kn(1, y), 1e-6, x)[0] / (1.5 * np.pi)

rows = []
for MA, MB, gX, MZ, eps, TR, GSM, w, bA, bB, bN, Y, OA, OB in d:
    efi = EPS0 * np.sqrt(0.12 / (OA + OB))
    r = (efi / EPS0)**2
    Ydec = Y / 2 * r                       # number of Z' decays per entropy
    GSM *= r
    # energy into nu_D: d(rho/s^{4/3})/dt = BR_nu Gamma_SM M n_Z'(K2) / s^{4/3}
    X = quad(lambda lT: bN * GSM * MZ * neq(3, MZ, np.exp(lT)) / s(np.exp(lT))**(4 / 3) / H(np.exp(lT)),
             np.log(MZ / 100), np.log(1e3))[0]
    rho1 = 7 / 8 * 2 * np.pi**2 / 30 * (4 / 11)**(4 / 3) / (2 * np.pi**2 / 45 * 3.938)**(4 / 3)
    dN = X / rho1
    # Z' <-> pair rate per dark particle, detailed balance: Gamma_i n_Z'^eq / (n_i^eq)^2 * n_i(T)
    Rmax = 0
    for br, M, Ytot in ((bA, MA, Ydec * bA), (bB, MB, Ydec * bB), (bN, 0.0, Ydec * bN)):
        if br == 0:
            continue
        for T in np.logspace(np.log10(MZ / 30), np.log10(MZ), 60):
            n = Ytot * Fx(MZ / T) * s(T)    # particles (not antiparticles) present at T
            R = w * br * neq(3, MZ, T) / neq(2, M, T)**2 * n / H(T)
            Rmax = max(Rmax, R)
    gmax = gX / np.sqrt(Rmax)              # rate scales as g_X^2 through the width
    rows.append((MA, efi, dN, gmax, OA / (OA + OB), bN))
    print(f"MA={MA:5.1f} eps_FI={efi:.2e} f_A={OA/(OA+OB):.2f} BR_nu={bN:.2f} dNeff={dN:.1e} gX_max={gmax:.1e}")

rows = np.array(rows)
emin = 1.8e-8 * np.sqrt(d[0, 3])
print(f"eps_min = {emin:.2e}")
TAG = f"fi{d[0, 3]:.0f}"
np.savetxt(f"{out}/{TAG}_line.txt", rows, fmt="%.4e",
           header=f"MA eps_FI dNeff gX_max fA BR_nu   (M_Z' = {d[0, 3]:.0f} GeV, M_B = 1.5 M_A)")

plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(6, 4.5))
ax.plot(rows[:, 0], rows[:, 1], "k", lw=1.8, label=r"freeze-in, $\Omega h^2=0.12$")
ax.axhline(emin, color="0.4", ls="--", lw=1.2, label=r"$\epsilon_{\min}$ (thermalization)")
ax.axvline(d[0, 3] / 3, color="0.5", ls=":", lw=0.8)
ax.text(d[0, 3] / 3 * 0.97, 3e-9, r"$m_2=M_{A'}/2$", rotation=90, ha="right", va="bottom", fontsize=12, color="0.3")
ax.set_yscale("log")
ax.set_xlim(0, d[0, 3] / 2)
ax.set_ylim(1e-12, 1e-6)
ax.set_xlabel(r"$m_1$ (GeV)")
ax.set_ylabel(r"$\epsilon$")
ax.legend(frameon=False, loc="center right")
m, e = f"{rows[:, 2].max():.1e}".split("e")
ax.text(0.03, 0.04, rf"$\Delta N_{{\rm eff}}\leq {m}\times10^{{{int(e)}}}$, $g_D\lesssim 3\times10^{{-5}}$",
        transform=ax.transAxes, ha="left", va="bottom", fontsize=13.5, bbox=dict(fc="w", ec="0.7"))
ax.set_title(rf"chiral, $m_2=1.5\,m_1$: $M_{{A'}}={d[0, 3]:.0f}\,$GeV", fontsize=16)
fig.tight_layout()
fig.savefig(f"{out}/{TAG}.pdf")
