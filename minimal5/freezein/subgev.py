"""Sub-GeV dark matter of the chiral model in the (M_Z', eps_DP) plane, with M_A = M_Z'/4, M_B = 1.5 M_A.

Usage: python subgev.py DHS.thg DARKCAST_LIMITS_DIR OUT_DIR
Lines of the model (eps_DP = c_W sin(eps)):
  - eps_min: thermalization by inverse decays, 1.8e-8 sqrt(M_Z'/GeV) (Appendix C), extrapolated below 10 GeV;
  - freeze-in, Omega_A + Omega_B = 0.12: on-shell Z' made by inverse decays (Hall et al. 0911.1120),
    yield integrated with the g*(T) of DHS.thg; Gamma(Z' -> SM) = dark-photon width with
    R(s) from the pion form factor below 1 GeV; BRs to Psi_A, Psi_B from fi50.txt at M_A = M_Z'/4;
  - thermal scenario excluded by Delta N_eff for M_Z' < 1.2 GeV (Sec. 7).
Laboratory limits on invisible dark photons from Darkcast (gitlab.com/philten/darkcast, limits/):
BaBar_Lees2017lec, NA64_NA642019imj, NA62_CortinaGil2019nuo. They apply since BR(Z' -> dark) ~ 1.
Writes subgev_line.txt and subgev.pdf.
"""
import sys
import numpy as np
from scipy.special import kn
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

thg, lim, out = sys.argv[1:4]
t = np.loadtxt(thg)
t = t[t[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 1])
ge = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 2])
MP, ALPHA, CW = 1.22e19, 1 / 137.036, 0.8815
s = lambda T: 2 * np.pi**2 / 45 * hs(T) * T**3
H = lambda T: 1.66 * np.sqrt(ge(T)) * T**2 / MP
BR_A, BR_B = 0.214, 0.335            # fi50.txt at M_A/M_Z' = 1/4 (weights 53:97:100 with phase space)
MPI, MRHO, GRHO = 0.13957, 0.7753, 0.1491


def R(M):
    """sigma(e+e- -> hadrons)/sigma(e+e- -> mu+mu-): 2pi with the rho form factor below 1.1 GeV, quarks above."""
    if M < 2 * MPI:
        return 0.0
    if M < 1.1:
        b = np.sqrt(1 - 4 * MPI**2 / M**2)
        F2 = MRHO**4 / ((MRHO**2 - M**2)**2 + (MRHO * GRHO)**2)
        return b**3 * F2 / 4
    return 2.0 + (4 / 3 if M > 3.73 else 0) + (1 / 3 if M > 10.6 else 0)


def width_SM(M, epsDP):
    """Gamma(Z' -> SM) of a dark photon, M << M_Z."""
    def ll(m):
        r = m**2 / M**2
        return 0 if r >= 0.25 else (1 + 2 * r) * np.sqrt(1 - 4 * r)
    mumu = ll(0.10566)
    return ALPHA * epsDP**2 * M / 3 * (ll(0.000511) + mumu + ll(1.777) + R(M) * (mumu if M < 1.1 else 1))


def yield_Zp(M, G):
    """Number of Z' decays per entropy from f fbar -> Z' (inverse decays), Maxwell-Boltzmann."""
    f = lambda lT: 3 * M**2 * np.exp(lT) * kn(1, M / np.exp(lT)) / (2 * np.pi**2) * G / (s(np.exp(lT)) * H(np.exp(lT)))
    return quad(f, np.log(M / 60), np.log(20 * M), limit=200)[0]


# check against micrOMEGAs at M_Z' = 50 GeV: 2 Y must be 1.02e-9 for Gamma = 8.41e-23 GeV (fi50.txt)
print(f"check 50 GeV: 2Y = {2 * yield_Zp(50, 8.41324e-23):.3e} (micrOMEGAs 1.021e-09)")

EPS0 = 1e-10
rows = []
for M in np.logspace(-3, 1, 120):
    MA = M / 4
    Y = yield_Zp(M, width_SM(M, EPS0))
    Om = 2.744e8 * 2 * Y * MA * (BR_A + 1.5 * BR_B)
    rows.append((M, MA, EPS0 * np.sqrt(0.12 / Om), CW * 1.8e-8 * np.sqrt(M)))
rows = np.array(rows)
np.savetxt(f"{out}/subgev_line.txt", rows, fmt="%.4e",
           header="MZp MA epsDP_FI epsDP_min   (M_A = M_Z'/4, M_B = 1.5 M_A, eps_DP = c_W sin eps)")
for M in (0.01, 0.1, 1.0, 10.0):
    i = np.argmin(abs(rows[:, 0] - M))
    print(f"M_Z'={rows[i, 0]:.3g} GeV  eps_DP,FI={rows[i, 2]:.2e}  eps_DP,min={rows[i, 3]:.2e}")


def load(name):
    d = np.loadtxt(f"{lim}/{name}.lmt")
    return d[:, 0], d[:, 1]


plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(6.6, 5))
X0, X1, Y0, Y1 = 1e-3, 10, 1e-13, 1e-1
for name, lab, c in (("BaBar_Lees2017lec", "BaBar", "C0"), ("NA64_NA642019imj", "NA64", "C3"),
                     ("NA62_CortinaGil2019nuo", "NA62", "C2")):
    m, e = load(name)
    ax.fill_between(m, e, Y1, color=c, alpha=0.25, lw=0)
    ax.plot(m, e, color=c, lw=1.2)
    i = len(m) // 2 if name != "BaBar_Lees2017lec" else np.argmin(abs(m - 3))
    ax.text(m[i], e[i] * 2.5, lab, color=c, ha="center", fontsize=11)
mask = rows[:, 0] <= 1.2
ax.fill_between(rows[mask, 0], rows[mask, 3], Y1, color="0.75", lw=0, zorder=0)
ax.text(0.035, 3e-6, "thermal: excluded by\n" + r"$\Delta N_{\rm eff}<0.107$", ha="center", fontsize=10, color="0.25")
ax.plot(rows[:, 0], rows[:, 3], "k--", lw=1.3, label=r"$\epsilon_{\min}$ (thermalization)")
ax.plot(rows[:, 0], rows[:, 2], "k", lw=1.8, label=r"freeze-in, $\Omega h^2=0.12$")
ax.text(0.01, 1e-11, r"$\epsilon<\epsilon_{\min}$: freeze-in", fontsize=10, color="0.3", ha="center")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(X0, X1)
ax.set_ylim(Y0, Y1)
ax.set_xlabel(r"$M_{Z'}$ (GeV)")
ax.set_ylabel(r"$\epsilon_{\rm DP}=c_W\sin\epsilon$")
top = ax.secondary_xaxis("top", functions=(lambda x: x / 4 * 1e3, lambda x: 4 * x / 1e3))
top.set_xlabel(r"$M_A=M_{Z'}/4$ (MeV)")
ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.22), fontsize=10)
fig.tight_layout()
fig.savefig(f"{out}/subgev.pdf")
