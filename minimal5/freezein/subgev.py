"""Light dark matter of the chiral model in the (M_A', eps_DP) plane, with M_A = M_A'/4, M_B = 1.5 M_A,
from M_A' = 1 MeV to M_TOP = 2 TeV (m_1 = M_A'/4 up to 500 GeV).

Usage: python subgev.py DHS.thg darkcast OUT_DIR [M_TOP]
M_TOP (GeV, default 2000) is the right edge of subgev.pdf; above 400 it also uses the micrOMEGAs relic line of
Fig. 7 at (M_A, M_A') = (125, 500) GeV (m500/relic_lines.txt) for g_X and the direct-detection edge.
Lines of the model (eps_DP = c_W sin(eps)):
  - eps_min: lowest eps for which inverse decays reach Gamma_ID > H (cosmology/decoupling.py), close to
    1.8e-8 sqrt(M_A'/GeV) of Appendix C (written to subgev_line.txt);
  - freeze-in, Omega_A + Omega_B = 0.12: on-shell A' made by inverse decays (Hall et al. 0911.1120),
    yield integrated with the g*(T) of DHS.thg; Gamma(A' -> SM) = dark-photon width with
    R(s) from the pion form factor below 1 GeV, and the width with A'-Z mixing above 11 GeV (within 6% of
    micrOMEGAs at 50 GeV and 10% at 500 GeV); BRs to Psi_A, Psi_B from fi50.txt at M_A = M_A'/4;
  - thermal scenario excluded by Delta N_eff > 0.107 (CMB + BAO + BBN, 95% CL; gray): Delta N_eff =
    (10.75/g*s(T_dec))^(4/3) with T_dec from inverse decays and off-shell scattering (cosmology/decoupling.py)
    at the relic g_X of the line M_A' = 4 M_A, times the heating of nu_D by Psi_A, Psi_B and A' still
    relativistic at T_dec, (g*s,DS(T_dec)/(7/4))^(4/3) (cosmology/dsheat.py).  The relic g_X is interpolated
    between the micrOMEGAs relic lines at (M_A, M_A') = (2.6, 10), (7.4, 30), (10, 39.8) GeV (results/band.txt,
    results2/plane.txt) and scaled as sqrt(M_A) outside (sigma v ~ g_X^4 M_A^2/M_A'^4 at fixed M_A'/M_A);
  - direct detection (LZ, XENONnT, PandaX-4T; ddlimits.py): eps_max^2 = K / [g_X^2/M_A'^4 (f_A mu_A^2/sigma(M_A)
    + f_B mu_B^2/sigma(M_B))], with f_A = 0.95 and K interpolated between the micrOMEGAs edges at the same
    points and at (30, 100) GeV (it varies by 50%, so eps_max is good to about 25%);
  - micrOMEGAs bands eps_min-eps_max of Figs. 3 and 4 of the draft at those points, for comparison.
Laboratory limits on invisible dark photons from Darkcast (gitlab.com/philten/darkcast, limits/):
BaBar_Lees2017lec and NA62_CortinaGil2019nuo, and NA64 with 9.37e11 EOT (NA64_NA642023wbi, read from the
paper; darkcast/README.md). They apply since BR(A' -> dark) ~ 1.
Writes subgev_line.txt (the freeze-in line, Eq. FI-subgev of the draft) and subgev.pdf (Fig. 8: x-axis m_1 up to
M_TOP/4, M_A' on top, with the micrOMEGAs bands at M_A' = 10 and 30 GeV); thermal scenario only, no freeze-in line.
"""
import sys
import numpy as np
from scipy.special import kn
from scipy.integrate import quad
import os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

thg, lim, out = sys.argv[1:4]
MTOP = float(sys.argv[4]) if len(sys.argv) > 4 else 2000.0      # right edge of subgev.pdf in M_A' (m_1 = 500 GeV)
t = np.loadtxt(thg)
t = t[t[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 1])
ge = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 2])
MP, ALPHA, CW = 1.22e19, 1 / 137.036, 0.8815
s = lambda T: 2 * np.pi**2 / 45 * hs(T) * T**3
H = lambda T: 1.66 * np.sqrt(ge(T)) * T**2 / MP
BR_A, BR_B = 0.214, 0.335            # fi50.txt at M_A/M_A' = 1/4 (weights 53:97:100 with phase space)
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


SW2, MZ0 = 1 - CW**2, 91.1876
FERMIONS = ((1, 0, 0.5, 0), (1, 0, 0.5, 0), (1, 0, 0.5, 0), (1, -1, -0.5, 0.000511), (1, -1, -0.5, 0.10566),
            (1, -1, -0.5, 1.777), (3, 2 / 3, 0.5, 0.0022), (3, -1 / 3, -0.5, 0.0047), (3, -1 / 3, -0.5, 0.095),
            (3, 2 / 3, 0.5, 1.27), (3, -1 / 3, -0.5, 4.18), (3, 2 / 3, 0.5, 172.7))   # (N_c, Q, T_3, mass)


def width_SM(M, epsDP):
    """Gamma(A' -> SM): dark photon below 11 GeV, with the A'-Z mixing of the couplings above."""
    if M > 11:
        r, tot = M**2 / (MZ0**2 - M**2), 0.0
        for nc, Q, T3, m in FERMIONS:
            if 2 * m >= M:
                continue
            cl, cr = Q + r * (T3 - SW2 * Q) / CW**2, Q - r * SW2 * Q / CW**2
            x = m**2 / M**2
            tot += nc * M / (12 * np.pi) * np.sqrt(1 - 4 * x) * ((cl + cr)**2 / 4 * (1 + 2 * x) + (cl - cr)**2 / 4 * (1 - 4 * x))
        return 4 * np.pi * ALPHA * epsDP**2 * tot

    def ll(m):
        r = m**2 / M**2
        return 0 if r >= 0.25 else (1 + 2 * r) * np.sqrt(1 - 4 * r)
    mumu = ll(0.10566)
    return ALPHA * epsDP**2 * M / 3 * (ll(0.000511) + mumu + ll(1.777) + R(M) * (mumu if M < 1.1 else 1))


def yield_Zp(M, G):
    """Number of A' decays per entropy from f fbar -> A' (inverse decays), Maxwell-Boltzmann."""
    f = lambda lT: 3 * M**2 * np.exp(lT) * kn(1, M / np.exp(lT)) / (2 * np.pi**2) * G / (s(np.exp(lT)) * H(np.exp(lT)))
    return quad(f, np.log(M / 60), np.log(20 * M), limit=200)[0]


# check against micrOMEGAs at M_A' = 50 GeV: 2 Y must be 1.02e-9 for Gamma = 8.41e-23 GeV (fi50.txt)
print(f"check 50 GeV: 2Y = {2 * yield_Zp(50, 8.41324e-23):.3e} (micrOMEGAs 1.021e-09)")

EPS0 = 1e-10
rows = []
for M in np.logspace(-3, np.log10(400), 160):
    MA = M / 4
    Y = yield_Zp(M, width_SM(M, EPS0))
    Om = 2.744e8 * 2 * Y * MA * (BR_A + 1.5 * BR_B)
    rows.append((M, MA, EPS0 * np.sqrt(0.12 / Om), CW * 1.8e-8 * np.sqrt(M)))
rows = np.array(rows)
np.savetxt(f"{out}/subgev_line.txt", rows, fmt="%.4e",
           header="MZp MA epsDP_FI epsDP_min   (M_A = M_A'/4, M_B = 1.5 M_A, eps_DP = c_W sin eps)")
for M in (0.01, 0.1, 1.0, 10.0, 40.0, 400.0):
    i = np.argmin(abs(rows[:, 0] - M))
    print(f"M_A'={rows[i, 0]:.3g} GeV  eps_DP,FI={rows[i, 2]:.2e}  eps_DP,min={rows[i, 3]:.2e}")


HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cosmology"))
sys.path.insert(0, os.path.join(HERE, ".."))
from decoupling import T_dec
from dsheat import heating
from ddlimits import lz

# micrOMEGAs relic lines at M_A' ~ 4 M_A, M_B = 1.5 M_A: M_A, M_A', g_X, eps_min, eps_max (results/band.txt,
# results2/plane.txt; the last point has M_A'/M_A = 3.3 and only calibrates the direct-detection edge)
REF = np.array([[2.596, 10, 0.0115, 5.648e-8, 8.704e-4], [7.368, 30, 0.01858, 9.782e-8, 1.293e-4],
                [9.95, 39.81, 0.02069, np.nan, 8.605e-5], [30, 100, 0.02659, np.nan, 1.115e-4]])
if MTOP > 400:              # relic line of Fig. 7 (M_A' = 500 GeV) at M_A = 125 GeV, interpolated in m500/relic_lines.txt
    REF = np.vstack([REF, [125.0, 500, 0.0716, 4.0e-7, 1.32e-3]])
GREF = REF[[i for i in range(len(REF)) if i != 3]]       # points with M_A'/M_A = 4, for g_X
MN, FA = 0.939, 0.95


def gx_relic(MA):
    lg = np.interp(np.log(MA), np.log(GREF[:, 0]), np.log(GREF[:, 2]))
    lg += 0.5 * (np.minimum(np.log(MA / GREF[0, 0]), 0) + np.maximum(np.log(MA / GREF[-1, 0]), 0))
    return np.exp(lg)


def dd_sum(MA, MZ, gX):
    mu = lambda m: MN * m / (MN + m)
    return gX**2 / MZ**4 * (FA * mu(MA)**2 / lz(MA) + (1 - FA) * mu(1.5 * MA)**2 / lz(1.5 * MA))


KDD = REF[:, 4]**2 * dd_sum(REF[:, 0], REF[:, 1], REF[:, 2])


def eps_dd(MA):
    """eps (not eps_DP) at the direct-detection edge on the line M_A' = 4 M_A."""
    o = np.argsort(REF[:, 0])
    K = np.exp(np.interp(np.log(MA), np.log(REF[o, 0]), np.log(KDD[o])))
    return np.sqrt(K / dd_sum(MA, 4 * MA, gx_relic(MA)))


MG = np.logspace(-3, np.log10(max(400, MTOP)), int(40 * (3 + np.log10(max(400, MTOP)))) + 1)      # M_A', 40 per decade
EG = np.logspace(-10, -1, 120)                                                      # eps_DP grid
T1 = np.array([[T_dec(M, e / CW, gx_relic(M / 4)) for M in MG] for e in EG])
T0 = np.array([[T_dec(M, e / CW, 0.0, scattering=False) for M in MG] for e in EG])
T1[~np.isfinite(T0)] = np.nan              # thermalization by inverse decays (eps > eps_min)
DN = (10.75 / hs(np.where(np.isfinite(T1), T1, 1e3)))**(4 / 3)
DN *= heating(np.where(np.isfinite(T1), T1, 1e3), MG[None, :] / 4, 1.5 * MG[None, :] / 4, MG[None, :])
DN[~np.isfinite(T1)] = 0
EMIN = np.array([EG[np.isfinite(T1[:, j])].min() for j in range(len(MG))])
MAD = np.logspace(np.log10(2.0), np.log10(max(100, MTOP / 4)), 80)
EDD = CW * eps_dd(MAD)
print("check g_X:", [f"{gx_relic(m):.4f}" for m in REF[:, 0]], "K/K_mean:", np.round(KDD / KDD.mean(), 2))
for MA in [m for m in (2.5, 7.5, 10, 30, 100, 125, 250, 500, 1000) if m <= MTOP / 4]:
    j = np.argmin(abs(MG - 4 * MA))
    ok = (EG >= EMIN[j]) & (EG <= CW * eps_dd(MA))
    print(f"M_A={MA:g} (M_A'={MG[j]:.3g}): g_X={gx_relic(MA):.4f}, eps_DP {EMIN[j]:.2e}-{CW * eps_dd(MA):.2e}, "
          f"DN on the band {DN[ok, j].min() if ok.any() else np.nan:.3f}-{DN[ok, j].max() if ok.any() else np.nan:.3f}, "
          f"allowed by 0.107: {(DN[ok, j] < 0.107).mean() if ok.any() else 0:.2f}")
# minimum of Delta N_eff over the thermal band (eps_min to the direct-detection edge where it exists)
band = (EG[:, None] >= EMIN[None, :]) & ((MG[None, :] / 4 < 2) | (EG[:, None] <= CW * eps_dd(np.maximum(MG / 4, 2))[None, :]))
DNMIN = np.where(band, DN, np.inf).min(axis=0)
for M in (0.1, 0.3, 1.0, 2.0, 3.0, 4.0, 6.0, 10.0):
    j = np.argmin(abs(MG - M))
    print(f"M_A'={MG[j]:.3g}: min DN over the band = {DNMIN[j]:.3f}")
print(f"min DN < 0.107 from M_A' = {MG[np.argmax(DNMIN < 0.107)]:.3g} GeV, < 0.21 from {MG[np.argmax(DNMIN < 0.21)]:.3g} GeV")


def load(name):
    d = np.loadtxt(f"{lim}/{name}.lmt")
    return d[:, 0], d[:, 1]


plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})


def plot(xs, name, X1, fi=None, bars=False):
    """xs = 1: x-axis M_A' (M_A on top); xs = 1/4: x-axis M_A (M_A' on top); X1: right edge in M_A';
    fi: draw the freeze-in line (default: no); bars: draw the micrOMEGAs bands (default: no)."""
    fi = bool(fi)
    fig, ax = plt.subplots(figsize=(6.6, 5))
    X0, Y0, Y1 = 1e-3, (1e-13 if fi else 1e-10), 1e-1
    for lname, lab, c in (("BaBar_Lees2017lec", "BaBar", "C0"), ("NA64_NA642023wbi", "NA64", "C3"),
                          ("NA62_CortinaGil2019nuo", "NA62", "C2")):
        m, e = load(lname)
        ax.fill_between(m * xs, e, Y1, color=c, alpha=0.25, lw=0)
        ax.plot(m * xs, e, color=c, lw=1.2)
        i = len(m) // 2 if lname != "BaBar_Lees2017lec" else np.argmin(abs(m - 3))
        ax.text(m[i] * xs, e[i] * 2.5, lab, color=c, ha="center", fontsize=15)
    ax.contourf(MG * xs, EG, DN, levels=[0.107, 1e3], colors=["0.75"], zorder=0)
    ax.contour(MG * xs, EG, DN, levels=[0.107], colors="0.3", linewidths=1.0, zorder=0)
    ax.text(0.035 * xs, 3e-6, "thermal, excluded:\n" + r"$\Delta N_{\rm eff}>0.107$", ha="center", fontsize=13.5, color="0.15")
    ax.fill_between(4 * MAD * xs, EDD, Y1, color="C4", alpha=0.25, lw=0)
    ax.plot(4 * MAD * xs, EDD, color="C4", lw=1.2)
    if X1 > 20:
        ax.text(min(120, 0.7 * X1) * xs, 2.5 * EDD[np.argmin(abs(MAD - 30))], "LZ", color="C4", ha="center", fontsize=15)
    if X1 > 20 and bars:
        ax.errorbar(REF[:2, 1] * xs, np.sqrt(REF[:2, 3] * REF[:2, 4]) * CW,
                    yerr=[(np.sqrt(REF[:2, 3] * REF[:2, 4]) - REF[:2, 3]) * CW, (REF[:2, 4] - np.sqrt(REF[:2, 3] * REF[:2, 4])) * CW],
                    fmt="none", ecolor="C1", elinewidth=2.2, capsize=4, label="micrOMEGAs band (Fig. 3)")
    ax.plot(MG * xs, EMIN, "k--", lw=1.3, label=r"$\epsilon_{\min}$ (thermalization)")
    if fi:
        efi = np.where(abs(rows[:, 0] - MZ0) < 8, np.nan, rows[:, 2])     # A'-Z mixing formula fails near M_Z
        ax.plot(rows[:, 0] * xs, efi, "k", lw=1.8, label=r"freeze-in, $\Omega h^2=0.12$")
        ax.text(0.01 * xs, 1e-11, r"$\epsilon<\epsilon_{\min}$: freeze-in", fontsize=13.5, color="0.3", ha="center")
    else:
        ax.text(0.04 * xs, 1.3e-10, r"$\epsilon<\epsilon_{\min}$:" + "\nnot thermalized", fontsize=13.5, color="0.3", ha="center", va="bottom")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(X0 * xs, X1 * xs)
    ax.set_ylim(Y0, Y1)
    ax.set_ylabel(r"$\epsilon_{\rm DP}=c_W\sin\epsilon$")
    if xs == 1:
        ax.set_xlabel(r"$M_{A'}$ (GeV)")
        u = 1 if X1 > 20 else 1e3                       # top axis in GeV or MeV
        top = ax.secondary_xaxis("top", functions=(lambda x: x / 4 * u, lambda x: 4 * x / u))
        top.set_xlabel(r"$m_1=M_{A'}/4$ (" + ("GeV" if u == 1 else "MeV") + ")")
    else:
        ax.set_xlabel(r"$m_1$ (GeV),  $m_2=1.5\,m_1$")
        top = ax.secondary_xaxis("top", functions=(lambda x: 4 * x, lambda x: x / 4))
        top.set_xlabel(r"$M_{A'}=4\,m_1$ (GeV)")
    ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1, 0.22 if fi else 0.0), fontsize=13.5)
    fig.tight_layout()
    fig.savefig(f"{out}/{name}.pdf")


plot(0.25, "subgev", MTOP, bars=True)
