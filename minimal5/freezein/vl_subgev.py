"""Minimal vector-like model (Q_V = 9/2) in the (M_chi, eps_DP) plane with M_chi = 2 M_A': the analogue of
subgev.pdf (Fig. 8 of the draft), from M_chi = 2 MeV to 500 GeV (M_A' = 1 MeV to 250 GeV); x-axis M_chi, M_A' on top.

Usage: python vl_subgev.py DHS.thg darkcast_visible OUT_DIR
Lines of the model (eps_DP = c_W sin(eps)):
  - eps_min: lowest eps for which inverse decays reach Gamma_ID > H (cosmology/decoupling.py), the same as
    in the chiral model, since it does not depend on the dark charges;
  - relic g_D on the line M_chi = 2 M_A' (chi chibar -> A'A', s-wave, BR(A' -> SM) = 1): the micrOMEGAs relic
    lines of vl_compare.py at (M_chi, M_A') = (20, 10) and (60, 30) GeV (vl/scan_vl_M{10,30}.txt.gz) and of
    m500.py at (1000, 500) GeV (m500/relic_lines.txt, with chi chibar -> A's for m_s = 70 GeV), interpolated
    in log-log and scaled as sqrt(M_chi) outside;
  - direct detection (LZ, XENONnT, PandaX-4T; ddlimits.py): (Z/A)^2 sigma_SI,p = lz(M_chi), with
    sigma_SI,p = C g_D^2 eps^2 mu^2/M_A'^4 and C fitted to the micrOMEGAs scans (the same at both M_A');
  - indirect detection on the relic line, independent of eps: the Planck energy-injection and Fermi-LAT
    dwarf ratios of micrOMEGAs at M_A' = 10 GeV (vl/id_QV4_M10.txt, which has the relic sigma v, so Q_V does
    not matter) scale as M_chi^-1.16 and M_chi^-1.2 between 20 and 40 GeV and match M_A' = 30 GeV; they
    reach 1 at M_chi = 17.8 and 21.6 GeV, M_A' = 8.9 and 10.8 GeV.  Below, the CMB excludes the thermal
    relic for any eps;
  - laboratory limits on a visibly decaying dark photon from Darkcast (darkcast_visible/README.md).
There is no Delta N_eff: the minimal vector-like model has no dark radiation.
Writes vl_subgev.pdf.
"""
import os
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

thg, lim, out = sys.argv[1:4]
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "cosmology"))
sys.path.insert(0, os.path.join(HERE, ".."))
from decoupling import T_dec
from ddlimits import ISO, PX_M, lz

CW, MN, X1 = 0.8815, 0.938, 250.0          # X1: right edge in M_A' (M_chi = 500 GeV)
XS = 2.0                           # x-axis M_chi = XS M_A'
# relic line on M_chi = 2 M_A': M_chi, g_D (Q_V = 9/2)
GREL = np.array([[20, 0.02146], [60, 0.03163], [1000, 0.1126]])
CSI = 1.914e8                      # sigma_SI,p [pb] = CSI g_D^2 eps^2 mu^2/M_A'^4 (micrOMEGAs, M_A' = 10 and 30)
M_PLANCK, M_DWARF = 8.9, 10.8      # M_A' where the Planck and dwarf ratios reach 1 on the relic line


def gx_relic(Mc):
    lg = np.interp(np.log(Mc), np.log(GREL[:, 0]), np.log(GREL[:, 1]))
    lg += 0.5 * (np.minimum(np.log(Mc / GREL[0, 0]), 0) + np.maximum(np.log(Mc / GREL[-1, 0]), 0))
    return np.exp(lg)


def eps_dd(Mc):
    """eps (not eps_DP) at the direct-detection edge on the line M_chi = 2 M_A'."""
    mu = MN * Mc / (MN + Mc)
    return np.sqrt(lz(Mc) / (ISO * CSI * gx_relic(Mc)**2 * mu**2 / (Mc / 2)**4))


MG = np.logspace(-3, np.log10(X1), int(40 * (3 + np.log10(X1))) + 1)      # M_A', 40 per decade
EG = np.logspace(-10, -1, 120)                                             # eps_DP
T0 = np.array([[T_dec(M, e / CW, 0.0, scattering=False) for M in MG] for e in EG])
EMIN = np.array([EG[np.isfinite(T0[:, j])].min() for j in range(len(MG))])
MCD = np.logspace(np.log10(PX_M[0]), np.log10(2 * X1), 120)                 # M_chi with a direct-detection limit
EDD = CW * eps_dd(MCD)
for M in (1.0, 10.0, 30.0, 100.0, 250.0):
    j = np.argmin(abs(MG - M))
    print(f"M_A'={MG[j]:.3g}: M_chi={2 * MG[j]:.3g}, g_D={gx_relic(2 * MG[j]):.4f}, "
          f"eps_DP {EMIN[j]:.2e} - {CW * eps_dd(2 * MG[j]):.2e}")

plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(6.6, 5))
X0, Y0, Y1 = 1e-3, 1e-10, 1e-1


def load(name):
    f = f"{lim}/{name}.lmt"
    return np.loadtxt(f if os.path.exists(f) else f + ".gz")


GROUPS = ((("#c6dbef", "#2171b5"), ("BaBar_Lees2014xha", "LHCb_Aaij2019bvg_prompt", "NA48_Batley2015lha", "KLOE_Anastasi2018azp_combined",
                  "A1_Merkel2014avp", "APEX_Abrahamyan2011gv", "CMS_CMS2019kiy", "HPS_Adrian2018scb")),
          (("#c7e9c0", "#238b45"), ("E137_Andreas2012mt", "E141_Riordan1987aw", "E774_Bross1989mp",
                  "Orsay_Davier1989wz", "KEK_Konaka1986cb", "NuCAL_Blumlein1991xh", "CHARM_Tsai2019mtm",
                  "NA64_Banerjee2019hmi", "NOMAD_Astier2001ck", "PS191_Bernardi1985ny")),
          (("#fdd0a2", "#a6611a"), ("LEP_Fox2011fx",)))
# LHCb_Aaij2019bvg_displaced (small islands near 0.2-0.35 GeV, many per mass) is not drawn
for (cf, ce), names in GROUPS:          # opaque fills, then the edges, so that overlaps do not darken
    for n in names:
        d = load(n)
        ax.fill_between(XS * d[:, 0], d[:, 1], d[:, 2] if d.shape[1] > 2 else Y1, color=cf, lw=0, zorder=1)
    for n in names:
        d = load(n)
        ax.plot(XS * d[:, 0], d[:, 1], color=ce, lw=0.6, zorder=1.2)
        if d.shape[1] > 2:
            ax.plot(XS * d[:, 0], d[:, 2], color=ce, lw=0.6, zorder=1.2)
ax.text(XS * 0.012, 1e-7, "beam dumps", color="#238b45", ha="center", fontsize=13.5, zorder=3)
ax.text(XS * 0.3, 1.2e-2, "BaBar, LHCb, NA48/2, KLOE", color="#2171b5", ha="center", fontsize=12, zorder=3)
ax.text(XS * 45, 4e-2, "EW precision", color="#a6611a", ha="center", fontsize=12, zorder=3)
# CMB: the thermal relic (eps > eps_min) annihilates into A'A' -> SM today
jp = MG <= M_PLANCK
ax.fill_between(XS * MG[jp], EMIN[jp], Y1, color="0.75", lw=0, zorder=0)
ax.axvline(XS * M_PLANCK, ymin=0, ymax=1, color="0.3", lw=1.0, zorder=0.5)
ax.axvline(XS * M_DWARF, color="0.3", lw=1.0, ls="-.", zorder=0.5)
ax.text(XS * 2.9, 1e-6, "thermal,\nexcluded:\nPlanck\nCMB", ha="center", va="center", fontsize=12, color="0.15", zorder=3)
ax.text(XS * M_DWARF * 1.15, 2e-5, "dwarfs", rotation=90, fontsize=12, color="0.3", va="bottom", zorder=3)
ax.fill_between(XS * MCD / 2, EDD, Y1, color="C4", alpha=0.25, lw=0, zorder=2)
ax.plot(XS * MCD / 2, EDD, color="C4", lw=1.2, zorder=2)
ax.text(XS * 100, 2.5 * CW * eps_dd(200.0), "LZ", color="C4", ha="center", fontsize=15)
ax.plot(XS * MG, EMIN, "k--", lw=1.3, label=r"$\epsilon_{\min}$ (thermalization)")
ax.text(XS * 0.04, 1.3e-10, r"$\epsilon<\epsilon_{\min}$:" + "\nnot thermalized", fontsize=13.5, color="0.3", ha="center", va="bottom")
ax.set_xscale("log")
ax.set_yscale("log")
ax.set_xlim(XS * X0, XS * X1)
ax.set_ylim(Y0, Y1)
ax.set_ylabel(r"$\epsilon_{\rm DP}=c_W\sin\epsilon$")
ax.set_xlabel(r"$M_\chi$ (GeV)")
top = ax.secondary_xaxis("top", functions=(lambda x: x / XS, lambda x: XS * x))
top.set_xlabel(r"$M_{A'}=M_\chi/2$ (GeV)")
ax.legend(frameon=False, loc="lower right", fontsize=13.5)
fig.tight_layout()
fig.savefig(f"{out}/vl_subgev.pdf")
