"""Chiral and minimal vector-like models at M_A' = 500 GeV, in the style of Fig. 2 of
arXiv:2506.04718: relic line, sigma_SI contours at eps = 1e-6 and the LZ line in the
(M_DM, g_X) plane.

Usage: python m500.py DATA_DIR DHS.thg OUT_DIR
DATA_DIR holds chiral_M500.txt.gz (scan5.c, M_B = 1.5 M_A) and vl_M500.txt.gz (scan.c of
U1XVL, Q_V = 9/2), both with M_hX = 70 GeV and sin(theta) = 1e-8. Writes m500_chiral.pdf and
m500_vl.pdf and prints the relic line with eps_max, T1 and Delta N_eff.
The LZ limit, with (Z/A)^2 for xenon and both components, needs eps ~ 1e-3 on these lines, so at eps = 1e-6 it lies above the plot; each
panel quotes eps_max on the relic line instead.
"""
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cosmology"))
from dsheat import heating

data, thg, out = sys.argv[1:4]
MZ, EPS, MH = 500.0, 1e-6, 70.0

# LZ 2024 SI limit (arXiv:2410.17036), 90% CL, per nucleon in pb: HEPData ins2841863,
# table "SI cross section" (doi:10.17182/hepdata.155182.v2/t1), 9 GeV to 10 TeV.
LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40, 43, 46, 65, 91, 129,
                 182, 256, 361, 508, 1008, 2000, 5000, 10000])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.857e-48, 5.045e-48, 3.919e-48,
                        3.265e-48, 2.911e-48, 2.581e-48, 2.428e-48, 2.293e-48, 2.212e-48,
                        2.182e-48, 2.218e-48, 2.268e-48, 2.546e-48, 3.215e-48, 4.209e-48,
                        5.534e-48, 8.154e-48, 1.097e-47, 1.546e-47, 3.056e-47, 5.733e-47,
                        1.445e-46, 2.930e-46])


def lz(M):
    return np.exp(np.interp(M, LZ_M, np.log(LZ_S), left=np.nan, right=np.nan))


# thermal history, as in analyze.py
d = np.loadtxt(thg)
d = d[d[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(d[:, 0]), d[:, 1])
MP, GSTAR, ALPHA_Y = 2.435e18, 106.75, 0.357**2 / (4 * np.pi)
H = lambda T: np.sqrt(np.pi**2 * GSTAR / 90) * T**2 / MP
lnratio = lambda T, M, e: np.log(1.076 * ALPHA_Y * e**2 * M / 6 * (M / T)**1.5) - M / T - np.log(H(T))


def T1(M, e):
    Ts = np.logspace(np.log10(M / 200), np.log10(M / 1.5), 400)
    tp = Ts[np.argmax([lnratio(T, M, e) for T in Ts])]
    return brentq(lambda T: lnratio(T, M, e), M / 200, tp)


def eps_min(M):
    Ts = np.logspace(np.log10(M / 100), np.log10(M / 1.5), 400)
    return np.exp(-max(lnratio(T, M, 1.0) for T in Ts) / 2)


dneff = lambda T: (10.75 / hs(T))**(4 / 3)


def load(f, ncol):
    rows = [list(map(float, l.split())) for l in gzip.open(f, "rt")
            if l[0].isdigit() and len(l.split()) == ncol and "nan" not in l]
    return np.array(rows)


def grid(m, g, z):
    mu, gu = np.unique(m), np.unique(np.round(np.log10(g), 4))
    Z = np.full((len(gu), len(mu)), np.nan)
    Z[np.searchsorted(gu, np.round(np.log10(g), 4)), np.searchsorted(mu, m)] = z
    return mu, gu, Z


def relic(mu, gu, om):
    line = []
    for j, m in enumerate(mu):
        lo = np.log(om[:, j] / 0.12)
        ok = np.isfinite(lo)
        s = np.where(np.diff(np.sign(lo[ok])) != 0)[0]
        if len(s):
            i = s[-1]
            gg, ll = gu[ok], lo[ok]
            t = ll[i] / (ll[i] - ll[i + 1])
            line.append((m, gg[i] + t * (gg[i + 1] - gg[i])))
    return np.array(line)


# A' exchange couples to protons only: the xenon rate is (Z/A)^2 of sigma_SI,p (as in analyze.py)
ISO = (54 / 131.29)**2
# chiral: MAd MBd gX MZp eps Omega OmegaA OmegaB sigA sigB wZp BRinv
c = load(f"{data}/chiral_M500.txt.gz", 12)
# vector-like: MDm gX Omega Omega_DM 0 sigmaSI_p
v = load(f"{data}/vl_M500.txt.gz", 6)
# R = LZ signal/limit at EPS, both components weighted by their abundance
Rc = ISO * (c[:, 6] * c[:, 8] / lz(c[:, 0]) + c[:, 7] * c[:, 9] / lz(c[:, 1])) / c[:, 5]
Rv = ISO * v[:, 5] / lz(v[:, 0])
models = [("chiral, $m_2=1.5\\,m_1$", c[:, 0], c[:, 2], c[:, 5], c[:, 8], Rc, r"$m_1$"),
          ("vector-like, $Q_N=0$", v[:, 0], v[:, 1], v[:, 2], v[:, 5], Rv, r"$M_\chi$, $m_1$")]

emin = eps_min(MZ)
print(f"eps_min = {emin:.3g}")
plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
for (name, m, g, om, si, rr, xl), tag in zip(models, ("chiral", "vl")):
    fig, ax = plt.subplots(figsize=(6, 4.5))
    mu, gu, OM = grid(m, g, om)
    _, _, SI = grid(m, g, si)
    _, _, RR = grid(m, g, rr)
    X, Y = np.meshgrid(mu, gu)
    cs = ax.contour(X, Y, np.log10(SI), levels=np.arange(-19, -13), colors="r",
                    linestyles="--", linewidths=1.0)
    ax.clabel(cs, fmt=lambda q: rf"$10^{{{int(round(q))}}}$", fontsize=12, colors="k",
              inline_spacing=8, manual=[(1100, 0.5 * (q + 14.6)) for q in cs.levels
                                         if 0.5 * (q + 14.6) < (0.4 if tag == "vl" else -0.1)])
    ax.contour(X, Y, np.log10(OM), levels=[np.log10(0.12)], colors="k", linewidths=1.8,
               linestyles="solid")
    if tag == "chiral":
        chiral_line = relic(mu, gu, OM)
    else:   # the chiral relic line for comparison, as in vl_relic.pdf
        ax.plot(chiral_line[:, 0], chiral_line[:, 1], color="0.45", lw=1.5, ls=":")
        ax.plot([], [], "k", lw=1.8, label="vector-like")
        ax.plot([], [], color="0.45", lw=1.5, ls=":", label=r"chiral, $m_2=1.5\,m_1$")
        ax.legend(frameon=False, fontsize=12, loc="lower right", bbox_to_anchor=(1, 0.1))
    marks = [(MZ / 2, r"$M_{A'}/2$"), (MZ, r"$M_{A'}$")]
    marks += [(MZ / 3, r"$m_2=M_{A'}/2$")] if tag == "chiral" else [((MZ + MH) / 2, r"$A's$")]
    for k, (x, lab) in enumerate(marks):
        ax.axvline(x, color="0.5", lw=0.8, ls=":")
        left = tag == "chiral" and k == 2 or tag == "vl" and k == 0
        ax.text(x * (0.97 if left else 1.03), (0.45 if tag == "vl" else -0.05), lab, fontsize=12, color="0.3", rotation=90,
                va="top", ha="right" if left else "left")
    ax.set_xscale("log")
    ax.set_xlim(20, 2000)
    ax.set_ylim(-2.5, 0.5 if tag == "vl" else 0)
    ax.set_xlabel(f"{xl} (GeV)")
    ax.set_ylabel(r"$\log_{10} g_D$")
    ems = []
    print(f"== {name}")
    for M, lg in relic(mu, gu, OM):
        j = np.searchsorted(mu, M)
        s = 10**np.interp(lg, gu, np.log10(SI[:, j]))
        em = EPS / np.sqrt(10**np.interp(lg, gu, np.log10(RR[:, j])))
        ems.append(em)
        t1a, t1b = T1(MZ, emin * 1.0001), (T1(MZ, em) if em > emin else np.nan)
        print(f"M={M:7.1f} gX={10**lg:.4f} sigma={s:.2e} eps_max={em:.2e} "
              f"T1={t1a:.1f}..{t1b:.1f} dNeff={dneff(t1a):.4f}..{dneff(t1b) if t1b == t1b else np.nan:.4f}"
              + (f" heated={dneff(t1a) * heating(t1a, M, 1.5 * M, MZ):.4f}..{dneff(t1b) * heating(t1b, M, 1.5 * M, MZ) if t1b == t1b else np.nan:.4f}"
                 if tag == "chiral" else ""))
    lo, hi = np.log10(min(ems)), np.log10(max(ems))
    ax.text(0.03, 0.04, rf"LZ on the relic line: $\epsilon < 10^{{{lo:.1f}}}$--$10^{{{hi:.1f}}}$",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=13.5,
            bbox=dict(fc="w", ec="0.7"))
    ax.set_title(rf"{name}: $M_{{A'}}=500\,$GeV, $\epsilon=10^{{-6}}$", fontsize=16)
    fig.tight_layout()
    fig.savefig(f"{out}/m500_{tag}.pdf")
