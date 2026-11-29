"""Chiral and minimal vector-like models at M_Z' = 500 GeV, in the style of Fig. 2 of
arXiv:2506.04718: relic line, sigma_SI contours at eps = 1e-6 and the LZ line in the
(M_DM, g_X) plane.

Usage: python m500.py DATA_DIR DHS.thg OUT_DIR
DATA_DIR holds chiral_M500.txt.gz (scan5.c, M_B = 1.5 M_A) and vl_M500.txt.gz (scan.c of
U1XVL, Q_V = 9/2). Writes m500.pdf and prints the relic line with eps_max, T1 and Delta N_eff.
"""
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

data, thg, out = sys.argv[1:4]
MZ, EPS = 500.0, 1e-6

LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40, 43, 46, 65, 91, 129])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.856e-48, 5.045e-48, 3.919e-48,
                        3.264e-48, 2.910e-48, 2.581e-48, 2.427e-48, 2.293e-48, 2.212e-48,
                        2.181e-48, 2.217e-48, 2.268e-48, 2.546e-48, 3.214e-48, 4.208e-48])


def lz(M):
    M = np.asarray(M, float)
    v = np.exp(np.interp(M, LZ_M, np.log(LZ_S), left=np.nan))
    return np.where(M > LZ_M[-1], LZ_S[-1] * M / LZ_M[-1], v)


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


# chiral: MAd MBd gX MZp eps Omega OmegaA OmegaB sigA sigB wZp BRinv
c = load(f"{data}/chiral_M500.txt.gz", 12)
# vector-like: MDm gX Omega Omega_DM 0 sigmaSI_p
v = load(f"{data}/vl_M500.txt.gz", 6)
models = [("chiral, $M_B=1.5\\,M_A$", c[:, 0], c[:, 2], c[:, 5], c[:, 8], r"$M_A$"),
          ("vector-like, $Q_N=0$", v[:, 0], v[:, 1], v[:, 2], v[:, 5], r"$M_\chi$")]

emin = eps_min(MZ)
print(f"eps_min = {emin:.3g}")
plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
fig, axs = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
for ax, (name, m, g, om, si, xl) in zip(axs, models):
    mu, gu, OM = grid(m, g, om)
    _, _, SI = grid(m, g, si)
    X, Y = np.meshgrid(mu, gu)
    cs = ax.contour(X, Y, np.log10(SI), levels=np.arange(-19, -9), colors="r",
                    linestyles="--", linewidths=1.0)
    ax.clabel(cs, fmt=lambda q: rf"$10^{{{int(round(q))}}}$", fontsize=9, colors="k")
    ax.contour(X, Y, np.log10(OM), levels=[np.log10(0.12)], colors="k", linewidths=1.8)
    # LZ line: g_X at which sigma_SI equals the LZ limit (sigma scales as g_X^2)
    ref = np.nanmedian(SI / 10**(2 * Y), axis=0)
    ax.plot(mu, 0.5 * np.log10(lz(mu) / ref), color="g", lw=1.5)
    ax.axvline(MZ, color="0.5", lw=0.8, ls=":")
    ax.axvline(MZ / 2, color="0.5", lw=0.8, ls=":")
    ax.set_xscale("log")
    ax.set_xlim(20, 2000)
    ax.set_ylim(-3, 0.5 if "vector" in name else 0)
    ax.set_xlabel(f"{xl} (GeV)")
    ax.set_title(name, fontsize=12)
    print(f"== {name}")
    for M, lg in relic(mu, gu, OM):
        j = np.searchsorted(mu, M)
        s = 10**np.interp(lg, gu, np.log10(SI[:, j]))
        em = EPS * np.sqrt(lz(M) / s)
        t1a, t1b = T1(MZ, emin * 1.0001), (T1(MZ, em) if em > emin else np.nan)
        print(f"M={M:7.1f} gX={10**lg:.4f} sigma={s:.2e} eps_max={em:.2e} "
              f"T1={t1a:.1f}..{t1b:.1f} dNeff={dneff(t1a):.4f}..{dneff(t1b) if t1b == t1b else np.nan:.4f}")
axs[0].set_ylabel(r"$\log_{10} g_X$")
fig.suptitle(rf"$M_{{Z'}}=500\,$GeV, $\epsilon=10^{{-6}}$: $\Omega h^2=0.12$ (black), "
             r"$\sigma_{\mathrm{SI},p}$ in pb (red), LZ (green)", fontsize=12)
fig.tight_layout()
fig.savefig(f"{out}/m500.pdf")
