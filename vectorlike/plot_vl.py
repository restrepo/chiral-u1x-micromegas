"""Fig. 2 of arXiv:2506.04718 for a vector-like Dirac dark matter fermion.

Usage: python plot_vl.py <vl_scan_dir> <chiral_scan_dir> <out_dir>
Overlays the relic lines of the vector-like model with Q_V = 4, without (Q_N = 0)
and with (Q_N = sqrt(113/2)) a massless vector-like fermion, on the chiral result.
"""
import glob
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40, 43, 46, 65, 91, 129])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.856e-48, 5.045e-48, 3.919e-48,
                        3.264e-48, 2.910e-48, 2.581e-48, 2.427e-48, 2.293e-48, 2.212e-48,
                        2.181e-48, 2.217e-48, 2.268e-48, 2.546e-48, 3.214e-48, 4.208e-48])


def load(pattern):
    rows = []
    for f in glob.glob(pattern):
        op = gzip.open if f.endswith(".gz") else open
        rows += [list(map(float, l.split())) for l in op(f, "rt") if l[0].isdigit()]
    d = np.array(rows)
    d = d[d[:, 0] > 5.2]  # M_D = 5 GeV sits on the Z' pole of the left panel
    lgd = np.round(np.log10(d[:, 1]), 3)
    md, lg = np.unique(d[:, 0]), np.unique(lgd)
    om, si = (np.full((len(lg), len(md)), np.nan) for _ in range(2))
    i, j = np.searchsorted(lg, lgd), np.searchsorted(md, d[:, 0])
    om[i, j], si[i, j] = d[:, 2], d[:, 5]
    return md, lg, om, si


def panel(vl, ch, tag, title, ylim, out):
    plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    md, lg, om, si = load(f"{vl}/out_{tag}N_*.txt" if glob.glob(f"{vl}/out_{tag}N_*.txt") else f"{vl}/scan_{tag}N.txt.gz")
    X, Y = np.meshgrid(md, lg)
    cs = ax.contour(X, Y, np.log10(si), levels=np.arange(-17, -9), colors="r",
                    linestyles="--", linewidths=1.0)
    ax.clabel(cs, fmt=lambda v: rf"$10^{{{int(round(v))}}}$", fontsize=10, colors="k")
    ax.contour(X, Y, np.log10(om), levels=[np.log10(0.12)], colors="C0", linewidths=1.8,
               linestyles="solid")
    m0, l0, om0, _ = load(f"{vl}/out_{tag}0_*.txt" if glob.glob(f"{vl}/out_{tag}0_*.txt") else f"{vl}/scan_{tag}0.txt.gz")
    ax.contour(*np.meshgrid(m0, l0), np.log10(om0), levels=[np.log10(0.12)], colors="k",
               linewidths=1.8, linestyles="solid")
    mc, lc, omc, _ = load(f"{ch}/scan_{tag}.txt.gz") if glob.glob(f"{ch}/scan_{tag}.txt.gz") \
        else load(f"{ch}/out_{tag}_*.txt")
    ax.contour(*np.meshgrid(mc, lc), np.log10(omc), levels=[np.log10(0.12)], colors="0.55",
               linewidths=1.5, linestyles=":")
    si_ref = np.nanmedian(si / 10 ** (2 * Y), axis=0)
    glz = 0.5 * np.log10(np.exp(np.interp(md, LZ_M, np.log(LZ_S), left=np.nan)) / si_ref)
    ax.plot(md, glz, color="g", lw=1.5)
    ax.legend(handles=[Line2D([], [], color="k", lw=1.8, label=r"vector-like, $Q_N=0$"),
                       Line2D([], [], color="C0", lw=1.8, label=r"vector-like, $Q_N=\sqrt{113/2}$"),
                       Line2D([], [], color="0.55", lw=1.5, ls=":", label="chiral (Fig. 2)"),
                       Line2D([], [], color="g", lw=1.5, label="LZ limit (SI)")],
              fontsize=9, loc="lower right", framealpha=0.9)
    ax.set_xlim(5, 51)
    ax.set_ylim(*ylim)
    ax.set_xlabel(r"$M_{\rm DM}$ (GeV)")
    ax.set_ylabel(r"$\log_{10}(g_X)$")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out)
    print(out)


vl, ch, out = sys.argv[1:4]
panel(vl, ch, "a", r"Vector-like Dirac, $Q_V=4$, $M_{Z'}=10\,$GeV, $\epsilon=10^{-6}$",
      (-4, 0), f"{out}/vl_a.pdf")
panel(vl, ch, "d", r"Vector-like Dirac, $Q_V=4$, $M_{Z'}=30\,$GeV, $\epsilon=5\times10^{-6}$",
      (-4, 0), f"{out}/vl_d.pdf")
