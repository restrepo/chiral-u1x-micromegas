"""Reproduce Fig. 2 of arXiv:2506.04718 from the micrOMEGAs grid scan (scan.c).

Usage: python plot_fig2.py <scan_dir> <out_dir>
Reads out_a_*.txt (M_Z' = 10 GeV, eps = 1e-6) and out_d_*.txt (M_Z' = 30 GeV, eps = 5e-6).
"""
import glob
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# LZ 2024 SI limit (arXiv:2410.17036), as tabulated in micrOMEGAs 7.1.1 (LZ5T), in pb
LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40, 43, 46, 65, 91, 129])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.856e-48, 5.045e-48, 3.919e-48,
                        3.264e-48, 2.910e-48, 2.581e-48, 2.427e-48, 2.293e-48, 2.212e-48,
                        2.181e-48, 2.217e-48, 2.268e-48, 2.546e-48, 3.214e-48, 4.208e-48])


def lz(M):
    return np.exp(np.interp(M, LZ_M, np.log(LZ_S), left=np.nan))


def load(scan_dir, tag):
    rows = []
    for f in glob.glob(f"{scan_dir}/out_{tag}_*.txt") or glob.glob(f"{scan_dir}/scan_{tag}.txt.gz"):
        op = gzip.open if f.endswith(".gz") else open
        rows += [list(map(float, l.split())) for l in op(f, "rt") if l[0].isdigit()]
    d = np.array(rows)
    md, lg = np.unique(d[:, 0]), np.unique(np.round(np.log10(d[:, 1]), 3))
    grid = {k: np.full((len(lg), len(md)), np.nan) for k in ("om", "omD", "si")}
    i = np.searchsorted(lg, np.round(np.log10(d[:, 1]), 3))
    j = np.searchsorted(md, d[:, 0])
    grid["om"][i, j], grid["omD"][i, j], grid["si"][i, j] = d[:, 2], d[:, 3], d[:, 5]
    return md, lg, grid


def panel(scan_dir, tag, title, out):
    md, lg, g = load(scan_dir, tag)
    keep = md > 5.2  # M_D = 5 GeV sits exactly on the Z' pole of panel (a)
    md, g = md[keep], {k: v[:, keep] for k, v in g.items()}
    X, Y = np.meshgrid(md, lg)
    plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.contour(X, Y, np.log10(g["om"]), levels=[np.log10(0.12)], colors="k", linewidths=1.5, linestyles="solid")
    cs = ax.contour(X, Y, np.log10(g["si"]), levels=np.arange(-17, -9), colors="r",
                    linestyles="--", linewidths=1.2)
    ax.clabel(cs, fmt=lambda v: rf"$10^{{{int(round(v))}}}$", fontsize=11, colors="k",
              inline_spacing=8)
    # LZ: the g_X at which sigma_SI,p equals the limit (sigma scales as g_X^2 at fixed eps)
    si_ref = np.nanmedian(g["si"] / 10 ** (2 * Y), axis=0)
    glz = 0.5 * np.log10(lz(md) / si_ref)
    ax.plot(md, glz, color="g", lw=1.5)
    ax.text(42, np.nanmax(glz[-5:]) + 0.08, "LZ limit (SI)", fontsize=10)
    ax.set_xlim(5, 51)
    ax.set_ylim(-4, -0.7 if tag == "d" else -1)
    ax.set_xlabel(r"$M_{\rm DM}$ (GeV)")
    ax.set_ylabel(r"$\log_{10}(g_X)$")
    ax.set_title(title)
    fig.tight_layout()
    fig.savefig(out)
    print(out)


scan_dir, out_dir = sys.argv[1], sys.argv[2]
panel(scan_dir, "a", r"Dirac, SI, $M_{Z'}=10\,$GeV, $\epsilon=10^{-6}$", f"{out_dir}/dirac_a_repro.pdf")
panel(scan_dir, "d", r"Dirac, SI, $M_{Z'}=30\,$GeV, $\epsilon=5\times10^{-6}$", f"{out_dir}/dirac_d_repro.pdf")
