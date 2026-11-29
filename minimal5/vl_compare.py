"""Minimal vector-like model (Q_V = 9/2, Q_N = 0) against the chiral model (2,4,-7,-9,10).

Usage: python vl_compare.py OUT_DIR
Reads vl/scan_vl_M{10,30}.txt.gz (scan.c of U1XVL), vl/id_QV4_M{10,30}.txt (idvl.c) and
results/band.txt, and writes vl_relic.pdf and vl_id.pdf.
"""
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})


def relic_line(f):
    d = np.array([list(map(float, l.split())) for l in gzip.open(f, "rt")
                  if l[0].isdigit() and "nan" not in l])
    line = []
    for m in np.unique(d[:, 0]):
        b = d[d[:, 0] == m]
        b = b[np.argsort(b[:, 1])]
        lo = np.log(b[:, 2] / 0.12)
        s = np.where(np.diff(np.sign(lo)) != 0)[0]
        if len(s):
            i = s[-1]
            t = lo[i] / (lo[i] - lo[i + 1])
            line.append((m, np.log10(b[i, 1]) + t * np.log10(b[i + 1, 1] / b[i, 1])))
    return np.array(line)


band = np.loadtxt("results/band.txt")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for k, M in enumerate((10, 30)):
    for r, c in ((1.2, "0.75"), (1.5, "0.55"), (1.9, "0.35")):
        b = band[(band[:, 0] == M) & (band[:, 1] == r)]
        ax[k].plot(b[:, 2], np.log10(b[:, 4]), color=c, lw=1.2, ls=":",
                   label=rf"chiral, $M_B/M_A={r}$" if k == 0 else None)
    v = relic_line(f"vl/scan_vl_M{M}.txt.gz")
    v = v[v[:, 0] > 0.6 * M]
    ax[k].plot(v[:, 0], v[:, 1], "k", lw=1.8, label="vector-like, $Q_N=0$" if k == 0 else None)
    ax[k].axvspan(2, 0.74 * M, color="C3", alpha=0.10)
    ax[k].axvspan(0.74 * M, M, color="C0", alpha=0.10)
    ax[k].axvline(M / 2, color="C3", lw=1, ls="--")
    ax[k].text(M / 2 * 1.04, -2.95, r"$2M_\chi=M_{Z'}$", color="C3", fontsize=10, rotation=90, va="bottom")
    ax[k].text(0.86 * M, -2.95, "forbidden", color="C0", fontsize=10, rotation=90, va="bottom", ha="center")
    ax[k].set_xscale("log")
    ax[k].set_xlim(2, 100)
    ax[k].set_ylim(-3, 0)
    ax[k].set_xlabel(r"$M_\chi$, $M_A$ (GeV)")
    ax[k].set_title(rf"$M_{{Z'}}={M}\,$GeV")
ax[0].set_ylabel(r"$\log_{10} g_X$ on $\Omega h^2=0.12$")
ax[0].legend(frameon=False, fontsize=9, loc="lower right")
fig.tight_layout()
fig.savefig(f"{out}/vl_relic.pdf")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for ax, M in zip(axs, (10, 30)):
    d = np.loadtxt(f"vl/id_QV4_M{M}.txt")
    pole, rest = d[d[:, 0] == M / 2], d[d[:, 0] > M / 2]
    ax.plot(rest[:, 0], rest[:, 4], "o-", color="C1", ms=4, label="Planck CMB")
    ax.plot(rest[:, 0], rest[:, 5], "s-", color="C2", ms=4, label="Fermi-LAT dwarfs")
    ax.plot(pole[:, 0], pole[:, 4], "o", color="C1", ms=8, mfc="none")
    ax.plot(pole[:, 0], pole[:, 5], "s", color="C2", ms=8, mfc="none")
    ax.text(M / 2 * 1.08, pole[0, 4] * 0.6, r"$2M_\chi=M_{Z'}$", fontsize=10)
    ax.text(0.76 * M, 3e-2, "dwarfs: below\nsensitivity", fontsize=8, color="C2")
    ax.axhline(1, color="k", lw=1)
    ax.axvspan(0.74 * M, M, color="C0", alpha=0.10)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-10, 1e4)
    ax.set_xlim(0.45 * M, 60)
    ax.set_xlabel(r"$M_\chi$ (GeV)")
    ax.set_title(rf"$M_{{Z'}}={M}\,$GeV")
axs[0].set_ylabel("signal / 95% CL limit")
axs[0].legend(frameon=False, fontsize=10, loc="center right")
fig.tight_layout()
fig.savefig(f"{out}/vl_id.pdf")
