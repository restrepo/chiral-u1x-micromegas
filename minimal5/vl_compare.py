"""Minimal vector-like model (Q_V = 9/2, Q_N = 0) against the chiral model (2,4,-7,-9,10).

Usage: python vl_compare.py OUT_DIR
Reads vl/scan_vl_M{10,30}.txt.gz (scan.c of U1XVL), vl/id_QV4_M{10,30}.txt (idvl.c) and
results/band.txt, and writes vl_relic.pdf, vl_id.pdf and vl_omega.pdf.
"""
import gzip
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

out = sys.argv[1]
plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})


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


# LZ limit and isospin factor of analyze.py (the A' couples to protons only)
from ddlimits import ISO, PX_M, lz
EPS_PANEL = {10: 1e-6, 30: 5e-6}      # as in Fig. 2 (relic.pdf)


def lz_line(f, eps):
    """log10 g_X at which (Z/A)^2 sigma_SI,p of chi, scaled to eps, equals the LZ limit."""
    d = np.array([list(map(float, l.split())) for l in gzip.open(f, "rt")
                  if l[0].isdigit() and "nan" not in l])
    m = np.unique(d[:, 0])
    c = np.array([np.median(d[d[:, 0] == x, 5] / d[d[:, 0] == x, 1]**2) for x in m]) * (eps / 1e-6)**2
    ok = m >= PX_M[0]
    return m[ok], 0.5 * np.log10(lz(m[ok]) / (ISO * c[ok]))


band = np.loadtxt("results/band.txt")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for k, M in enumerate((10, 30)):
    for r, c in ((1.2, "0.75"), (1.5, "0.55"), (1.9, "0.35")):
        b = band[(band[:, 0] == M) & (band[:, 1] == r)]
        ax[k].plot(b[:, 2], np.log10(b[:, 4]), color=c, lw=1.2, ls=":",
                   label=rf"chiral, $m_2/m_1={r}$" if k == 0 else None)
    v = relic_line(f"vl/scan_vl_M{M}.txt.gz")
    v = v[v[:, 0] > 0.6 * M]
    ax[k].plot(v[:, 0], v[:, 1], "k", lw=1.8, label="vector-like, $Q_N=0$" if k == 0 else None)
    ml, gl = lz_line(f"vl/scan_vl_M{M}.txt.gz", EPS_PANEL[M])
    ax[k].plot(ml, gl, color="#1a9850", lw=1.8, label=r"direct detection, $\chi$ as all dark matter" if k == 0 else None)
    ax[k].text(0.97, 0.96, rf"LZ, XENONnT, PandaX-4T at $\epsilon={EPS_PANEL[M]/1e-6:g}\times10^{{-6}}$", transform=ax[k].transAxes,
               ha="right", va="top", fontsize=13.5, color="#1a9850")
    ax[k].axvspan(2, 0.74 * M, color="C3", alpha=0.10)
    ax[k].axvspan(0.74 * M, M, color="C0", alpha=0.10)
    ax[k].axvline(M / 2, color="C3", lw=1, ls="--")
    ax[k].text(M / 2 * 1.04, -2.95, r"$2M_\chi=M_{A'}$", color="C3", fontsize=13.5, rotation=90, va="bottom")
    ax[k].text(0.86 * M, -2.95, "forbidden", color="C0", fontsize=13.5, rotation=90, va="bottom", ha="center")
    ax[k].set_xscale("log")
    ax[k].set_xlim(2, 100)
    ax[k].set_ylim(-3, 0)
    ax[k].set_xlabel(r"$M_\chi$, $m_1$ (GeV)")
    ax[k].set_title(rf"$M_{{A'}}={M}\,$GeV")
ax[0].set_ylabel(r"$\log_{10} g_D$ on $\Omega h^2=0.12$")
fig.legend(*ax[0].get_legend_handles_labels(), frameon=False, fontsize=13, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.01))
fig.tight_layout(rect=(0, 0.17, 1, 1))
fig.savefig(f"{out}/vl_relic.pdf")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for ax, M in zip(axs, (10, 30)):
    d = np.loadtxt(f"vl/id_QV4_M{M}.txt")
    pole, rest = d[d[:, 0] == M / 2], d[d[:, 0] > M / 2]
    ax.plot(rest[:, 0], rest[:, 4], "o-", color="C1", ms=4, label="Planck CMB")
    ax.plot(rest[:, 0], rest[:, 5], "s-", color="C2", ms=4, label="Fermi-LAT dwarfs")
    ax.plot(pole[:, 0], pole[:, 4], "o", color="C1", ms=9, mfc="none", mew=1.8)
    ax.plot(pole[:, 0], pole[:, 5], "s", color="C2", ms=9, mfc="none", mew=1.8)
    ax.axvspan(0.45 * M, 0.74 * M, color="C3", alpha=0.10)
    ax.axvline(M / 2, color="C3", lw=1, ls="--")
    ax.annotate(rf"pole $2M_\chi=M_{{A'}}$: excluded" + "\n" + rf"(Planck $\times{pole[0, 4]:.0f}$, dwarfs $\times{pole[0, 5]:.0f}$)",
                xy=(M / 2, pole[0, 4]), xytext=(0.53 * M, 3e2), fontsize=12, color="C3", va="center")
    ax.text(0.6 * M, 1e-9, "overabundant\n" + r"for $g_D\leq 1$", fontsize=12, color="C3", ha="center")
    ax.text(0.76 * M, 1.5e-3, "dwarfs: below\nsensitivity", va="top", fontsize=11, color="C2")
    ax.axhline(1, color="k", lw=1)
    ax.axhspan(1, 1e4, color="0.5", alpha=0.12, lw=0)
    ax.text(58, 1.6, "excluded (signal > limit)", fontsize=12, color="0.3", ha="right", va="bottom")
    ax.axvspan(0.74 * M, M, color="C0", alpha=0.10)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_ylim(1e-10, 1e4)
    ax.set_xlim(0.45 * M, 60)
    ax.set_xlabel(r"$M_\chi$ (GeV)")
    ax.set_title(rf"$M_{{A'}}={M}\,$GeV")
axs[0].set_ylabel("signal / 95% CL limit")
axs[0].legend(frameon=False, fontsize=13.5, loc="center right")
fig.tight_layout()
fig.savefig(f"{out}/vl_id.pdf")

# smallest Omega h^2 reachable with g_X <= 1, from the main and the pole scans
fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for ax, M in zip(axs, (10, 30)):
    d = np.vstack([np.array([list(map(float, l.split())) for l in gzip.open(f, "rt") if l[0].isdigit()])
                   for f in (f"vl/scan_vl_M{M}.txt.gz", f"vl/pole_vl_M{M}.txt.gz")])
    ms = np.unique(d[:, 0])
    om = np.array([np.nanmin(d[d[:, 0] == m, 2]) if np.isfinite(d[d[:, 0] == m, 2]).any() else np.nan for m in ms])
    ok = np.isfinite(om)
    ax.plot(ms[ok], om[ok], "k", lw=1.6)
    ax.axhline(0.12, color="C2", lw=1.2)
    ax.text(70, 0.17, r"$\Omega h^2=0.12$", color="C2", fontsize=13.5, ha="center")
    ax.axvspan(2, 0.74 * M, color="C3", alpha=0.10)
    ax.axvspan(0.74 * M, M, color="C0", alpha=0.10)
    ax.axvline(M / 2, color="C3", lw=1, ls="--")
    ax.text(np.sqrt(2 * 0.74 * M), 3e5, "overabundant", color="C3", fontsize=13.5, ha="center")
    ax.text(0.86 * M, 3e5, "forbidden", color="C0", fontsize=13.5, rotation=90, va="center", ha="center")
    ax.annotate("pole: $\\Omega h^2=0.12$ only for\n" + r"$|2M_\chi/M_{A'}-1|<10^{-7}$," + "\nexcluded by Planck",
                xy=(M / 2, 0.12), xytext=(0.06 * M + 2.2, 2e-4), fontsize=12, color="C3",
                arrowprops=dict(arrowstyle="->", color="C3", lw=0.8))
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(2, 100); ax.set_ylim(1e-8, 1e7)
    ax.set_xlabel(r"$M_\chi$ (GeV)")
    ax.set_title(rf"$M_{{A'}}={M}\,$GeV")
axs[0].set_ylabel(r"smallest $\Omega_\chi h^2$ with $g_D\leq 1$")
fig.tight_layout()
fig.savefig(f"{out}/vl_omega.pdf")
