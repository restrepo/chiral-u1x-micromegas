"""Delta N_eff = N (10.75/g*s(T_dec))^(4/3) as a function of the decoupling temperature,
for the single dark neutrino (N = 1) and the two massless fermions of arXiv:2506.04718
(N = 2), with the benchmarks of Fig. 1 of that paper.

Usage: python dneff_T.py DHS.thg OUT.pdf
"""
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from decoupling import T_dec

d = np.loadtxt(sys.argv[1])
d = d[d[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(d[:, 0]), d[:, 1])
dn = lambda T, N=1: N * (10.75 / hs(T))**(4 / 3)

T = np.logspace(-2, 3, 400)
plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(figsize=(6.4, 4.4))
ax.axvspan(*[T[np.argmin(abs(hs(T) - g))] for g in (68, 78)], color="0.9")
ax.plot(T, dn(T), "k", lw=1.8, label=r"$\nu_D$ ($N_{\mathrm{DS},f}=1$)")
ax.plot(T, dn(T, 2), color="0.5", ls="--", lw=1.2, label=r"$N_{\mathrm{DS},f}=2$, two massless fermions")
ax.axhline(0.17, color="C0", ls="--", lw=1)
ax.axhline(0.107, color="C3", ls=":", lw=1.4)
ax.text(2, 0.18, "ACT DR6", color="C0", fontsize=12)
ax.text(2, 0.093, "CMB+BAO+BBN", color="C3", fontsize=12)
for M, e, mk in ((5, 1e-3, "v"), (10, 1e-3, "s"), (10, 1e-6, "D"), (30, 1e-3, "o")):
    t1, td = T_dec(M, e, 0.01, False), T_dec(M, e, 0.01)
    lab = rf"$M_{{A'}}={M}$, $\epsilon=10^{{{int(np.log10(e))}}}$"
    ax.plot(t1, dn(t1), mk, color="C1", ms=7, label=lab)
    ax.plot(td, dn(td), mk, mfc="none", color="C1", ms=7)
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlim(1e-2, 1e3); ax.set_ylim(0.04, 2)
ax.set_xlabel(r"$T_{\mathrm{dec}}$ (GeV)"); ax.set_ylabel(r"$\Delta N_{\mathrm{eff}}$")
ax.legend(frameon=False, fontsize=11.5, loc="upper right")
fig.tight_layout(); fig.savefig(sys.argv[2])
