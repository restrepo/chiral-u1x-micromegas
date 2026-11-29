"""Reproduce Figs. 4 and 5 of arXiv:2506.04718 from the micrOMEGAs g_X scans (../fig2/scan.c).

Usage: python plot_fig45.py <dir with scan_f4.txt, scan_f5.txt> <out_dir>
Left panels: Omega_total h^2 and Omega_Dirac h^2; right panels: sigma_SI,eff = sigma_SI,p Omega_Dirac h^2/0.12.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# LZ 2024 SI limit (arXiv:2410.17036) as tabulated in micrOMEGAs 7.1.1 (LZ5T), in pb; starts at 9 GeV
LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.856e-48, 5.045e-48, 3.919e-48,
                        3.264e-48, 2.910e-48, 2.581e-48, 2.427e-48, 2.293e-48, 2.212e-48, 2.181e-48])

CASES = {"f4": (r"$M_{Z'}=30\,$GeV,  $\epsilon=10^{-3}$,  $M_M=30\,$GeV", "4"),
         "f5": (r"$M_{Z'}=5\,$GeV,  $\epsilon=5\times10^{-4}$,  $M_M=30\,$GeV", "5")}

src, out = sys.argv[1:3]
plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
for tag, (title, n) in CASES.items():
    d = np.loadtxt(f"{src}/scan_{tag}.txt")
    md, g, om, omD, si = d[0, 0], d[:, 1], d[:, 2], d[:, 3], d[:, 5]
    seff = si * omD / 0.12
    i = np.where(np.diff(np.sign(om - 0.12)))[0][0]
    g12 = np.exp(np.interp(np.log(0.12), np.log(om[i:i + 2][::-1]), np.log(g[i:i + 2][::-1])))
    print(f"Fig. {n}: Omega_total = 0.12 at g_X = {g12:.4g};"
          f" sigma_SI,eff there = {np.interp(np.log(g12), np.log(g), seff):.3g} pb;"
          f" max sigma_SI,eff = {seff.max():.3g} pb at g_X = {g[seff.argmax()]:.3g}")

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.loglog(g, om, "k", label=r"$\Omega_{\rm total}h^2$")
    ax.loglog(g, omD, "r--", lw=2, label=r"$\Omega_{\rm Dirac}h^2$")
    ax.axhline(0.12, color="b", ls=":", label="observed value")
    ax.set_xlim(1e-4, 1e-1)
    ax.set_xlabel(r"$g_X$")
    ax.set_title(title, fontsize=12)
    ax.legend(loc="upper right" if n == "4" else "lower left")
    fig.tight_layout()
    fig.savefig(f"{out}/omegas_{tag}_repro.pdf")

    fig, ax = plt.subplots(figsize=(6.4, 4.8))
    ax.loglog(g, seff, "k", lw=1.5, label=r"$\sigma_{\rm SI,eff}$")
    if md >= LZ_M[0]:
        lz = np.exp(np.interp(md, LZ_M, np.log(LZ_S)))
        ax.axhline(lz, color="k", ls=":", lw=2, label="LZ limit")
        print(f"   LZ limit at M_D = {md} GeV: {lz:.3g} pb")
    ax.set_xlim(1e-4, 1e-1)
    ax.set_xlabel(r"$g_X$")
    ax.set_ylabel(r"$\sigma_{\rm SI,eff}$ (pb)")
    ax.set_title(title, fontsize=12)
    ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{out}/SIeff_{tag}_repro.pdf")
