"""Relic line, LZ edge, thermalization edge and Delta N_eff for the minimal
chiral U(1)_X model (charges 2, 4, -7, -9, 10), from the scan5 grids.

Usage: python analyze.py SCAN_DIR DHS.thg OUT_DIR
Reads scan_M{10,30}_r{1.2,1.5,1.9}.txt (columns of scan5.c, eps = 1e-6) and writes
band.txt, relic.pdf and band.pdf.

* Relic line: Omega_A h^2 + Omega_B h^2 = 0.12, log-interpolated in g_X at each M_A
  (annihilation into the SM is suppressed by eps^2, so the line does not depend on eps).
* Direct-detection edge (LZ, and XENONnT/PandaX-4T below 9 GeV): (Z/A)^2 sum_i (Omega_i/Omega) sigma_i / sigma_LZ(M_i) = 1, with sigma_i proportional
  to eps^2 and (Z/A)^2 for xenon because the A' couples to protons only.
* Thermalization edge: the smallest eps for which Gamma_ID > H at some T
  (factors of Fig. 1 of arXiv:2506.04718, as in the companion notes).
* Delta N_eff = (10.75/g*s(T1))^(4/3) (g*s,DS(T1)/(7/4))^(4/3): one massless fermion, heated by the
  dark states still relativistic at T1 (cosmology/dsheat.py).
"""
import glob
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cosmology"))
from dsheat import heating, xi_T

scan_dir, thg, out_dir = sys.argv[1:4]

# LZ 2024 SI limit (arXiv:2410.17036), 90% CL, per nucleon in pb: HEPData ins2841863,
# table "SI cross section" (doi:10.17182/hepdata.155182.v2/t1), 9 GeV to 10 TeV.
LZ_M = np.array([9., 11, 13, 16, 17, 19, 21, 23, 26, 29, 32, 36, 40, 43, 46, 65, 91, 129,
                 182, 256, 361, 508, 1008, 2000, 5000, 10000])
LZ_S = 1e36 * np.array([9.797e-47, 2.640e-47, 1.214e-47, 5.857e-48, 5.045e-48, 3.919e-48,
                        3.265e-48, 2.911e-48, 2.581e-48, 2.428e-48, 2.293e-48, 2.212e-48,
                        2.182e-48, 2.218e-48, 2.268e-48, 2.546e-48, 3.215e-48, 4.209e-48,
                        5.534e-48, 8.154e-48, 1.097e-47, 1.546e-47, 3.056e-47, 5.733e-47,
                        1.445e-46, 2.930e-46])


# A' exchange couples to protons only: the xenon rate is (Z/A)^2 of the
# isospin-symmetric one that the LZ limit assumes.
ISO = (54 / 131.29)**2


# Below 9 GeV: XENONnT 2024 (arXiv:2409.17868, data release limits/XENONnT_2024_SI.csv, 3-12 GeV)
# and PandaX-4T 259 days (arXiv:2507.11930, curve of NRLimits_251222.pdf in the arXiv source,
# normalized to 1.1e-43 cm^2 at 3 GeV), in cm^2; see lowmass_dd.py.
XE_M = np.arange(3, 13.)
XE_S = np.array([8.674e-42, 1.294e-43, 1.328e-44, 2.532e-45, 7.523e-46, 3.289e-46,
                 2.015e-46, 1.455e-46, 1.213e-46, 9.788e-47])
PX_M = np.array([2.0, 2.161, 2.321, 2.482, 2.642, 2.803, 2.963, 3.124, 3.284, 3.472, 3.712,
                 3.953, 4.274, 4.729, 6.442, 7.191, 8.074, 10.0])
PX_Y = np.array([112.35, 141.9, 168.07, 191.12, 211.28, 228.79, 243.9, 256.85, 267.88, 278.65,
                 289.75, 298.52, 307.91, 318.57, 354.31, 366.87, 379.41, 403.09])
PX_S = 10**(-42.959 - (PX_Y - 246.9) / 71.85)  # 71.85 points per decade


def lz(M):
    """Strongest SI limit per nucleon in pb: LZ 2024 from 9 GeV, XENONnT 2024 and PandaX-4T below."""
    M = np.asarray(M, float)
    c = np.array([np.exp(np.interp(M, LZ_M, np.log(LZ_S), left=np.nan, right=np.nan))]
                 + [1e36 * np.exp(np.interp(M, m, np.log(s), left=np.nan, right=np.nan))
                    for m, s in ((XE_M, XE_S), (PX_M, PX_S))])
    return np.where(np.all(np.isnan(c), axis=0), np.nan, np.nanmin(np.where(np.isnan(c), np.inf, c), axis=0))


# thermal history
d = np.loadtxt(thg)
d = d[d[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(d[:, 0]), d[:, 1])
MP, GSTAR, ALPHA_Y = 2.435e18, 106.75, 0.357**2 / (4 * np.pi)
H = lambda T: np.sqrt(np.pi**2 * GSTAR / 90) * T**2 / MP


def lnratio(T, M, eps):
    """log(Gamma_ID/H) with the factors of the companion notes, T < M branch."""
    x = M / T
    g0 = ALPHA_Y * eps**2 * M / 6
    return np.log(1.076 * g0 * x**1.5) - x - np.log(H(T))


def T1(M, eps):
    """Lower edge of the window: the crossing below the peak of Gamma_ID/H."""
    Ts = np.logspace(np.log10(M / 200), np.log10(M / 1.5), 400)
    tp = Ts[np.argmax([lnratio(T, M, eps) for T in Ts])]
    return brentq(lambda T: lnratio(T, M, eps), M / 200, tp)


def eps_min(M):
    Ts = np.logspace(np.log10(M / 100), np.log10(M / 1.5), 400)
    peak = max(lnratio(T, M, 1.0) for T in Ts)  # ratio scales as eps^2
    return np.exp(-peak / 2)


dneff = lambda T: (10.75 / hs(T))**(4 / 3)


def xi_fo(M, T1v, MA, MB, MZ, xf=20.0):
    """xi = T_DS/T at the freeze-out of a component of mass M (1 if before T1), heated dark bath."""
    x = 1.0
    for _ in range(30):
        Tf = M / (xf * x)
        if Tf >= T1v:
            return 1.0
        x = xi_T(Tf, T1v, hs, MA, MB, MZ)
    return x

EPS_PANEL = {10: 1e-6, 30: 5e-6}
rows_out = []
xi_rows = []
plt.rcParams.update({"font.size": 12, "mathtext.fontset": "cm"})
figR, axR = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
figB, axB = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
for k, M in enumerate((10, 30)):
    emin = eps_min(M)
    for r, c in (("1.2", "C0"), ("1.5", "C1"), ("1.9", "C4")):
        f = f"{scan_dir}/scan_M{M}_r{r}.txt"
        if not os.path.exists(f):
            continue
        a = np.array([list(map(float, l.split())) for l in open(f) if len(l.split()) == 12])
        a = a[np.isfinite(a[:, 5])]
        line = []
        for ma in np.unique(a[:, 0]):
            b = a[a[:, 0] == ma]
            b = b[np.argsort(b[:, 2])]
            lo = np.log(b[:, 5]) - np.log(0.12)
            s = np.where(np.diff(np.sign(lo)) != 0)[0]
            if not len(s):
                continue
            i = s[-1]  # largest g_X crossing: the thermal relic branch
            t = lo[i] / (lo[i] - lo[i + 1])
            lg = np.log10(b[i, 2]) + t * (np.log10(b[i + 1, 2]) - np.log10(b[i, 2]))
            interp = lambda col: np.exp(np.log(b[i, col]) + t * (np.log(b[i + 1, col]) - np.log(b[i, col])))
            om, oa, ob = interp(5), interp(6), interp(7)
            sa, sb = interp(8), interp(9)
            mb = b[0, 1]
            Rlz = ISO * ((oa / om) * sa / lz(ma) + (ob / om) * sb / lz(mb))
            emax = 1e-6 / np.sqrt(Rlz) if np.isfinite(Rlz) else np.nan
            T1lo = T1(M, emin * 1.0001)
            T1hi = T1(M, emax) if np.isfinite(emax) and emax > emin else np.nan
            line.append((ma, mb, 10**lg, oa / om, emin, emax, T1lo, T1hi, dneff(T1lo) * heating(T1lo, ma, mb, M),
                         dneff(T1hi) * heating(T1hi, ma, mb, M) if np.isfinite(T1hi) else np.nan))
        line = np.array(line)
        # xi < 1 correction at the scan value eps = 1e-6: Omega_i -> xi(T_f,i) Omega_i
        t1 = T1(M, 1e-6)
        lx = []
        for ma in np.unique(a[:, 0]):
            b = a[a[:, 0] == ma]
            b = b[np.argsort(b[:, 2])]
            om = xi_fo(ma, t1, ma, b[0, 1], M) * b[:, 6] + xi_fo(b[0, 1], t1, ma, b[0, 1], M) * b[:, 7]
            lo = np.log(om) - np.log(0.12)
            s = np.where(np.diff(np.sign(lo)) != 0)[0]
            if len(s):
                i = s[-1]
                t = lo[i] / (lo[i] - lo[i + 1])
                lx.append((ma, np.log10(b[i, 2]) + t * (np.log10(b[i + 1, 2]) - np.log10(b[i, 2]))))
        lx = np.array(lx)
        axR[k].plot(lx[:, 0], lx[:, 1], color=c, ls="--", lw=1)
        xi_rows.extend((M, float(r), m, g) for m, g in lx)
        for row in line:
            rows_out.append((M, float(r)) + tuple(row))
        axR[k].plot(line[:, 0], np.log10(line[:, 2]), color=c, label=rf"$M_B/M_A={r}$")
        axB[k].plot(line[:, 0], line[:, 5], color=c, label=rf"$\epsilon_{{\max}}$, $M_B/M_A={r}$")
    # sigma_SI,p of Psi_A (pb) and the LZ line, as Fig. 3 of the companion notes:
    # sigma scales as (g_X eps)^2, so sigma_A = c_A(M_A) g_X^2 (eps/1e-6)^2 at the panel eps
    eps_p = EPS_PANEL[M]
    a = np.array([list(map(float, l.split())) for l in open(f"{scan_dir}/scan_M{M}_r1.5.txt") if len(l.split()) == 12])
    mas = np.unique(a[:, 0])
    cA = np.array([np.median(a[a[:, 0] == m, 8] / a[a[:, 0] == m, 2]**2) for m in mas]) * (eps_p / 1e-6)**2
    lgg = np.linspace(-4, 0, 200)
    sig = np.log10(cA[None, :]) + 2 * lgg[:, None]
    cs = axR[k].contour(mas, lgg, sig, levels=np.arange(-15, -7), colors="#b2182b", linestyles="--", linewidths=0.9)
    axR[k].clabel(cs, fmt=lambda v: rf"$10^{{{v:.0f}}}$", fontsize=8)
    ok = mas >= PX_M[0]
    axR[k].plot(mas[ok], 0.5 * np.log10(lz(mas[ok]) / (ISO * cA[ok])), color="#1a9850", lw=1.8)
    axR[k].text(0.97, 0.04, rf"$\epsilon={eps_p/1e-6:g}\times10^{{-6}}$", transform=axR[k].transAxes, ha="right", fontsize=10)
    axB[k].axhline(emin, color="k", ls="--", lw=1)
    axB[k].text(10.5, emin * 1.3, r"$\epsilon_{\min}$ (thermalization)", fontsize=10)
    axR[k].set_title(rf"$M_{{A'}}={M}\,$GeV")
    axB[k].set_title(rf"$M_{{A'}}={M}\,$GeV")
    for ax in (axR[k], axB[k]):
        ax.set_xlabel(r"$M_A$ (GeV)")
    axB[k].set_xscale("log"); axB[k].set_yscale("log")
axR[0].set_ylabel(r"$\log_{10}(g_X)$")
axB[0].set_ylabel(r"$\epsilon$")
axR[0].plot([], [], "k--", lw=1, label=r"$\xi<1$ correction, $\epsilon=10^{-6}$")
axR[0].plot([], [], color="#b2182b", ls="--", lw=0.9, label=r"$\sigma_{\mathrm{SI},p}(\Psi_A)$ (pb)")
axR[0].plot([], [], color="#1a9850", lw=1.8, label=r"LZ, XENONnT, PandaX-4T: $\Psi_A$ as all dark matter")
for ax in axR:
    ax.set_ylim(-4, -0.5)
figR.legend(*axR[0].get_legend_handles_labels(), frameon=False, fontsize=10, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.02))
np.savetxt(f"{out_dir}/relic_xi.txt", np.array(xi_rows), fmt="%.4g", header="MZp r MA log10gX(xi, eps=1e-6)")
axB[0].legend(frameon=False, fontsize=9)
figR.tight_layout(rect=(0, 0.12, 1, 1)); figR.savefig(f"{out_dir}/relic.pdf")
figB.tight_layout(); figB.savefig(f"{out_dir}/band.pdf")
hdr = "MZp r MA MB gX fA eps_min eps_max T1(eps_min) T1(eps_max) dNeff(eps_min) dNeff(eps_max)"
np.savetxt(f"{out_dir}/band.txt", np.array(rows_out), fmt="%.4g", header=hdr)
print(hdr)
for row in rows_out:
    if row[2] in (5, 10, 20, 40, 60, 100) or abs(np.log10(row[2]) - np.round(np.log10(row[2]) * 6) / 6) < 0.02:
        pass
for row in rows_out[::8]:
    print(" ".join("%.3g" % x for x in row))
