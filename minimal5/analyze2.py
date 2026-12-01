"""Second scan of the minimal chiral U(1)_X model: the (M_A', eps) plane and the
dark-scalar parameters (m_s, sin theta), from the scan5b outputs.

Usage: python analyze2.py SCAN2_DIR DHS.thg OUT_DIR
Reads out*.txt (columns of scan5b.c) and writes plane.pdf, plane.txt,
scalar.pdf and scalar.txt.

* Relic line: largest g_X with Omega_A h^2 + Omega_B h^2 = 0.12 (as in analyze.py).
* SI cross sections from the proton amplitudes: the A' part f - h scales with eps,
  the Higgs-portal part h with sin(theta); the cross term cancels between particle
  and antiparticle, so sigma = sigma_A'(eps) + sigma_H(theta).  The A' part couples to
  protons only and is compared with LZ as (Z/A)^2 sigma_A' (Appendix I of the draft).
* Plane: eps_min (thermalization), eps_max (LZ, theta = 0), and Delta N_eff at the
  decoupling temperature T_dec of cosmology/decoupling.py (inverse decay plus off-shell
  scattering, with g_X on the relic line), and the line T_dec = M_A/20 below which
  freeze-out needs the xi < 1 correction.
* Scalar: relic g_X versus m_s at sin(theta) = 0.01 and the LZ bound on sin(theta)
  at eps = eps_min.
"""
import glob
import sys

import numpy as np
import os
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


def lz(M):
    M = np.asarray(M, float)
    return np.exp(np.interp(M, LZ_M, np.log(LZ_S), left=np.nan, right=np.nan))


d = np.loadtxt(thg)
d = d[d[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(d[:, 0]), d[:, 1])
MP, GSTAR, ALPHA_Y = 2.435e18, 106.75, 0.357**2 / (4 * np.pi)
H = lambda T: np.sqrt(np.pi**2 * GSTAR / 90) * T**2 / MP


def lnratio(T, M, eps):
    x = M / T
    return np.log(1.076 * ALPHA_Y * eps**2 * M / 6 * x**1.5) - x - np.log(H(T))


def T1(M, eps):
    Ts = np.logspace(np.log10(M / 200), np.log10(M / 1.5), 400)
    lr = lnratio(Ts, M, eps)
    if lr.max() < 0:
        return np.nan
    return brentq(lambda T: lnratio(T, M, eps), M / 200, Ts[np.argmax(lr)])


def eps_min(M):
    Ts = np.logspace(np.log10(M / 100), np.log10(M / 1.5), 400)
    return np.exp(-lnratio(Ts, M, 1.0).max() / 2)


dneff = lambda T: (10.75 / hs(T))**(4 / 3)
mN = 0.939


# The A' part couples to protons only (Z + A' exchange at q^2 = 0 is the e.m. current),
# so the xenon rate is (Z/A)^2 of the isospin-symmetric one that the LZ limit assumes;
# the Higgs-portal part couples equally to protons and neutrons.
ISO = (54 / 131.29)**2


def sig(f, fb, M):
    mu = mN * M / (mN + M)
    return 4 / np.pi * 3.8937966e8 * mu**2 * (f**2 + fb**2) / 2


def relic_point(b):
    """Interpolate all columns of the rows b (one line in g_X) to the relic crossing."""
    b = b[np.isfinite(b[:, 7])]
    b = b[np.argsort(b[:, 2])]
    lo = np.log(b[:, 7]) - np.log(0.12)
    s = np.where(np.diff(np.sign(lo)) != 0)[0]
    if not len(s):
        return None
    i = s[-1]
    t = lo[i] / (lo[i] - lo[i + 1])
    row = b[i] + t * (b[i + 1] - b[i])
    row[2] = 10**(np.log10(b[i, 2]) + t * (np.log10(b[i + 1, 2]) - np.log10(b[i, 2])))
    return row


def lz_ratios(row):
    """R_Z (A' part at the scan eps) and R_H (Higgs part at the scan sin theta)."""
    MA, MB, om, oa, ob = row[0], row[1], row[7], row[8], row[9]
    f, h = row[12:16], row[16:20]
    z = f - h
    RZ = ISO * (oa / om * sig(z[0], z[1], MA) / lz(MA) + ob / om * sig(z[2], z[3], MB) / lz(MB))
    RH = oa / om * sig(h[0], h[1], MA) / lz(MA) + ob / om * sig(h[2], h[3], MB) / lz(MB)
    return RZ, RH


a = np.vstack([np.array([list(map(float, l.split())) for l in open(f) if len(l.split()) == 20])
               for f in sorted(glob.glob(f"{scan_dir}/**/out*.txt", recursive=True))])
plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})

# ---------------- (M_A', eps) plane, sin(theta) = 0
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cosmology"))
from decoupling import T_dec
pl = a[a[:, 6] == 0]
MZgrid = np.logspace(0, 2, 120)
EPS = np.logspace(-9, -2, 140)
emin = np.array([eps_min(M) for M in MZgrid])
rows = []
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
for k, MA in enumerate(np.unique(pl[:, 0])):
    p = pl[pl[:, 0] == MA]
    line = []
    for MZ in np.unique(p[:, 3]):
        r = relic_point(p[p[:, 3] == MZ])
        if r is None:
            continue
        RZ, _ = lz_ratios(r)
        line.append((MA, MZ, r[2], r[8] / r[7], 1e-6 / np.sqrt(RZ)))
    line = np.array(line)
    rows += list(line)
    gl = 10**np.interp(np.log(MZgrid), np.log(line[:, 1]), np.log10(line[:, 2]))
    cache = f"{out_dir}/plane_Tdec_MA{MA:g}.npz"  # T_dec map, reused if the relic line is unchanged
    if os.path.exists(cache) and np.allclose(np.load(cache)["gl"], gl):
        T1map = np.load(cache)["T"]
    else:
        T1map = np.array([[T_dec(M, e, g) for M, g in zip(MZgrid, gl)] for e in EPS])
        np.savez(cache, gl=gl, T=T1map)
    MB = p[0, 1]
    DNmap = dneff(T1map) * heating(T1map, MA, MB, MZgrid[None, :])
    # no contours in the non-thermalized region (eps < eps_min): only the gray band shows there
    below = EPS[:, None] < emin[None, :]
    DNmap = np.where(below, np.nan, DNmap)
    T1plot = np.where(below, np.nan, T1map)
    a_ = ax[k]
    lev = [0.06, 0.065, 0.07, 0.075, 0.08, 0.09, 0.1, 0.12, 0.15, 0.2, 0.3, 0.5]
    cs = a_.contourf(MZgrid, EPS, DNmap, levels=lev, cmap="viridis",
                     norm=matplotlib.colors.BoundaryNorm(lev, 256), extend="max")
    cl = a_.contour(MZgrid, EPS, DNmap, levels=[0.07, 0.08], colors="w", linewidths=0.8)
    # one label per white line, at a fixed height of each panel, clear of the other labels
    pos = []
    for segs in cl.allsegs:
        v = max(segs, key=len, default=np.empty((0, 2)))
        if len(v):
            pos.append(tuple(v[np.argmin(abs(np.log(v[:, 1] / {10: 3e-6, 30: 1e-6, 100: 1e-6}[MA])))]))
    a_.clabel(cl, fmt="%.2f", fontsize=12, manual=pos, inline=False)
    cb = a_.contour(MZgrid, EPS, DNmap, levels=[0.107], colors="k", linewidths=1.5)
    # labels drawn on top of the lines (inline=False): the inline cut fails on log axes
    a_.fill_between(MZgrid, 1e-9, emin, color="0.85", lw=0, zorder=2.5)
    a_.plot(MZgrid, emin, "k--", lw=1, zorder=2.6)
    a_.fill_between(line[:, 1], line[:, 4], 1e-2, color="w", alpha=0.6, lw=0)
    a_.plot(line[:, 1], line[:, 4], "C3", lw=1.5)
    # freeze-out after T1 (dark sector already decoupled): T1 > M_A/20
    ct = a_.contour(MZgrid, EPS, T1plot, levels=[MA / 20], colors="C1", linewidths=1.8, linestyles=":")
    for c, txt, col, x0 in ((cb, "0.107", "k", 60), (ct, r"$T_{\rm dec}=m_1/20$", "C1", {10: 20, 30: 30}.get(MA, 60))):
        v = max(c.allsegs[0], key=len)
        i = np.argmin(abs(np.log(v[:, 0] / x0)))
        ha, va = "center", "top" if col == "C1" else "bottom"
        if col == "C1" and MA == 100:      # steep line at the right edge: label to its left, above the 0.07 label
            i, ha, va = np.argmin(abs(np.log(v[:, 1] / 3e-6))), "right", "bottom"
        a_.text(*v[i], txt, color=col, fontsize=12, ha=ha, va=va,
                bbox=dict(fc="w", ec="none", alpha=0.7, pad=0.5))
    a_.set_xscale("log"); a_.set_yscale("log")
    a_.set_xlim(1, 100); a_.set_ylim(1e-9, 1e-2)
    a_.set_title(rf"$m_1={MA:g}\,$GeV, $m_2=1.5\,m_1$")
    a_.set_xlabel(r"$M_{A'}$ (GeV)")
    a_.text(1.2, 2e-9, "not thermalized", fontsize=13.5)
    a_.text(1.2, 2e-3, "LZ", fontsize=15, color="C3")
ax[0].set_ylabel(r"$\epsilon$")
fig.colorbar(cs, ax=ax, label=r"$\Delta N_{\rm eff}$", pad=0.01)
fig.savefig(f"{out_dir}/plane.pdf", bbox_inches="tight")
np.savetxt(f"{out_dir}/plane.txt", np.array(rows), fmt="%.4g",
           header="MA MZp gX_relic fA eps_max")

# ---------------- dark scalar: m_s and sin(theta) = 0.01
sc = a[a[:, 6] > 0]
if len(sys.argv) > 4:   # dense M_A scan around the s resonances (scans3)
    sc = np.vstack([sc] + [np.array([list(map(float, l.split())) for l in open(f) if len(l.split()) == 20])
                           for f in sorted(glob.glob(f"{sys.argv[4]}/out*.txt"))])
rows = []
fig, ax = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True)
for k, MZ in enumerate(np.unique(sc[:, 3])):
    em = eps_min(MZ)
    for j, ms in enumerate(np.unique(sc[:, 5])):
        p = sc[(sc[:, 3] == MZ) & (sc[:, 5] == ms)]
        line = []
        for MA in np.unique(p[:, 0]):
            r = relic_point(p[p[:, 0] == MA])
            if r is None:
                continue
            RZ, RH = lz_ratios(r)
            # sigma_H scales as (sin theta cos theta)^2; small-angle bound at eps = eps_min
            sth = 0.01 * np.sqrt(max(1 - RZ * (em / 1e-6)**2, 0) / RH) if np.isfinite(RH) else np.nan
            # g_X at which the two-component LZ ratio at eps = 1e-6, sin theta = 0.01 reaches 1,
            # with the abundance fractions of the relic point (both parts scale as g_X^2)
            line.append((MZ, ms, MA, r[2], r[8] / r[7], sth, r[2] / np.sqrt(RZ + RH)))
        line = np.array(line)
        rows += list(line)
        ax[0, k].plot(line[:, 2], np.log10(line[:, 3]), color=f"C{j}", label=rf"$m_s={ms:g}\,$GeV")
        ok = line[:, 2] >= LZ_M[0]
        ax[0, k].plot(line[ok, 2], np.log10(line[ok, 6]), color=f"C{j}", ls="--", lw=1)
        ax[1, k].plot(line[:, 2], line[:, 5], color=f"C{j}")
    ax[0, k].set_title(rf"$M_{{A'}}={MZ:g}\,$GeV, $m_2=1.5\,m_1$, $\sin\theta=0.01$", fontsize=14)
    ax[1, k].set_yscale("log")
    ax[1, k].set_xscale("log")
    ax[1, k].set_xlabel(r"$m_1$ (GeV)")
ax[0, 0].set_ylabel(r"$\log_{10} g_D$ (relic)")
ax[1, 0].set_ylabel(r"LZ bound on $|\sin\theta|$")
ax[0, 0].plot([], [], "k--", lw=1, label=r"LZ, $\epsilon=10^{-6}$")
ax[0, 0].legend(frameon=False, fontsize=12)
for a_ in ax[0]:
    a_.set_ylim(-3.2, -0.8)
fig.tight_layout()
fig.savefig(f"{out_dir}/scalar.pdf")
np.savetxt(f"{out_dir}/scalar.txt", np.array(rows), fmt="%.4g",
           header="MZp ms MA gX_relic fA sin_theta_max(eps=eps_min) gX_LZ(eps=1e-6)")
print("done")
