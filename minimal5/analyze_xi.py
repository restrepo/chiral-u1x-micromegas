"""xi < 1 correction to the two-component relic density on the (M_A', eps) plane.

Usage: python analyze_xi.py SCAN2_DIR DHS.thg OUT_DIR
Uses the theta = 0 part of the scan5b outputs and the functions of analyze2.py.

Below T1 the dark sector (nu_D, plus A' and s already Boltzmann suppressed) keeps
its own entropy, so T_DS = xi T with xi(T) = (g*s(T)/g*s(T1))^(1/3) (Eq. (FO-xi) of the
companion notes).  A component that freezes out at T_f < T1 has an abundance smaller
by xi(T_f) (Eq. (FO-relic)), with T_f fixed by x'_f = M_i/T_DS,f = 20:
T_f = M_i/(20 xi(T_f)), solved by iteration.  At each (M_A', eps) the relic line is
xi_A Omega_A(g_X) + xi_B Omega_B(g_X) = 0.12, so g_X depends on eps, and the LZ edge
is recomputed with the corrected g_X and abundance fractions.
Writes plane_xi.pdf and plane_xi.txt.
"""
import glob
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

exec(open(__file__.replace("analyze_xi.py", "analyze2.py")).read().split("a = np.vstack")[0])
XF = 20.0


def xi_fo(M, T1v, MA, MB, MZ):
    """xi at the freeze-out of a component of mass M; 1 if freeze-out precedes T1 (heated dark bath)."""
    if not np.isfinite(T1v):
        return np.nan
    x = 1.0
    for _ in range(30):
        Tf = M / (XF * x)
        if Tf >= T1v:
            return 1.0
        x = xi_T(Tf, T1v, hs, MA, MB, MZ)
    return x


a = np.vstack([np.array([list(map(float, l.split())) for l in open(f) if len(l.split()) == 20])
               for f in sorted(glob.glob(f"{scan_dir}/**/out*.txt", recursive=True))])
pl = a[a[:, 6] == 0]
EPS = np.logspace(-9, -3, 61)
rows = []
plt.rcParams.update({"font.size": 16, "xtick.labelsize": 12, "ytick.labelsize": 12, "legend.fontsize": 12, "axes.titlesize": "medium", "mathtext.fontset": "cm"})
fig, ax = plt.subplots(1, 3, figsize=(15, 4.6), sharey=True)
for k, MA in enumerate(np.unique(pl[:, 0])):
    p = pl[pl[:, 0] == MA]
    MZs = np.unique(p[:, 3])
    dlg = np.full((len(EPS), len(MZs)), np.nan)
    e0, e1 = [], []
    for j, MZ in enumerate(MZs):
        b = p[p[:, 3] == MZ]
        b = b[np.isfinite(b[:, 7]) & (b[:, 8] > 0) & (b[:, 9] > 0)]
        b = b[np.argsort(b[:, 2])]
        lg = np.log10(b[:, 2])
        em = eps_min(MZ)
        r0 = relic_point(b)
        if r0 is None:
            continue
        RZ0, _ = lz_ratios(r0)
        allowed = []
        for i, e in enumerate(EPS):
            if e <= em:
                continue
            t1 = T1(MZ, e)
            xa, xb = xi_fo(b[0, 0], t1, b[0, 0], b[0, 1], MZ), xi_fo(b[0, 1], t1, b[0, 0], b[0, 1], MZ)
            om = xa * b[:, 8] + xb * b[:, 9]
            lo = np.log(om) - np.log(0.12)
            s = np.where(np.diff(np.sign(lo)) != 0)[0]
            if not len(s):
                continue
            n = s[-1]
            t = lo[n] / (lo[n] - lo[n + 1])
            row = b[n] + t * (b[n + 1] - b[n])
            g = 10**(lg[n] + t * (lg[n + 1] - lg[n]))
            row[7], row[8], row[9] = 0.12, xa * row[8], xb * row[9]
            RZ, _ = lz_ratios(row)
            dlg[i, j] = np.log10(g / r0[2])
            ok = (e / 1e-6)**2 * RZ < 1
            allowed.append(ok)
            rows.append((MA, MZ, e, t1, xa, xb, g, r0[2], row[8] / 0.12, (e / 1e-6)**2 * RZ, ok))
        ed = [r[2] for r in rows if r[0] == MA and r[1] == MZ and r[10]]
        e1.append((MZ, max(ed) if ed else np.nan))
        e0.append((MZ, 1e-6 / np.sqrt(RZ0)))
    e0, e1 = np.array(e0), np.array(e1)
    a_ = ax[k]
    cs = a_.contourf(MZs, EPS, 100 * (10**dlg - 1), levels=np.arange(-12, 12.5, 1), cmap="RdBu_r", extend="both")
    a_.plot(e0[:, 0], e0[:, 1], "C3--", lw=1.2, label=r"LZ edge, $\xi=1$")
    a_.plot(e1[:, 0], e1[:, 1], "C3", lw=1.8, label=r"LZ edge, heated $\xi$")
    MZf = np.logspace(0, 2, 100)
    a_.plot(MZf, [eps_min(m) for m in MZf], "k--", lw=1)
    a_.set_xscale("log"); a_.set_yscale("log")
    a_.set_xlim(1, 100); a_.set_ylim(1e-9, 1e-3)
    a_.set_title(rf"$m_1={MA:g}\,$GeV, $m_2=1.5\,m_1$")
    a_.set_xlabel(r"$M_{A'}$ (GeV)")
ax[0].set_ylabel(r"$\epsilon$")
ax[0].legend(frameon=False, fontsize=12, loc="upper left")
fig.colorbar(cs, ax=ax, label=r"shift of $g_D$ on the relic line (%)", pad=0.01)
fig.savefig(f"{out_dir}/plane_xi.pdf", bbox_inches="tight")
np.savetxt(f"{out_dir}/plane_xi.txt", np.array(rows), fmt="%.4g",
           header="MA MZp eps T1 xiA xiB gX(xi) gX(xi=1) fA R_LZ allowed")
print("done")
