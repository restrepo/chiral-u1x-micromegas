"""Delta N_eff at both edges of the eps band on the relic lines of results/band.txt, with
T_dec from inverse decay and off-shell scattering (cosmology/decoupling.py, g_X on the relic
line) and the heating of nu_D by the dark states relativistic at T_dec (cosmology/dsheat.py).

Usage: python band_dneff.py DHS.thg            (run in minimal5/; writes results/band_dneff.txt)
"""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "cosmology"))
from decoupling import T_dec
from dsheat import heating

t = np.loadtxt(sys.argv[1])
t = t[t[:, 0] > 0][::-1]
hs = lambda T: np.interp(np.log(T), np.log(t[:, 0]), t[:, 1])
dn0 = lambda T: (10.75 / hs(T))**(4 / 3)

b = np.loadtxt("results/band.txt")
rows = []
for MZ, r, MA, MB, gX, fA, emin, emax in b[:, :8]:
    out = [MZ, r, MA, MB, gX]
    for e in (emin * 1.02, emax):
        T = T_dec(MZ, e, gX) if np.isfinite(e) else np.nan
        out += [T, dn0(T), dn0(T) * heating(T, MA, MB, MZ)] if np.isfinite(T) else [np.nan] * 3
    rows.append(out)
rows = np.array(rows)
np.savetxt("results/band_dneff.txt", rows, fmt="%.4g",
           header="MZp r MA MB gX Tdec(eps_min) dN0(eps_min) dN(eps_min) Tdec(eps_max) dN0(eps_max) dN(eps_max)"
                  "   (dN0: one massless fermion; dN: with the heating by Psi_A, Psi_B, A')")
for MZ in (10, 30):
    q = rows[rows[:, 0] == MZ]
    for cut in (2, 9):
        s = q[q[:, 2] >= cut]
        v = np.concatenate([s[:, 7], s[:, 10]])
        v0 = np.concatenate([s[:, 6], s[:, 9]])
        print(f"M_A'={MZ} M_A>={cut}: dN {np.nanmin(v):.3f}-{np.nanmax(v):.3f} (unheated {np.nanmin(v0):.3f}-{np.nanmax(v0):.3f}), "
              f"Tdec(eps_min) {np.nanmin(s[:, 5]):.2f}-{np.nanmax(s[:, 5]):.2f}, Tdec(eps_max) {np.nanmin(s[:, 8]):.2f}-{np.nanmax(s[:, 8]):.2f}")
    s = q[q[:, 1] == 1.5]
    ok = s[:, 7] < 0.107
    print(f"   r=1.5: lower edge allowed for M_A >= {s[ok, 2].min():.1f} GeV" if ok.any() else "   lower edge excluded everywhere")
