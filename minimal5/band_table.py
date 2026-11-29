"""Table of the eps band in the (M_Z', eps) plane: eps_min, eps_max (LZ), T1 and
Delta N_eff at both edges, from results2/plane.txt.  Usage: python band_table.py DHS.thg"""
import sys
import numpy as np
sys.argv = ["", "", sys.argv[1], ""]
src = open("analyze2.py").read().split("a = np.vstack")[0]
exec(src)
p = np.loadtxt("results2/plane.txt")
print("MA MZp gX eps_min eps_max T1(eps_min) T1(eps_max) dN(eps_min) dN(eps_max) MA/20")
for MA in (10, 30, 100):
    q = p[p[:, 0] == MA]
    for MZ in (1, 2, 3, 5, 10, 20, 30, 50, 100):
        r = q[np.argmin(abs(np.log(q[:, 1] / MZ)))]
        em, eM = eps_min(r[1]), r[4]
        t0, t1 = T1(r[1], em * 1.0001), T1(r[1], eM)
        print("%g %.3g %.3g %.2g %.2g %.3g %.3g %.3f %.3f %.2g" % (MA, r[1], r[2], em, eM, t0, t1, dneff(t0), dneff(t1), MA / 20))
