"""Upper edge eps_max below the 9 GeV start of the LZ curve, from the low-mass xenon searches.

Usage: python lowmass_dd.py SCAN_DIR
Same evaluation as analyze.py (relic line at eps = 1e-6, (Z/A)^2 of xenon, both components
weighted by their abundances), with the limit taken as the strongest of
* XENONnT 2024 SI, 3-12 GeV (arXiv:2409.17868; github.com/XENONnT/light_wimp_data_release,
  limits/XENONnT_2024_SI.csv, column upper_limit_cm2);
* PandaX-4T 259 days SI, 2-10 GeV (arXiv:2507.11930), read off the vector paths of the blue
  curve of NRLimits_251222.pdf in the arXiv source and normalized to the quoted 1.1e-43 cm^2 at 3 GeV;
* LZ 2024, 9-13 GeV (first points of the curve in analyze.py).
DarkSide-50 is up to a factor 6 stronger between 2 and 2.4 GeV and is not included.
"""
import gzip
import sys

import numpy as np

ISO = (54 / 131.29)**2
XE_M = np.arange(3, 13.)
XE_S = np.array([8.674e-42, 1.294e-43, 1.328e-44, 2.532e-45, 7.523e-46, 3.289e-46,
                 2.015e-46, 1.455e-46, 1.213e-46, 9.788e-47])
PX_M = np.array([2.0, 2.161, 2.321, 2.482, 2.642, 2.803, 2.963, 3.124, 3.284, 3.472, 3.712,
                 3.953, 4.274, 4.729, 6.442, 7.191, 8.074, 10.0])
PX_Y = np.array([112.35, 141.9, 168.07, 191.12, 211.28, 228.79, 243.9, 256.85, 267.88, 278.65,
                 289.75, 298.52, 307.91, 318.57, 354.31, 366.87, 379.41, 403.09])
PX_S = 10**(-42.959 - (PX_Y - 246.9) / 71.85)  # 71.85 points per decade
LZ_M = np.array([9., 11, 13])
LZ_S = np.array([9.797e-47, 2.640e-47, 1.214e-47])


def limit(M):
    """Strongest SI limit per nucleon in pb, nan outside 2-13 GeV."""
    c = [np.exp(np.interp(M, m, np.log(s), left=np.nan, right=np.nan))
         for m, s in ((XE_M, XE_S), (PX_M, PX_S), (LZ_M, LZ_S))]
    c = [x for x in c if np.isfinite(x)]
    return min(c) * 1e36 if c else np.nan


scan_dir = sys.argv[1]
for M in (10, 30):
    for r in ("1.2", "1.5", "1.9"):
        a = np.array([list(map(float, l.split())) for l in gzip.open(f"{scan_dir}/scan_M{M}_r{r}.txt.gz", "rt")
                      if len(l.split()) == 12])
        a = a[np.isfinite(a[:, 5])]
        out = []
        for ma in np.unique(a[:, 0]):
            if ma > 9:
                continue
            b = a[a[:, 0] == ma]
            b = b[np.argsort(b[:, 2])]
            lo = np.log(b[:, 5]) - np.log(0.12)
            s = np.where(np.diff(np.sign(lo)) != 0)[0]
            if not len(s):
                continue
            i = s[-1]
            t = lo[i] / (lo[i] - lo[i + 1])
            f = lambda col: np.exp(np.log(b[i, col]) + t * (np.log(b[i + 1, col]) - np.log(b[i, col])))
            om, oa, ob, sa, sb = f(5), f(6), f(7), f(8), f(9)
            R = ISO * ((oa / om) * sa / limit(ma) + (ob / om) * sb / limit(b[0, 1]))
            out.append(f"{ma:.1f}:{1e-6 / np.sqrt(R):.1e}")
        print(f"M_Z'={M} M_B/M_A={r} eps_max:", " ".join(out))
