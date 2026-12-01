"""Spin-independent direct-detection limits per nucleon (pb) used by analyze.py and
freezein/subgev.py."""
import numpy as np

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
