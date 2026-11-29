# Fig. 2 of arXiv:2506.04718 for a vector-like Dirac fermion

This directory holds the simplest anomaly-free version of the model, for comparison with the chiral model of the paper.

**Model:** `lanhep/vl.inc`. A Dirac fermion `~X` has the same $U(1)_X$ charge $Q_V$ for both chiralities and a bare mass. It does not couple to the dark Higgs, whose only role is to give the $Z'$ its mass, with charge $q = 10$ as in the chiral model.

**Optional massless fermion:** `nX`, a massless vector-like fermion of charge $Q_N$, stands in for the paper's dark radiation. $Q_N = 0$ gives the minimal model.

**Matching to the chiral model:** the chiral Dirac state couples to the $Z'$ as $g_X\gamma^\mu(V + A\gamma_5)$ with $V = 4$ and $A = 5$, and its massless partners have $Q_L^2 + Q_R^2 = 113$. Therefore:
- $Q_V = 4$ gives the same $\sigma_{\mathrm{SI},p}$, checked to be identical.
- $Q_N = \sqrt{113/2}$ gives the same width of the $Z'$ into dark radiation.

**Running the scans:**
1. Build a micrOMEGAs project `U1XVL` from `lanhep/source.lhp` with the same `sm.inc` as the chiral model.
2. Compile `../fig2/scan.c`, which handles both one and two dark matter components.
3. Run the scan on `a0.par`, `aN.par`, `d0.par` and `dN.par` with the grids of `../fig2`, with $\log_{10}g_X$ extended up to 0.

**Making the plots:** `python plot_vl.py . ../fig2 .` writes `vl_a.pdf` and `vl_d.pdf`. Both use the saved scans `scan_*.txt.gz`.
