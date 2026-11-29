"""Dimensional estimate of the scale Lambda above which the heavier dark fermion
lives longer than tau_min, outside the window 1/2 < MA/MB < 2.

Massless-limit three-body rate of a four-fermion operator C/Lambda^n:
Gamma = M^5 * (M^k * F) / (1536 pi^3 Lambda^4 * ...), with F = O(1) set to 1.
  d = 6, (psi psi)(psi psi)/Lambda^2           : Gamma = M^5 / (1536 pi^3 Lambda^4)
  d = 7, derivative operator /Lambda^3         : Gamma = M^7 / (1536 pi^3 Lambda^6)
  d = 7, (psi psi)(psi psi) S^*/Lambda^3       : Gamma = M^5 (vS^2/2) / (1536 pi^3 Lambda^6)
"""
import numpy as np
hbar = 6.582e-25          # GeV s
tau = 1e19                # s, decaying dark matter into dark radiation, ~250 Gyr
G = hbar / tau
c = 1536 * np.pi**3
print("M[GeV]  Lambda_d6  Lambda_d7(deriv)  Lambda_d7(S*, vS=400 GeV)")
for M in (10, 30, 100, 300):
    l6 = (M**5 / (c * G))**0.25
    l7 = (M**7 / (c * G))**(1 / 6)
    l7s = (M**5 * 400**2 / 2 / (c * G))**(1 / 6)
    print(M, "%.1e %.1e %.1e" % (l6, l7, l7s))
