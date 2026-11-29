"""Scattering rate f fbar -> Z'* -> dark fermions: exact Maxwell-Boltzmann average
(resonance resolved, Gondolo-Gelmini) against the mean-momentum estimate.

Prints, for M_Z' = 10 GeV, g_X = 0.01, eps = 1e-6 and f = e_R, the rates
<sigma v> n_f,eq in GeV: exact, Gamma_ID BR(Z' -> dark), exact minus that
(off-shell part) and the estimate sigma(sbar) n_f,eq with sbar = 2 <p>^2.
Rows for the old model (massless Weyl charges 7 and 8, sum Q^2 = 113) and
for the minimal model (nu_D, charge 10, sum Q^2 = 100).
"""
import numpy as np
from scipy import integrate
from scipy.special import k1, zeta
GY=0.357; aY=GY**2/(4*np.pi)
def rates(T,M,gX,eps,Q2,massless):
    G=sum((gX*q)**2 for q in massless)*M/(24*np.pi)
    gf2=(GY*eps)**2; gp2=gX**2*Q2
    sig=lambda s: gf2*gp2/(12*np.pi)*s/((s-M*M)**2+(M*G)**2)
    f=lambda s: 2*s*sig(s)*np.sqrt(s)*k1(np.sqrt(s)/T)
    smax=(M+60*T)**2 if T<M else 400*T*T
    pts=[M*M-50*M*G, M*M, M*M+50*M*G]
    I=0; edges=[0]+[p for p in pts if 0<p<smax]+[smax]
    for a,b in zip(edges[:-1],edges[1:]):
        I+=integrate.quad(f,a,b,limit=400,epsabs=0)[0]
    gam=T/(64*np.pi**4)*I
    nf=3*zeta(3)*T**3/(2*np.pi**2)
    exact=gam/nf
    gid=3*M*M*T*(gf2*M/(24*np.pi))*k1(M/T)/(2*np.pi**2)/nf
    BR=1.0
    sb=2*(7*np.pi**4/(180*zeta(3))*T)**2
    est=sig(sb)*nf
    return exact,gid*BR,exact-gid*BR,est
for Q2,ml in ((113,(7,8)),(100,(10,))):
    print("Q2",Q2)
    for T in (0.3,1,10,100,1000,3000):
        print(T," ".join("%.2g"%x for x in rates(T,10,0.01,1e-6,Q2,ml)))
