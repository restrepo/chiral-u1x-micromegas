% Vector-like U(1)_X dark sector: the simplest anomaly-free Abelian extension.
%   ~X : Dirac dark matter with U(1)_X charge QV for both chiralities  [Z2 odd]
%        and a bare (gauge-invariant) mass MDm: no coupling to the dark Higgs.
%   nX : optional massless vector-like Dirac fermion of charge QN (dark
%        radiation); QN = 0 decouples it and gives the minimal model.
% Vector-like fermions cancel every anomaly by themselves, so QV and QN are free.
% The dark Higgs phi_q (charge q = 10, as in the chiral model) only gives the
% Zp its mass, MX**2 = 2*gX**2*q**2*vq**2, and mixes with h through sa.
%
% Matching to the chiral model (P_L ~X = psi_{-1}, P_R ~X = (psi_{-9})^c):
% there the Zp coupling of ~X is gX*gamma*(V + A*g5) with V = 4, A = 5, and the
% massless fermions have Q_L**2 + Q_R**2 = 7**2 + 8**2 = 113.  QV = 4 gives the
% same vector coupling (same sigma_SI and the same s-wave annihilation through
% the s-channel Zp); QN = Sqrt(113/2) gives the same Zp -> dark radiation width.

let qphi = 10.

parameter  QV  = 4   : 'U(1)_X charge of the vector-like DM',
           QN  = 0   : 'U(1)_X charge of the massless vector-like fermion',
           MDm = 40  : 'Dirac DM mass (bare)'.

parameter  vq   = MX/(Sqrt2*gX*10) : '* dark Higgs VEV, MX**2 = 2*gX**2*q**2*vq**2',
           lamH = (ca**2*Mh**2+sa**2*MhX**2)/(2*(2*MW*SW/EE)**2) : 'Higgs quartic coupling',
           lamX = (sa**2*Mh**2+ca**2*MhX**2)/(4*vq**2)  : 'dark Higgs quartic coupling',
           lamHX= ca*sa*(Mh**2-MhX**2)/(Sqrt2*(2*MW*SW/EE)*vq) : '* Higgs portal coupling'.

spinor  '~X'/'~x':('vector-like Dirac DM', pdg 9000011, mass MDm),
        nX/NX:('dark radiation', pdg 9000013).

lterm  i*anti(psi)*gamma*(deriv - i*gX*Q*XX)*psi - M*anti(psi)*psi
   where
     psi='~X', Q=QV, M=MDm;
     psi=nX,   Q=QN, M=0.

%================== dark Higgs
let s0 = sa*h + ca*hX.
let phiX = vev(vq) + s0/Sqrt2.

lterm  deriv^mu*phiX*deriv^mu*phiX
      + gX**2*qphi**2*XX^mu*XX^mu*phiX**2.

%================== scalar potential with the Higgs portal
lterm  - lamH*(shD*shd - vevh**2/2)**2
       - lamX*(phiX**2 - vq**2)**2
       - lamHX*(shD*shd - vevh**2/2)*(phiX**2 - vq**2).
