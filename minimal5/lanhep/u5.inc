% Minimal chiral U(1)_X dark sector with a single dark-radiation fermion.
% Right-handed Weyl fermions psi_q with X charges q = 2, 4, -7, -9, 10 and a
% dark Higgs S of charge 5.  The only Yukawas are
%   y_A S psi_2 psi_{-7} + y_B S psi_4 psi_{-9} + h.c.,
% so psi_10 stays massless.  Dirac states (chiral basis, Psi = (Psi_L, Psi_R)):
%   ~A  : P_L ~A  = (psi_{-7})^c (charge 7),  P_R ~A  = psi_2 (charge 2)   [Z5 charge 2]
%   ~~B : P_L ~~B = (psi_{-9})^c (charge 9),  P_R ~~B = psi_4 (charge 4)   [Z5 charge 4]
%   nX  : P_R nX = psi_10 (charge 10); P_L nX is an inert spectator (charge 0).
% Couplings gX*gamma*(gV + gA*g5): (9/2, -5/2) for ~A, (13/2, -5/2) for ~~B,
% and 10*gamma*P_R = 5*gamma*(1 + g5) for nX.
% The prefixes ~ and ~~ make micrOMEGAs treat ~A and ~~B as two separately
% stable components; this reflects the accidental A and B numbers, and is exact
% under Z5 for 1/2 < MA/MB < 2.
% Unitary gauge: S = vq + s0/Sqrt2 with vq = v_S/Sqrt2 (notation of ../../model),
%   MX**2 = 2*gX**2*q**2*vq**2,  MA = yA*vq,  MB = yB*vq.

let qphi = 5.                      % U(1)_X charge of the dark Higgs

parameter  MAd = 40  : 'Dirac DM A mass MA = yA*vq',
           MBd = 60  : 'Dirac DM B mass MB = yB*vq'.

parameter  vq   = MX/(Sqrt2*gX*5) : '* dark Higgs VEV, MX**2 = 2*gX**2*q**2*vq**2',
           lamH = (ca**2*Mh**2+sa**2*MhX**2)/(2*(2*MW*SW/EE)**2) : 'Higgs quartic coupling',
           lamX = (sa**2*Mh**2+ca**2*MhX**2)/(4*vq**2)  : 'dark Higgs quartic coupling',
           lamHX= ca*sa*(Mh**2-MhX**2)/(Sqrt2*(2*MW*SW/EE)*vq) : '* Higgs portal coupling'.

spinor  '~A'/'~a':('Dirac DM A',   pdg 9000011, mass MAd),
        '~~B'/'~~b':('Dirac DM B', pdg 9000012, mass MBd),
        nX/NX:('dark radiation', pdg 9000013).

%================== gauge interactions: D_mu = deriv_mu - i*gX*Q*X_mu
lterm  i*anti(psi)*gamma*( (1-g5)/2*(deriv - i*gX*QL*XX)
                          +(1+g5)/2*(deriv - i*gX*QR*XX) )*psi
   where
     psi='~A',  QL=7, QR=2;
     psi='~~B', QL=9, QR=4;
     psi=nX,    QL=0, QR=10.

%================== Yukawa terms: masses and dark Higgs couplings
let s0 = sa*h + ca*hX.

lterm  -MAd*(1+s0/Sqrt2/vq)*anti('~A')*'~A'.
lterm  -MBd*(1+s0/Sqrt2/vq)*anti('~~B')*'~~B'.

%================== dark Higgs
let phiX = vev(vq) + s0/Sqrt2.

lterm  deriv^mu*phiX*deriv^mu*phiX
      + gX**2*qphi**2*XX^mu*XX^mu*phiX**2.

%================== scalar potential with the Higgs portal
lterm  - lamH*(shD*shd - vevh**2/2)**2
       - lamX*(phiX**2 - vq**2)**2
       - lamHX*(shD*shd - vevh**2/2)*(phiX**2 - vq**2).
