Limits on a dark photon decaying into SM particles, copied unchanged from Darkcast
(P. Ilten, Y. Soreq, M. Williams, W. Xue, arXiv:1801.04847; https://gitlab.com/philten/darkcast,
directory limits/, commit d627d13 of 2022-07-09, GPL-2.0-or-later, see LICENSE). Each .lmt file
gives the excluded eps (the dark-photon coupling e*eps*Q_f, eps_DP of the draft) versus the mass in
GeV: one column (lower edge, everything above is excluded) or two (lower and upper edges of a closed
region, for beam dumps and displaced searches). The .py file has the reference and notes.
LHCb_Aaij2019bvg_displaced.lmt is gzipped. Used by ../vl_subgev.py for the minimal vector-like
model, whose A' has BR(A' -> SM) = 1 when M_chi > M_A'/2.

- Prompt: BaBar_Lees2014xha, LHCb_Aaij2019bvg_prompt, NA48_Batley2015lha,
  KLOE_Anastasi2018azp_combined, A1_Merkel2014avp, APEX_Abrahamyan2011gv, CMS_CMS2019kiy,
  HPS_Adrian2018scb
- Displaced and beam dumps: LHCb_Aaij2019bvg_displaced, E137_Andreas2012mt, E141_Riordan1987aw,
  E774_Bross1989mp, Orsay_Davier1989wz, KEK_Konaka1986cb, NuCAL_Blumlein1991xh, CHARM_Tsai2019mtm,
  NA64_Banerjee2019hmi, NOMAD_Astier2001ck, PS191_Bernardi1985ny
- Electroweak precision: LEP_Fox2011fx (independent of the decays)
