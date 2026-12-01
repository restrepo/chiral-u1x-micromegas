Limits on invisible decays of a dark photon, copied unchanged from Darkcast
(P. Ilten, Y. Soreq, M. Williams, W. Xue, arXiv:1801.04847; https://gitlab.com/philten/darkcast,
directory limits/, GPL-2.0-or-later). Each .lmt file gives the 90% CL upper limit on eps (the
dark-photon coupling e*eps*Q_f, eps_DP of the draft) versus the mass in GeV; the .py file has the
reference and notes. Used by ../subgev.py.

- BaBar_Lees2017lec: BaBar mono-photon, arXiv:1702.03327
- NA64_NA642019imj: NA64 missing energy, 2.84e11 EOT, arXiv:1906.00176
- NA62_CortinaGil2019nuo: NA62 pi0 -> gamma A', arXiv:1903.08767
- NA64_NA642023wbi (not from Darkcast, whose last release, v2.1 of 2023, stops at NA64:2019imj): NA64
  missing energy, 9.37e11 EOT, Phys. Rev. Lett. 131 (2023) 161801, arXiv:2307.02404. Read from the vector
  paths of the edge of the NA64 region in exclusionInvisible.pdf (Fig. 3 of the paper, arXiv source), with
  the axes calibrated on the tick labels (1e-3 to 10 GeV, eps 1e-6 to 1e-2); 90% CL, 1e-3 to 1.3 GeV.
  It is about 1.5 times below NA64_NA642019imj at every mass and replaces it in ../subgev.py.
