# Figs. 4 and 5 of arXiv:2506.04718

This directory scans the two-component case: a Majorana main component with $M_M = 30$ GeV and a Dirac component with $M_D = M_{Z'}/2 - 0.1$ GeV. Both runs use $M_{h_X} = 70$ GeV and $\sin\alpha = 0$.

- `f4.par`: $M_{Z'} = 30$ GeV, $\epsilon = 10^{-3}$ and $M_D = 14.9$ GeV (Fig. 4).
- `f5.par`: $M_{Z'} = 5$ GeV, $\epsilon = 5\times10^{-4}$ and $M_D = 2.4$ GeV (Fig. 5).

$\log_{10}g_X$ runs from −4 to −1 in steps of 0.025 (`f4.grid`, `f5.grid`).

To run the scans, use the driver `../fig2/scan.c`:
```bash
./scan f4.par < f4.grid > scan_f4.txt
```

To make the plots:
```bash
python plot_fig45.py . .
```
This writes `omegas_f4_repro.pdf`, `SIeff_f4_repro.pdf`, `omegas_f5_repro.pdf` and `SIeff_f5_repro.pdf`. Here $\sigma_{\mathrm{SI,eff}} = \sigma_{\mathrm{SI},p}\,\Omega_{\mathrm{Dirac}}h^2/0.12$.

The LZ line is the LZ 2024 limit at $M_D$ (arXiv:2410.17036), as tabulated in micrOMEGAs. That table starts at 9 GeV, so Fig. 5 has no LZ line.
