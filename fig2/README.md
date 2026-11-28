# Fig. 2 of arXiv:2506.04718

This directory reproduces Fig. 2 of arXiv:2506.04718, Dirac dark matter in the $M_{\mathrm{DM}}$–$g_X$ plane. The figure shows:
- the line $\Omega_{\mathrm{total}}h^2 = 0.12$ (black);
- contours of $\sigma_{\mathrm{SI},p}$ in pb (red, dashed);
- the LZ 2024 bound on $g_X$ (green).

The parameters are $M_{h_X} = 70$ GeV, $\sin\alpha = 0$ and $M_M = M_{Z'}/2 - 0.1$ GeV:
- `a.par`: $M_{Z'} = 10$ GeV and $\epsilon = 10^{-6}$ (left panel);
- `d.par`: $M_{Z'} = 30$ GeV and $\epsilon = 5\times10^{-6}$ (right panel).

To run it:
1. Copy `scan.c` into the built `U1X` project.
2. Compile it with `make main=scan.c`.
3. Feed it lines of `MDm gX`:
   ```bash
   ./scan fig2/a.par < grid.txt > out_a_0.txt
   ```
4. Plot from the saved scans:
   ```bash
   python plot_fig2.py . .
   ```

`scan_a.txt.gz` and `scan_d.txt.gz` hold the scans from micrOMEGAs 7.1.1 used for the PDFs. $M_{\mathrm{DM}}$ runs over 5–51 GeV in 0.5 GeV steps, and in 0.1 GeV steps near $M_{Z'}/2$ and $M_{h_X}/2$. $\log_{10}g_X$ runs from −4.2 to −0.8 in steps of 0.05.

The LZ line is the $g_X$ at which $\sigma_{\mathrm{SI},p}$, which scales as $g_X^2$, equals the LZ 2024 limit (arXiv:2410.17036). It is not rescaled by the Dirac fraction.
