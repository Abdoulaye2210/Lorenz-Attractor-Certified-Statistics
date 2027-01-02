# Certified statistics for a model of the Lorenz attractor

Programs and data for the paper

> Abdoulaye Thiam, **Certified Lyapunov exponent, mixing, and central limit theorem for a model of the Lorenz attractor**, preprint, 2026. The PDF (72 pages) is on [ResearchGate](https://www.researchgate.net/publication/420168792_Certified_Lyapunov_exponent_mixing_and_central_limit_theorem_for_a_model_of_the_Lorenz_attractor).

Author: Abdoulaye Thiam, School of Mathematics and Natural Sciences, Allen University, Columbia, SC 29204, USA, athiam@allenuniversity.edu

The companion paper has its own repository, [Lorenz-Maps-Regularity-and-Response](https://github.com/Abdoulaye2210/Lorenz-Maps-Regularity-and-Response):

> Abdoulaye Thiam, **Sharp regularity of invariant densities and higher-order response for expanding Lorenz maps**, preprint, 2026. The PDF (120 pages) is on [ResearchGate](https://www.researchgate.net/publication/420240823_Sharp_regularity_of_invariant_densities_and_higher-order_response_for_expanding_Lorenz_maps).

<p align="center"><img src="paper/overview.png" width="720" alt="Simulation of the Lorenz flow and the certified normal laws"></p>

The content of Figure 8.5 of the paper. Histograms of the 53376 values of (a) the finite time Lyapunov exponent and (b) the mean of $`z`$ over intervals of 15000 time units, from simulations of the Lorenz equations at $`\rho = 28`$, and the normal densities with the certified means and variances. The program `paper/overview.py` draws this picture.

## Abstract of the paper

The basic statistics of the Lorenz attractor, such as its largest Lyapunov exponent, are known from simulations and from periodic orbits but, as far as we know, not with proved error bounds. We prove such bounds for an explicit one-dimensional map that reproduces the quotient map of the Lorenz equations at the classical parameters. We show that its absolutely continuous invariant measure is unique and exponentially mixing, and we enclose the Lyapunov exponent of the suspension flow over this map, the mean return time and the mean of the third coordinate to about seven digits. We also prove a central limit theorem with a certified covariance matrix. It shows that the exponent over a long time and the mean of the third coordinate are almost perfectly anticorrelated, a fact that we have not found in the literature. All values, including those at four other Rayleigh numbers, agree with new simulations of the Lorenz flow. Our method combines Lasota–Yorke inequalities for iterates of the map with a coarse Ulam discretisation, which certifies the speed of mixing, and a fine piecewise linear density, whose error is controlled by the norm and the variation of its residual. We prove that it succeeds for every uniformly expanding and mixing Lorenz-like map of the class considered, and that its error decreases almost quadratically with the number of cells. Finally we prove that every odd map of the same form in an explicit neighbourhood is exponentially mixing, and we bound the change of its statistics. These bounds reduce an enclosure of the Lyapunov exponent of the Lorenz attractor to the smoothness of its quotient map and to a finite list of inequalities, which hold in our computations but which we do not prove. The companion paper determines the exact regularity of the invariant densities and their dependence on parameters, and tests its theorems on the map constructed here.

## The paper in short

The paper gives a method that computes statistics of one-dimensional Lorenz-like maps with proved error bounds. It is applied to an explicit map $`f_L`$ that reproduces the quotient map of the Lorenz equations at the classical parameters. The absolutely continuous invariant measure of $`f_L`$ is unique and exponentially mixing, and for the suspension flow over $`f_L`$ the paper proves the following values (Theorem 1.1).

| Quantity | Certified enclosure |
|---|---|
| largest Lyapunov exponent | [0.90563248, 0.90563263] |
| mean of $`z`$ | [23.5498960, 23.5498968] |
| mean return time | [0.751073758, 0.751073774] |

The certified values concern the explicit map $`f_L`$ and the flow over it. The paper states precisely which hypotheses are missing for a theorem about the Lorenz equations themselves.

## Contents

| Folder | Contents |
|---|---|
| `model/` | Coefficients of the maps $`f_\rho`$, $`r_\rho`$, $`Z_\rho`$ for $`\rho`$ = 27.5, 27.75, 28, 28.25, 28.5 (`model_*.json`; decimal numbers that are taken as exact), the test maps (`exact_*.json`), the fits (`fit.py`, `fits.json`) and older checks without error bounds (`*_np.py`, `sens.py`) |
| `rigorous/` | The certified programs in C (interval arithmetic with directed rounding, MPFR for powers and logarithms) and their assembly in Python (mpmath.iv); `check_arb.py` is an independent check in ball arithmetic (python-flint) |
| `runs/` | The output of all programs, one folder for each map. Of the binary files only the densities `rho28/w_4096.bin` and `rho28/w_1048576.bin` are included; the programs write the others again |
| `simulations/` | Growth rates and time averages of $`z`$ for 53376 batches of 15000 time units at each $`\rho`$ (columns: exponent, mean of $`z`$; eight orbits in turn) |
| `lorenz_numerics/` | Computation of the quotient map and the first simulation (C programs and data) |
| `paper/` | The programs that write the numbers, tables and figures of the paper, and their output (`figs/`, one PDF file for each panel; `tab_*.tex`; `numbers*.tex`). The manuscript itself is not included; its PDF is on [ResearchGate](https://www.researchgate.net/publication/420168792_Certified_Lyapunov_exponent_mixing_and_central_limit_theorem_for_a_model_of_the_Lorenz_attractor). |

## How to repeat the computations

Install the Python packages with `pip install -r requirements.txt`. The certified programs need gcc, MPFR and GMP.

1. `bash rigorous/run_all.sh` proves Theorem 1.1 (about three minutes on two cores). Set `MPFR_INC` to the folder of `mpfr.h` and `LIBS` to the linker options if MPFR is not in the standard place.
2. `bash rigorous/run_more.sh` repeats all other certified computations (about two hours): Theorems 1.2, 1.3 and 1.4, Tables 8.1 to 8.4, 9.1 and 10.1.
3. In `paper/`: `gen_tex.py`, `gen_compare.py` and `gen_new.py` write the numbers and tables, and `make_figs.py` draws the figures (LaTeX is needed for the labels).
4. Actual errors, in floating point: `decay_example.py` (Figure 8.1), `test_errors.py` (Table 9.1) and `mesh_errors.py FOLDER` (Table 8.1), where FOLDER is the folder `adapted_mesh` of the repository [Lorenz-Maps-Regularity-and-Response](https://github.com/Abdoulaye2210/Lorenz-Maps-Regularity-and-Response). The last two need the binary files of step 2.
5. `rigorous/check_formulas.py` tests formulas and inequalities in the proofs in floating point. This is a check against misprints; no proof uses it. `rigorous/check_ly.py` compares the Lasota-Yorke constants of the maps $`f_\rho`$ with sampled values; this is not a proof either.
6. `paper/check_text.py` compares the numbers that are typed in the text of the paper with the data, and `paper/check_figs.py` compares the plotted points with the tables and with independent evaluations. Both need the LaTeX source of the paper, `lorenz_certified.tex`, in the folder `paper/`.

## Programs in `rigorous/`

| Program | Purpose |
|---|---|
| `verify.c` | shape of the map |
| `ly.c` | Lasota-Yorke constants |
| `ulamc.c` | coarse operator, constants $`C_k`$ and $`E_k`$ |
| `fine.c` | density and residual |
| `obs.c` | integrals of the observables |
| `var.c` | functions $`v_X`$, $`v_Y`$ and integrals for the covariance |
| `vpm.c` | the number $`V_{\pm}`$ |
| `assemble.py`, `assemble_var.py`, `assemble_stab.py` | final interval computations |
| `run_model.py` | runs the chain for one map |
| `nbhd.sh` | constants for the neighbourhood of $`f_L`$ |
| `outward.py` | decimal ends of intervals, rounded outwards |
| `model.h`, `exact.h`, `dia.h`, `common.h` | evaluation of the maps and interval arithmetic |

Appendix B of the paper says which program proves what.

## Figures and tables

All figures are drawn by `paper/make_figs.py`.

| Figure | Panels in `paper/figs/` | Data |
|---|---|---|
| 7.1 | `constants_a`, `constants_b` | `runs/rho28/ly_12_1e-4.txt`, `runs/rho28/decay_16384.txt` |
| 7.2 | `density` | `runs/rho28/w_1048576.bin` |
| 8.1 | `mix_a`, `mix_b` | `runs/rho28/decay_example.json` |
| 8.2 | `mesh_a`, `mesh_b` | `runs/mesh_errors.json`, `runs/rho28/certified_16384_*.json` |
| 8.3 | `five_a`, `five_b` | `runs/five.json` |
| 8.4 | `resolvent_a`, `resolvent_b` | `runs/rho28/v_sub.npy` |
| 8.5 | `clt_a`, `clt_b` | `simulations/sim_28.npy`, `runs/five.json` |
| 9.1 | `tests_a`, `tests_b` | `runs/test_errors.json`, `runs/exact_2`, `runs/exact_3`, `runs/exact_4` |
| 11.1 | `section` | `lorenz_numerics/section.npz` |
| 11.2, 11.3 | `model_a`, `fit_a`, `roof_a`, `roof_b` | `model/model.json`, `model/oos.txt`, `lorenz_numerics/quot_data.txt` |

| Table | File in `paper/` | Written by |
|---|---|---|
| 7.1, 7.2, A.1 | `tab_ly`, `tab_decay`, `tab_coeffs` | `gen_tex.py` |
| 8.1, 8.2, 8.3, 8.4 | `tab_mesh`, `tab_fiveconst`, `tab_five`, `tab_cov` | `gen_new.py` |
| 9.1, 10.1 | `tab_tests`, `tab_nbhd` | `gen_new.py` |
| 11.1 | `tab_compare` | `gen_compare.py`, `gen_new.py` |

## Software

The results were computed on Linux (x86-64) with gcc 13.3, MPFR 4, GMP 6, Python 3.13, NumPy 2.5, SciPy 1.18, Matplotlib 3.11, mpmath 1.3 and python-flint 0.9. The figures need TeX Live 2023 or later. The certified programs change the rounding mode of the processor, so they must be compiled with the options in `rigorous/build.sh`.

## How to cite

Please cite the paper, and this repository if you use the programs or the data.

```bibtex
@misc{Thiam2026Certified,
  author = {Thiam, Abdoulaye},
  title  = {Certified {L}yapunov exponent, mixing, and central limit theorem for a model of
            the {L}orenz attractor},
  year   = {2026},
  note   = {Preprint},
  url    = {https://www.researchgate.net/publication/420168792}
}

@misc{Thiam2026CertifiedCode,
  author       = {Thiam, Abdoulaye},
  title        = {Certified statistics for a model of the {L}orenz attractor: programs and
                  data},
  year         = {2026},
  howpublished = {\url{https://github.com/Abdoulaye2210/Lorenz-Attractor-Certified-Statistics}}
}
```

## Licence

© 2026 Abdoulaye Thiam. The programs, the data, the tables and the figures of this repository are under the [Creative Commons Attribution 4.0 International license](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0), see the file `LICENSE`. Everybody may use, change and share them, on the condition that the author is named.
