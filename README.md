<img src="arts/cover.webp" alt="Cover of Shock Interactions in Hypersonic Propulsion Flows" width="280">

# Shock Interactions in Hypersonic Propulsion Flows
> When does reconstruction order pay at equal cost?

Fifth-order shock-capturing schemes resolve more per cell than second-order ones, but they cost more, and behind a captured shock every scheme converges at about first order. So for the flows that decide whether a scramjet inlet works, is the extra order worth its price?

This repository holds a two-dimensional finite-volume solver in which **only the reconstruction changes**, the pilot runs made with it, every script and figure, and a 78-page research proposal built on them.

![Mach 6 inlet: pressure, Mach number and wall pressure.](figures/inlet.png)
*The canonical inlet at Mach 6, inviscid. Top: static pressure. Centre: Mach number. Bottom: wall pressure from two schemes. The three-shock pattern repeats along the isolator.*

**Status:** pilot study for a proposal. One code, coarse grids, laminar or inviscid flow. Read [Known limitations](#known-limitations) before using a number.

## Main findings

1. **The answer depends on the interaction.** At equal cost, higher order gave nothing for the inviscid inlet, a marginal gain for the double Mach reflection, and a clear gain for a coarse-grid laminar separation.
2. **TENO pays on coarse grids.** For separation length its error is half that of MUSCL at equal cost, up to a budget of about 500 core-seconds.
3. **That advantage ends with refinement.** From about 1500 core-seconds the schemes cannot be told apart. The finest results of the three are 0.4775, 0.4776 and 0.4778.
4. **WENO-Z, of the same formal order, does not clearly pay at any budget.** "Order" is too coarse a label.
5. **For type IV shock interference no scheme wins yet.** All three give the same jet and the same peak pressure within its fluctuation. Peak *heating* is controlled by the thickness of the wall cells, not by the scheme.
6. **A "fifth-order" finite-volume scheme with one flux per face is second-order** in smooth two-dimensional flow. A transverse correction restores the order.
7. **The cost ratio decides.** Here a fifth-order step costs 2 times a second-order one. A published study with a ratio near 6 reached the opposite verdict for one-dimensional problems, and both can be right.

## Contents
- [The question](#the-question)
- [Quick start](#quick-start)
- [Repository layout](#repository-layout)
- [The solver](#the-solver)
- [Results](#results)
- [What the finer grids showed](#what-the-finer-grids-showed)
- [Type IV shock interference](#type-iv-shock-interference)
- [The canonical inlet](#the-canonical-inlet)
- [Verification](#verification)
- [Reproducing the results](#reproducing-the-results)
- [Known limitations](#known-limitations)
- [Lessons and dead ends](#lessons-and-dead-ends)
- [Next steps](#next-steps)
- [Citation and licence](#citation-and-licence)

## The question

Comparing schemes on the same grid flatters the expensive one. The fair test is the same computing time.

Let a low-order scheme L and a high-order scheme H converge at the same observed rate *q*, with error constants K_L and K_H and cost ratio R. In *d* dimensions, with a time step that shrinks like the cell size to the power *m*, H is more accurate at equal cost only if

```math
\frac{K_L}{K_H} > R^{\,q/(d+m)}
```

The left side is the ratio of errors on the same grid, so any published equal-grid comparison can be tested once R and *q* are known. For first-order convergence (q = 1, m = 1):

| Cost ratio R | 1.5 | 2 | 4 | 6 |
|---|---|---|---|---|
| one dimension | 1.22 | 1.41 | 2.00 | 2.45 |
| two dimensions | 1.14 | 1.26 | 1.59 | 1.82 |
| three dimensions | 1.11 | 1.19 | 1.41 | 1.57 |

## Quick start

Needs a C++ compiler with OpenMP and Python 3 with the packages in `requirements.txt`. The figures use LaTeX for their labels, and the proposal needs a TeX distribution.

```bash
git clone https://github.com/pardhuvarmax/shock-interactions
cd shock-interactions
pip install -r requirements.txt
make            # build bin/hoss, bin/hoss_eps and bin/hoss_cyl
make test       # exact relations, stored data, solver (seconds)
make check      # rerun four cases and compare them byte for byte with the stored fields
make figures    # regenerate the figures and tables from the stored data (minutes)
make proposal   # build the PDF
```

One case by hand, a double Mach reflection with TENO:

```bash
OMP_NUM_THREADS=4 bin/hoss case=dmr rec=4 n=120 hyb=1 out=my_run
# rec: 1 MUSCL, 2 WENO5-JS, 3 WENO5-Z, 4 TENO5
```

All options are listed at the top of `src/hoss.cpp`.

## Repository layout

| Path | Contents |
|---|---|
| `src/hoss.cpp` | The solver, one file. |
| `cases/cases.txt` | All 79 runs, one line each. |
| `scripts/run_cases.py` | Runs a case, a group or everything, and can compare with the stored fields. |
| `python/schemes_1d.py` | The four reconstructions in one dimension: dispersion, advection, shock tubes, weights. Independent of the solver. |
| `python/shock_relations.py` | Exact oblique-shock relations, inlet geometry, starting limits. |
| `python/figures_theory.py` | Figures of exact theory. |
| `python/vortex_table.py`, `double_mach.py`, `inlet.py`, `laminar_interaction.py` | Analysis and figures of each case. |
| `python/separation_limits.py` | Extrapolated separation length, error at equal cost, drift in time. |
| `python/shock_interference.py` | Type IV case: wall pressure and heating against experiment. |
| `python/prior_work.py` | Two figures drawn from the [bow-shock](https://github.com/pardhuvarmax/hypersonic-shock-geometry) and [n-body](https://github.com/pardhuvarmax/n-body) repositories. |
| `python/fields.py`, `style.py` | Reader for solver output, plot style. |
| `data/fields/` | Final field of every run with one, in full precision, xz-compressed. |
| `data/wall/` | Pressure, heat flux and shear stress along the cylinder against time. |
| `data/experiment/` | Measured pressure and heating, transcribed from Wieting (1987), run 21. |
| `data/logs/` | Summary and residual history of every run. |
| `data/tables/` | Printed output of the analysis scripts. |
| `figures/` | PNG versions of the figures. The PDFs are in `proposal/fig/`. |
| `proposal/` | LaTeX source and the built PDF. |
| `docs/` | `data_format.md`: names, units, binary format. `reproducibility.md`: what was rerun and how it compared. |
| `tests/` | Automated checks. |

## The solver

| Item | Choice |
|---|---|
| Equations | two-dimensional compressible Euler, or laminar Navier-Stokes on stretched Cartesian and, for the cylinder, body-fitted grids; γ = 1.4 |
| Reconstruction | MUSCL with the van Leer limiter in primitive variables; WENO5-JS, WENO5-Z and TENO5 in local characteristic variables |
| Flux | HLLC, with HLLE next to strong shocks for the double Mach reflection; one flux per face |
| Transverse correction | optional, fourth order, periodic Cartesian grids only |
| Time | third-order strong-stability-preserving Runge-Kutta, Courant number 0.5 |
| Robustness | a face falls back to first order if a reconstructed density or pressure is not positive; every fallback is counted |
| Viscosity | Sutherland's law, Prandtl number 0.72 |
| Parallelism | OpenMP; the result does not depend on the number of threads |

**Cost.** Measured on one core with the double Mach reflection at 60 cells per unit length:

| | MUSCL | WENO5-JS | WENO5-Z | TENO5 |
|---|---|---|---|---|
| million cell-stage updates per second | 6.7 | 4.4 | 3.5 | 3.4 |
| cost ratio to MUSCL | 1 | 1.5 | 1.9 | 2.0 |

Costs below are operation counts divided by these rates, so other jobs on the machine do not distort them.

![Dispersion and dissipation of the four schemes.](figures/adr.png)
*What each reconstruction does to a wave of given wavenumber: dispersion (left) and dissipation (right). TENO follows its linear fifth-order scheme furthest.*

## Results

### Smooth flow: which order is really achieved

Linear advection of a wave with critical points, L1 error and observed order between grids:

| Cells | MUSCL | order | WENO5-JS | order | WENO5-Z | order | TENO5 | order |
|---|---|---|---|---|---|---|---|---|
| 40 | 2.35e-2 | 1.64 | 3.57e-4 | 3.78 | 6.46e-5 | 4.54 | 7.26e-5 | 4.82 |
| 80 | 6.53e-3 | 1.85 | 1.69e-5 | 4.40 | 2.23e-6 | 4.85 | 2.33e-6 | 4.96 |
| 160 | 1.65e-3 | 1.98 | 7.42e-7 | 4.51 | 7.23e-8 | 4.95 | 7.32e-8 | 4.99 |
| 320 | 4.13e-4 | 2.00 | 2.54e-8 | 4.87 | 2.28e-9 | 4.98 | 2.29e-9 | 5.00 |

In one dimension all behave as designed. The isentropic vortex, two-dimensional and nonlinear, tells a different story (L1 density error after one period; orders are between successive grids):

| Scheme | 20² | 40² | 80² | 160² | orders |
|---|---|---|---|---|---|
| MUSCL | 1.74e-2 | 6.16e-3 | 1.21e-3 | 2.57e-4 | 1.50, 2.35, 2.23 |
| WENO5-JS | 8.71e-3 | 7.86e-4 | 7.24e-5 | 1.31e-5 | 3.47, 3.44, 2.47 |
| WENO5-Z | 5.30e-3 | 4.31e-4 | 6.42e-5 | 1.66e-5 | 3.62, 2.75, **1.95** |
| TENO5 | 3.17e-3 | 4.46e-4 | 5.35e-5 | 1.25e-5 | 2.83, 3.06, **2.09** |
| WENO5-Z, corrected | 4.88e-3 | 3.05e-4 | 2.42e-5 | 5.27e-6 | 4.00, 3.66, 2.20 |
| WENO5-Z, corrected, ε = h⁴ | 2.64e-3 | 3.42e-4 | 1.56e-5 | 5.45e-7 | 2.95, 4.45, **4.84** |
| TENO5, corrected | 2.73e-3 | 3.27e-4 | 1.59e-5 | 5.28e-7 | 3.06, 4.37, **4.91** |

- With one flux per face the order falls to two as the grid is refined.
- The transverse correction restores it for TENO. For WENO-Z the small constant ε must also scale with the grid; with the usual fixed 1e-40 the order collapses on the finest grid.
- The uncorrected form is still useful: its error at 160² is about 15 times smaller than that of MUSCL.

### One-dimensional shocked flow

L1 density error against a 3200-cell reference:

| | shock-entropy wave, 200 | 400 | 800 | blast waves, 200 | 400 | 800 |
|---|---|---|---|---|---|---|
| MUSCL | .0779 | .0590 | .0263 | .181 | .115 | .0627 |
| WENO5-JS | .0645 | .0207 | .0076 | .123 | .0674 | .0335 |
| WENO5-Z | .0475 | .0166 | .0068 | .111 | .0585 | .0281 |
| TENO5 | .0412 | .0135 | .0057 | .099 | .0521 | .0255 |

![Shock-entropy wave interaction.](figures/shuosher.png)
*Shock-entropy wave interaction on 200 cells. Right: the wave train behind the shock. MUSCL loses most of it.*

Once shocks appear, every scheme converges at close to first order, and only the constant differs. For the blast waves the error ratio of MUSCL to WENO-Z is 2.0. The threshold in one dimension is 1.4 at R = 2 and 2.4 at R = 6, so the same ratio pays in this code and does not pay in one six times dearer.

### Double Mach reflection

![Density near the triple points.](figures/dmr.png)
*Mach 10 shock at t = 0.2, 240 cells per unit length, same flux and sensor. The slip line is smooth with MUSCL, begins to roll up with WENO-Z and breaks into vortices with TENO.*

![Error at equal grid and at equal cost.](figures/dmrcost.png)
*L1 density error against grid (left) and cost (right).*

| | 60 cells | 120 cells | 150 cells | fallback faces at 240 |
|---|---|---|---|---|
| MUSCL | 0.152 (3.1 s) | 0.068 (26 s) | 0.050 (50 s) | 0 |
| WENO5-JS | 0.121 (4.8 s) | 0.045 (39 s) | | |
| WENO5-Z | 0.114 (6.0 s) | 0.042 (50 s) | | 28 |
| TENO5 | 0.103 (6.2 s) | 0.039 (51 s) | | 138872 |

At equal grid TENO is 1.7 times better. At equal cost the factor is 1.3, and 1.2 for WENO-Z.

- **This is suggestive, not established.** The reference is the mean of the three finest solutions, which differ from it by 0.013 to 0.022, about as much as the remaining advantage.
- **The vortices are not converged.** An inviscid slip line has no smallest scale. More vortices means less dissipation, not more truth.

### Inviscid inlet at Mach 6

| | exact | MUSCL | WENO5-Z |
|---|---|---|---|
| ramp 1, p / p∞ | 3.278 | 3.271 | 3.279 |
| ramp 2, p / p∞ | 7.128 | 7.135 | 7.140 |
| mass capture ratio | 1 | 0.994 | 0.995 |
| total-pressure recovery at x/H = 25 | | 0.432 | 0.432 |
| mean Mach number at x/H = 25 | | 3.23 | 3.23 |
| mean p / p∞ at x/H = 25 | | 13.2 | 13.2 |
| cowl-shock impingement, x/H | | 17.9 | 17.9 |

The two schemes agree to the digits shown, on 600 x 64 cells. For strong shocks and expansions without viscosity, order buys almost nothing in the integral quantities. The visible difference is that MUSCL, which limits primitive variables, overshoots at the reflections.

### Laminar shock/boundary-layer interaction

A shock at 32.6° strikes a laminar boundary layer at Mach 2 and Re = 2.96 x 10⁵, with an overall pressure ratio of 1.40. Lengths are in units of the distance from the leading edge to the inviscid impingement point.

![Shock on a laminar boundary layer.](figures/sbli.png)
*Top: static pressure, TENO on 200 x 120 cells; the white line encloses the bubble (vertical scale stretched). Bottom: skin friction on the coarsest and the 200 x 120 grid.*

| | Grid | separation | reattachment | bubble length | cost (core-s) |
|---|---|---|---|---|---|
| MUSCL | 100 x 60 | 0.844 | 1.217 | 0.373 | 82 |
| | 140 x 84 | 0.818 | 1.251 | 0.433 | 227 |
| | 200 x 120 | 0.805 | 1.269 | 0.464 | 671 |
| | 280 x 168 | 0.801 | 1.275 | 0.474 | 1877 |
| | 400 x 240 | 0.800 | 1.278 | **0.478** | 5599 |
| WENO5-Z | 100 x 60 | 0.803 | 1.245 | 0.442 | 195 |
| | 140 x 84 | 0.803 | 1.261 | 0.458 | 520 |
| | 200 x 120 | 0.801 | 1.272 | 0.471 | 1463 |
| | 280 x 168 | 0.799 | 1.277 | **0.478** | 4220 |
| TENO5 | 100 x 60 | 0.798 | 1.250 | 0.452 | 183 |
| | 140 x 84 | 0.798 | 1.268 | 0.470 | 519 |
| | 200 x 120 | 0.800 | 1.273 | 0.474 | 1487 |
| | 280 x 168 | 0.799 | 1.277 | **0.478** | 4039 |

![Separation length against grid and cost.](figures/sblicost.png)
*Bubble length against cell size (left) and cost (right). Band: range of the extrapolated limits.*

The converged length is **0.483 ± 0.004**, the mean of the MUSCL and WENO-Z extrapolations from their three finest grids. Ratio of the MUSCL error to that of the other scheme at equal cost, for the lower end, middle and upper end of that range (above 1 means the higher-order scheme wins):

| Budget (core-s) | Scheme | 0.479 | 0.483 | 0.488 |
|---|---|---|---|---|
| 183 | TENO5 | 2.1 | **2.0** | 1.9 |
| 519 | TENO5 | 2.6 | **2.1** | 1.8 |
| 1487 | TENO5 | 1.3 | 1.2 | 1.1 |
| 4039 | TENO5 | 2.1 | 1.2 | 1.1 |
| 195 | WENO5-Z | 1.5 | 1.4 | 1.4 |
| 520 | WENO5-Z | 1.1 | 1.1 | 1.0 |
| 1463 | WENO5-Z | 0.9 | 0.9 | 0.9 |
| 4220 | WENO5-Z | 1.7 | 1.2 | 1.1 |

**The rows above 1400 core-seconds are not evidence of an advantage.** There the lengths being compared differ by less than 0.002, while each still drifts by about 0.003 after the time at which they are compared.

On the coarsest grid MUSCL shortens the bubble by about a fifth. Numerical dissipation thickens the separating shear layer, as if the Reynolds number were lower. TENO has the separation *point* in place at once.

Compared with published values for the same case (read from plots, to about ±0.02 for the computations):

| Source | Type | separation | reattachment | length |
|---|---|---|---|---|
| this code, extrapolated | computed | 0.80 | 1.28 | 0.48-0.49 |
| Katzer 1989, as replotted by Wasistho 1997 | computed | 0.79 | 1.22 | 0.43 |
| Wasistho 1997 | computed | 0.79-0.81 | 1.20-1.22 | 0.41 |
| Hakkinen et al. 1959 | measured | 0.86 (0.80-0.87) | 1.13 (1.10-1.18) | 0.26 (0.25-0.36) |

The bubble here is 12 to 18% longer than in the earlier computations, and all three computations are clearly longer than the measurement. That difference is not explained. The errors in this section are therefore distances from the limit of *this code and model*, not from experiment.

## What the finer grids showed

The pilot stopped at 200 x 120 cells. Extrapolating each scheme from its own three grids then gave three different answers, and only finer grids settled it:

| Sequence | observed order | limit |
|---|---|---|
| MUSCL, 100 to 200 | 2.1 | 0.491 |
| MUSCL, 140 to 280 | 3.0 | 0.480 |
| MUSCL, 200 to 400 | 3.3 | **0.479** |
| WENO5-Z, 100 to 200 | 0.9 | 0.502 |
| WENO5-Z, 140 to 280 | 1.6 | **0.488** |
| TENO5, 100 to 200 | 5.3 | 0.474 |
| TENO5, 140 to 280 | increments do not decrease | none |

- **TENO alone would have misled.** It seemed converged at 0.474. All three schemes pass that value on finer grids, TENO included.
- **The gain has a reason to end.** It comes from the separating shear layer, which TENO treats with its full linear weights. Once MUSCL resolves the layer too, nothing is left to gain.
- **Time matters as much as space.** Continuing the 200 x 120 runs from t = 20 to 35 lengthens the bubble by 0.0023 (MUSCL) and 0.0028 (TENO). The shift is nearly the same for both, so the comparison between them stands, but it sets a floor of about 0.003 on any claim.

## Type IV shock interference

When an oblique shock meets the bow shock of a blunt cowl lip just below its centre, a thin supersonic jet forms between two shear layers and strikes the surface. This case is the first step beyond the pilot of the proposal. It follows run 21 of Wieting's experiment: Mach 8.03, Re = 1.94 x 10⁵ on the cylinder radius, wall at 294 K, flow deflection 12.5°, incident shock along y = 0.3271 x + 0.4147 in radii from the centre.

![Mach number near the jet for three schemes.](figures/typeiv.png)
*Instantaneous Mach number at t = 7, finest grid (200 x 144 cells). The jet strikes at about -20°. Smooth with MUSCL, unsteady with WENO-Z and TENO.*

**Check without the incident shock.** Stagnation values of the undisturbed cylinder against a published grid-converged computation (Xu, Mao and Tang 2005):

| | reference | MUSCL | WENO5-Z | TENO5 |
|---|---|---|---|---|
| pressure / ρu² | 0.9209 | 0.9218 | 0.9214 | 0.9214 |
| heat flux / ρu³ | 0.003655 | 0.003626 | 0.003585 | 0.003580 |

**With the incident shock.** Values are relative to the undisturbed stagnation point. "Mean" is the peak of the time-averaged distribution; "instant" is the average height of the peak at each moment, with its standard deviation.

| | Grid | p mean | p instant | q mean | q instant | angle of p | cost (core-s) |
|---|---|---|---|---|---|---|---|
| **experiment** | | **8.0** | | **9.5** | | **-19°** | |
| MUSCL | 100 x 72 | 8.9 | 8.9 ± 0.1 | 5.9 | 5.9 ± 0.1 | -21° | 287 |
| | 140 x 100 | 9.6 | 9.9 ± 0.2 | 8.1 | 8.2 ± 0.2 | -20° | 777 |
| | 200 x 144 | 9.8 | 10.5 ± 0.5 | 9.7 | 10.5 ± 0.6 | -20° | 2389 |
| WENO5-Z | 100 x 72 | 9.2 | 9.3 ± 0.3 | 6.1 | 6.1 ± 0.1 | -22° | 681 |
| | 140 x 100 | 9.1 | 10.1 ± 0.6 | 7.8 | 8.5 ± 0.5 | -21° | 1652 |
| | 200 x 144 | 8.8 | 10.3 ± 0.9 | 8.6 | 10.1 ± 1.1 | -20° | 4602 |
| TENO5 | 100 x 72 | 9.4 | 9.6 ± 0.5 | 5.9 | 6.0 ± 0.3 | -22° | 646 |
| | 140 x 100 | 8.8 | 9.9 ± 0.8 | 7.2 | 8.0 ± 0.7 | -21° | 1594 |
| | 200 x 144 | 9.1 | 10.1 ± 1.6 | 8.3 | 9.4 ± 1.9 | -20° | 4336 |

![Pressure and heating along the wall.](figures/typeivwall.png)
*Time-averaged pressure (left) and heating (right) on the finest grid, with the range over time shaded.*

**The heating has not converged, and agreement with the measured peak is a coincidence.** Changing only the wall spacing, with the same 140 cells along the surface and the same scheme:

| First cell height / R | p instant | q instant |
|---|---|---|
| 4.5 x 10⁻⁴ | 9.9 | 8.2 |
| 2.4 x 10⁻⁴ | 9.9 | 10.7 |
| 1.3 x 10⁻⁴ | 9.9 | **11.9** |

![Peak pressure and heating against grid.](figures/typeivgrid.png)
*Peak pressure (left) hardly depends on the grid. Peak heating (right) does, and thinner wall cells alone (diamonds) move it more than the scheme does. The diamonds for pressure lie under the circles.*

What can be said so far:

- **Peak pressure:** the instantaneous peaks of the three schemes on the finest grid, 10.1 to 10.5, differ by less than they fluctuate. No scheme has an advantage that could be shown at this resolution.
- **Peak heating:** it rises by 45% when only the wall cells are thinned and is still rising. The same wall spacing was adequate for the undisturbed cylinder, where the boundary layer is thicker. No comparison of schemes for heating is meaningful until this is fixed.
- **Unsteadiness is where the schemes differ.** The jet swings by 0.9° (MUSCL) to 1.4° (TENO), and the peak pressure fluctuates by 5% to 15%. Sweeping lowers the mean peak, so a scheme with *less* dissipation can report a *lower* mean. Whether the motion is physical or a grid effect is open: the experiment gives averages, and the amplitude still grows with refinement.
- **Peak pressure is 10 to 22% above the measurement.** Known differences are a laminar two-dimensional model, where the thesis judges the shear layers turbulent, a gas with constant specific heats, and gauges of finite size. None has been tested here.
- **TENO needed a safeguard.** It reached a negative pressure where the incident shock meets the bow shock. Cells in that state now get first-order fluxes, under the same rule for every scheme. MUSCL and WENO-Z never triggered it; TENO did for 300 to 1000 cell updates per run, out of 10⁹ to 10¹⁰.

## The canonical inlet

The geometry follows from four choices: Mach 6, ramps of 9° and 16°, both ramp shocks on the cowl lip, and an internal contraction of 1.25. `python/shock_relations.py` regenerates it for any other choice.

| Point | x/H | y/H |
|---|---|---|
| leading edge | 0 | 0 |
| ramp corner | 8.369 | 1.326 |
| cowl lip | 14.437 | 4.315 |
| shoulder | 15.308 | 3.315 |
| isolator exit | 25.308 | 3.315 to 4.315 |

| Region | M | p / p∞ | T / T∞ | p_t / p_t∞ |
|---|---|---|---|---|
| free stream | 6.00 | 1.00 | 1.00 | 1.000 |
| behind ramp shock 1 | 4.78 | 3.28 | 1.47 | 0.848 |
| behind ramp shock 2 | 4.13 | 7.13 | 1.86 | 0.809 |
| behind cowl shock | 2.93 | 29.32 | 3.02 | 0.615 |

![Starting limits.](figures/kantrowitz.png)
*The Kantrowitz limit at the lip Mach number of 4.13 is 1.50, so an internal contraction of 1.25 starts by itself. The computed inlet did.*

![Ideal compression against flight Mach number.](figures/sweep.png)
*Ideal three-shock compression of the same angles against flight Mach number.*

## Verification

| Test | Result |
|---|---|
| Oblique shock, Mach 3, 10°: angle, M2, pressure ratio | 27.38°, 2.505, 2.054, equal to the tabulated values |
| Ramp pressures of the inlet | within 0.25% of theory |
| Inlet mass capture | 0.994 and 0.995; the deficit comes from the finite shock width at the lip |
| Skin friction ahead of the interaction | follows Blasius |
| Linear advection | design order for all four schemes |
| Vortex with transverse correction, TENO | order 4.9 |
| Undisturbed cylinder, Mach 8 | stagnation pressure within 0.1% and heat flux within 2.1% of a published computation |
| Convergence in time, boundary-layer case | bubble length grows by 0.1 to 0.6% between t = 20 and 35 |

## Reproducing the results

```bash
python3 scripts/run_cases.py --list
python3 scripts/run_cases.py --group dmr --jobs 2 --check
python3 scripts/run_cases.py --all --jobs 2 --check        # everything, about fifteen core-hours
python3 python/laminar_interaction.py                      # figures and table of one case
```

| Group | Runs | Purpose |
|---|---|---|
| `vortex` | 28 | order in smooth flow, with and without the correction |
| `dmr` | 12 | double Mach reflection, 60 to 240 cells per unit length |
| `inlet` | 2 | Mach 6 inlet, inviscid |
| `sbli` | 16 | laminar interaction on three grids |
| `sbli_added` | 7 | finer grids and longer runs |
| `cyl_free` | 3 | undisturbed cylinder |
| `cyl` | 9 | type IV interference, three schemes on three grids |
| `cyl_wall` | 2 | the same with thinner wall cells |

- New output goes to `data/rerun/`. Stored fields are never overwritten.
- **The 58 runs of the first four groups were repeated from scratch.** Every stored field came back identical byte for byte. The later runs were made once, except `cyl_muscl_100` and `cyl_teno_100`, which were repeated with identical results. Details are in [docs/reproducibility.md](docs/reproducibility.md).
- Identical bytes need the flags of the `Makefile` and a similar compiler and processor. Other builds differ by rounding, of the order of 1e-11 in the double Mach reflection at 60 cells. Vortices on the slip line can amplify that on fine grids.
- The cylinder is compiled only into `bin/hoss_cyl`, so that the other runs keep their rounding.
- The WENO-Z constant is an option only in `bin/hoss_eps`. Making it variable in the main build changed the rounding of every WENO-Z run.

## Known limitations

- **One code.** The bow-shock repository has an OpenFOAM cross-check. This one has none yet.
- **Grids are coarse** by production standards. The three schemes agree on the finest boundary-layer grids, but their observed orders still differ.
- **The steady cases do not converge to a steady residual with the higher-order schemes.** The density residual stalls while the bubble is steady to a fraction of a per cent.
- **Two dimensions, laminar or inviscid, γ = 1.4.** No turbulence, vibration, dissociation or side walls.
- **The central question is not answered yet.** No shock train, back-pressure or unstart has been computed. The outlet option in the solver is untested.
- **The bubble is longer than measured,** like earlier two-dimensional computations.
- **Peak heating of the type IV case is not converged** with respect to the wall spacing.
- **Cost ratios belong to this code.** Shared flux and data structures keep the ratio near 2.
- **WENO5-JS** was run for the vortex, the one-dimensional tests and the double Mach reflection only.

## Lessons and dead ends

1. **Comparing too early misleads.** At t = 9 the coarse TENO bubble was 8% shorter than at t = 20. All boundary-layer runs were continued.
2. **A reference must not rest on one scheme.** TENO alone suggested a converged length of 0.474. The other two pointed higher, and finer grids proved them right.
3. **"Fifth order" was not.** The first vortex table showed second-order convergence. The cause was the single flux per face, not a mistake in the reconstruction.
4. **A constant of 1e-40 matters.** It limits WENO-Z on the finest smooth grid. A constant of h⁴ fixes it. Shocked results moved by 0.1% or less.
5. **The expansion at the shoulder lowers the isolator pressure** to about 13 times the free stream, not the 29 behind the cowl shock. The planned back-pressure range was based on the computed value.
6. **TENO is less robust.** It fell back to first order on about 5 x 10⁻⁵ of the reconstructions in the double Mach reflection, against 10⁻⁸ for WENO-Z.

## Next steps

1. Converge the heating of the type IV case. The explicit time step shrinks with the square of the wall cell, so this needs implicit treatment of the wall-normal viscous terms. Then compare the schemes at equal cost.
2. A compression corner at Mach 7.7 and the hollow cylinder-flare, with published data.
3. The viscous inlet, then back-pressure, shock-train position and the unstart limit for each scheme. This is the main question.

The full plan, with eight hypotheses and the test of each, is in the [proposal](proposal/Shock_Interactions_Research_Proposal.pdf).

## Citation and licence

See [`CITATION.cff`](CITATION.cff); GitHub shows it under "Cite this repository". The code and data are under the [MIT licence](LICENSE).

Related repositories: [hypersonic-shock-geometry](https://github.com/pardhuvarmax/hypersonic-shock-geometry), the geometry of a captured bow shock, and [knudsen-kantrowitz](https://github.com/pardhuvarmax/knudsen-kantrowitz), inlet starting in rarefied flow.

Main sources:

- J. A. Greenough and W. J. Rider, *A quantitative comparison of numerical methods for the compressible Euler equations*, J. Comput. Phys. 196, 2004. The equal-cost study with a cost ratio near 6.
- R. Borges et al., *An improved weighted essentially non-oscillatory scheme for hyperbolic conservation laws*, J. Comput. Phys. 227, 2008. WENO-Z.
- L. Fu, X. Y. Hu and N. A. Adams, *A family of high-order targeted ENO schemes for compressible-fluid simulations*, J. Comput. Phys. 305, 2016. TENO.
- R. J. Hakkinen et al., *The interaction of an oblique shock wave with a laminar boundary layer*, NASA Memo 2-18-59W, 1959.
- A. R. Wieting, *Experimental study of shock wave interference heating on a cylindrical leading edge*, [dissertation](https://digitalcommons.odu.edu/cgi/viewcontent.cgi?article=1290&context=mae_etds), Old Dominion University, 1987. Conditions and measurements of the type IV case.
- K. Xu, M. Mao and L. Tang, *[A multidimensional gas-kinetic BGK scheme for hypersonic viscous flow](https://www.math.hkust.edu.hk/~makxu/PAPER/xu_mao_tang.pdf)*, J. Comput. Phys. 203, 2005. Reference for the undisturbed cylinder; position of the incident shock.
- E. Katzer, *On the lengthscales of laminar shock/boundary-layer interaction*, J. Fluid Mech. 206, 1989.

The full reference list is in the proposal.
