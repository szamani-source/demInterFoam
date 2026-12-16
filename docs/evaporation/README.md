# evapInterFoam: heat transfer and interface evaporation, verification

Solver: `applications/evapInterFoam` (branch `claude/project-thread-tvaqqq`), a copy of ESI OpenFOAM v2606
`compressibleInterIsoFoam` (isoAdvector/plicRDF VOF, two `rhoThermo` phases, ideal-gas air). No particles yet.
Phase 1 (`alpha.water`) is the liquid. Settings in `constant/evaporationProperties`.

## What changed relative to compressibleInterFoam

1. **Energy equation.** The stock solver transports `rho*T` with the mixture `kappa/cp` as diffusivity. When the two
   phases have different cp (water 4180, air 1007 J/kg/K) that is not energy-conservative across the interface.
   evapInterFoam solves `d(rhoCp T)/dt + div(rhoCpPhi T) = div(kappa_f grad T) + alpha_gas Dp/Dt - L mdot + ...` with
   `rhoCp = sum alpha_i rho_i cp_i`, the heat-capacity flux built from the phase-wise isoAdvector volume fluxes,
   and harmonic (series-resistance) conductivity in cut cells and on faces. The stock form is kept as
   `energyForm original` for comparison.
2. **Vapour transport.** Vapour mass fraction `Yv` in the gas; liquid cells (alpha > 0.5) hold the saturation value
   (one-field approach of DropletSMOKE++, Saufi et al. 2019). Across each liquid/gas face the flux is
   `j = rho_g D (Ys(Ti) - Yv_G)/(theta |d|)`, `mdot = j/(1 - Ys)`, with the interface distance `theta|d|` estimated
   from the two volume fractions and the interface temperature `Ti` from conduction flux continuity. This is the
   diffusion-limited model of ESI `diffusionGasEvaporation`, but with an implicit, face-based gradient instead of the
   gradient of an alpha-blended field.
3. **Source placement (Hardt & Wondra 2008).** The volumetric dilatation from evaporation is smeared over about one
   cell and moved into pure-gas cells (vapour source) and pure-liquid cells (liquid sink), never into a cell that
   touches the interface. Latent heat is taken out of the liquid cell at the interface.
4. **Saturation and properties.** IAPWS-IF97 saturation pressure, Watson latent heat, `D = D0 (T/T0)^n (p0/p)`.
   `Ys` and `D` use the ambient (thermodynamic) pressure, not the local one: the impulsive start of the Stefan flow
   gives pressure spikes that otherwise drive `Ys` to 1.

5. **Air + vapour gas (step 2).** The gas phase can be an OpenFOAM `multiComponentMixture` with species `(H2O AIR)`
   (`heRhoThermo`, `hConst`, `perfectGas`). Its H2O fraction is set from `Yv` every iteration, so gas density, cp,
   viscosity, conductivity and molar mass follow the local vapour content.
6. **Capillary time-step limit.** `dt < C sqrt(rho_avg h^3/(2 pi sigma))` (Brackbill 1992) over interface cells,
   applied automatically when `sigma > 0` (`capillaryDtCoeff`, default 1). Interface cells include cells next to a
   face where alpha crosses 0.5, including processor and cyclic faces, so serial and parallel runs pick the same step.
7. **Drop holding (`holdDrop`).** For a drop in a stream: a uniform body force along the flow is set each step by a PID
   law on the liquid centroid (one time constant `tau`), so the drop stays put and the domain stays small.

Bugs found and fixed on the way: curvature was not updated when `solveEnergy false` (now matches stock
compressibleInterIsoFoam exactly), liquid removed twice (alpha sink plus continuity sink), and Stefan flow blowing liquid
fragments off the interface when the gas source sat in a cell next to the interface (drop dissolved at 5 cells/R).

## Results

| Test | Reference | Result |
|---|---|---|
| T1 Water/air contact, 1D, 0.1 s | Exact (two semi-infinite media) | Heat into water: 0.01% error. **Stock compressibleInterFoam: 4.1x too much.** Interface inside a cell: 0.01% |
| T1b Same with ideal-gas air (contracts on cooling) | 1D Lagrangian reference | max 0.02 K, heat into water within 0.5% |
| T2 50 um drop in 400 K air, 3D octant, 40 ms | 1D spherical reference (ideal gas) | Mean drop T within 0.03 K (5 cells/R) and 0.11 K (10 cells/R) of a 70 K rise. **Stock solver: drop at 353 K after 4 ms (reference 312 K)** |
| M1 Stefan tube, Ys = 0.5, isothermal, 0.3 s | `rho D/L ln[(1-Yinf)/(1-Ys)]` | Flux within 0.06% at h = 10, 5, 2.5 um; liquid mass balance within 1% |
| M2 Isothermal drop, Ys = 0.3 (B = 0.43), 3D | 1D ALE reference with Stefan flow and diffusion transient | Rate +1.2% (5 cells/R), +0.6% (8 cells/R); radius within 0.7% after losing 30% |
| M3 50 um drop in 150 C dry air, latent heat on | Quasi-steady wet bulb 36.36 C | Drop settles at 36.3-36.4 C (8 cells/R), 36.1 C and rising (5 cells/R); rate within 2% |
| M3b Same, air + vapour gas | Wet bulb with mixture properties (radial ODE) 36.56 C | 36.2-36.8 C (8 cells/R), 36.3 C at 30 ms (5 cells/R); rate within 2.5% |
| M4/M5 Drop held in a 5 m/s, 150 C stream, Re 9, sigma 0.072 | Ranz-Marshall Sh 3.58; Abramzon-Sirignano/Clift Sh 3.26 | Sh 3.40 (5 cells/R), 3.41 (5 cells/R, domain x2), 3.45 (8 cells/R); drop 36.7-36.8 C. Drag from the holding force: CD 6.9 / 5.5 (domain x2) vs Schiller-Naumann 4.5, not reliable (controller noise, confinement) |
| P1 Parallel, drop in 150 C air, processor boundary through the drop (2 procs) | Same case serial | Evaporation rate and liquid mass within 0.02% to 0.5 ms (round-off growth) |
| P1 Parallel, periodic evaporating film, sigma 0.072: 2 procs split across the cyclic direction (processorCyclic), 2 procs with cyclics kept whole, 4 procs split through the film and the periodic direction | Same case serial | Identical time steps; evaporation rate and liquid volume equal to 1e-7; at 20 ms max field differences alpha 3e-7, T 1e-5 K, U 4e-9 m/s (max U 7e-4). Before the capillary-limit fix one parallel run took an oversized first step and left a 2-cell ripple on the film |

Figures: `T1_two_layer_conduction.png`, `T2_drop_heating.png`, `M1_stefan_tube.png`, `M2_d2_law.png`, `M3_wet_bulb.png`,
`M3b_wet_bulb_air_vapour.png`, `M4_stream_fields.png`, `M5_stream_vs_correlations.png`, `P1_serial_vs_parallel.png`.
The spikes in M1 are single time steps when the interface crosses a cell centre (the cell switches from liquid to gas
while it still holds `Ys`); they average out.

## Limits of this step

- Single global composition for the smeared vapour source (fine for one drop; needs to be local for many drops).
- First-order interface position in the flux (error falls with mesh: 1.2% to 0.6% from 5 to 8 cells/R).
- Drag of a held drop is not reliable yet; needs a surface force integral or a free (unheld) drop.
- Parallel: a flat film found the first oversized step when the interface sat exactly on a face (fixed, see 6).
  Every new feature must be checked serial vs parallel with processor and cyclic patches (`par_compare.py`).
- Boiling (> 100 C core) not yet.

## Reproduce

`tools/evap/mkcase.py <dir> --geom slab1D|drop3D|film3D|stream3D --json '{...}'` (parallel: `nProcs`, `decomp`, `preserveCyclic`), then `<dir>/Allrun` (needs the `ofdev` image,
`tools/ofdev.sh`). Analysis: `slab_analysis.py`, `drop_heat_analysis.py`, `stefan_analysis.py`, `d2_compare.py`,
`wb_analysis.py`, `stream_analysis.py`, `par_compare.py`, `make_plots.py`; references in `ref1d.py` and `wetbulb.py`.
Runtime on 4 cores: 1D cases seconds; 3D octant 8k cells ~15 min, 64k cells ~1 h.
