# evapInterFoam: heat transfer and interface evaporation, verification (step 1)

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

Bugs found and fixed on the way: liquid removed twice (alpha sink plus continuity sink), and Stefan flow blowing liquid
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

Figures: `T1_two_layer_conduction.png`, `T2_drop_heating.png`, `M1_stefan_tube.png`, `M2_d2_law.png`, `M3_wet_bulb.png`.
The spikes in M1 are single time steps when the interface crosses a cell centre (the cell switches from liquid to gas
while it still holds `Ys`); they average out.

## Limits of this step

- Gas thermo is pure air: vapour does not change gas density, cp or molar mass yet (Ys ~ 0.04 at the 150 C wet bulb,
  so ~3-4% effect). Next: multi-component gas thermo.
- Single global composition for the smeared vapour source (fine for one drop; needs to be local for many drops).
- First-order interface position in the flux (error falls with mesh: 1.2% to 0.6% from 5 to 8 cells/R).
- No surface tension in these tests (sigma 0, quiescent gas) and serial runs only. Boiling (> 100 C core) not yet.

## Reproduce

`tools/evap/mkcase.py <dir> --geom slab1D|drop3D --json '{...}'`, then `<dir>/Allrun` (needs the `ofdev` image,
`tools/ofdev.sh`). Analysis: `slab_analysis.py`, `drop_heat_analysis.py`, `stefan_analysis.py`, `d2_compare.py`,
`wb_analysis.py`, `make_plots.py`; references in `ref1d.py` and `wetbulb.py`.
Runtime on 4 cores: 1D cases seconds; 3D octant 8k cells ~15 min, 64k cells ~1 h.
