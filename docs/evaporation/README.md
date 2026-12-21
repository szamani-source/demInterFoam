# Solver family: shared modules, heat transfer and evaporation, verification

Branch `claude/project-thread-tvaqqq`, ESI OpenFOAM v2606.

## Layout: two solvers, one module library

| | `applications/demInterFoam` | `applications/compressibleDemInterFoam` |
|---|---|---|
| Fluid core | incompressible VOF (isoAdvector), constant phase densities | compressible VOF (two `rhoThermo` phases, ideal gas or air + vapour mixture) |
| Use when | gas density changes are negligible | hot gas, gas density follows T and vapour content (spray drying) |

Both link **`src/demModules` (libdemModules)**. Every capability is a module switched on by a case dictionary:

| Module | Library code | Switch | demInterFoam | compressible |
|---|---|---|---|---|
| Interface treatment: paraboloid curvature, potential surface force, PLIC face fraction (Sia's validated setup) | `particles/resolvedCoupling` (`capillaryForce`) | `constant/resolvedCouplingProperties` | yes | yes |
| Resolved particles (immersed boundary, DEM contact) | `particles/resolvedCoupling`, `particles/sphereContact` | cloud files + `resolvedCouplingProperties` | yes | yes |
| Unresolved (point) particles, fluid-fraction equations | `particles/resolvedCoupling/unresolvedCoupling` | `unresolved true` | yes | yes (heat/evaporation with point particles not yet) |
| Heat transfer (conservative rho cp T, harmonic conductivity) | solver `TEqn.H` | `constant/evaporationProperties`: `solveEnergy` | yes (needs `cpLiquid cpGas kLiquid kGas`) | yes |
| Interface evaporation (vapour Yv, Hardt-Wondra sources, IAPWS pSat, latent heat) | `evaporation/interfaceEvaporation` | `evaporation`, `latentHeat` | yes | yes |
| Moving frame / drop holding | `frame/dropFrame` | `holdDrop { mode frame; ... }` | yes | yes |
| Capillary time-step limit (Brackbill) | `interface/capillaryTimeStep` | `capillaryDtCoeff` | option, default 0 = off (in `evaporationProperties` or `resolvedCouplingProperties`) | default 1 |
| Periodic / processor boundaries (plicRDFperiodic, coupled-patch refresh, periodic images) | `interface/plicRDFperiodic`, `boundaries/*` | `reconstructionScheme plicRDFperiodic` | yes | yes |
| Reference pressure (gauge `p_rgh`) | solver | `constant/pRef` (optional) | n/a (p_rgh is gauge already) | yes |
| Dissolved solids (solute transport, surface enrichment, water activity, precipitation into the crust, solutal Marangoni), see `docs/solute/README.md` | `solute/soluteModel` | `constant/soluteProperties` | yes | yes (no crust feedback: no suspension module yet) |

demInterFoam without `constant/evaporationProperties` is bit-identical to the validated solver (parallelBoundaryTests logs).

## Physics of the heat and evaporation modules

1. **Energy.** `d(rhoCp T)/dt + div(rhoCpPhi T) = div(kappa_f grad T) + alpha_gas Dp/Dt - L mdot + ...`, `rhoCp = sum alpha_i rho_i cp_i`,
   heat-capacity flux from the phase-wise isoAdvector fluxes, harmonic conductivity in cut cells and on faces. The stock
   compressibleInterFoam form (rho T with mixture kappa/cp) puts 4.1x too much heat into water; kept as `energyForm original`.
2. **Vapour.** One-field Yv (DropletSMOKE++): liquid cells hold Ys; across liquid/gas faces `j = rho_g D (Ys(Ti) - Yv)/(theta|d|)`,
   `mdot = j/(1 - Ys)`, implicit face coupling. Ys and D at the ambient pressure.
3. **Sources (Hardt & Wondra 2008).** Dilatation smeared over about one cell into pure gas and pure liquid cells, never a
   cell touching the interface. Incompressible form: `div(U) = divPC` in the pressure equation.
4. **Gas mixture (compressible).** `multiComponentMixture (H2O AIR)` driven by Yv.
5. **Moving frame.** Inlet velocity `U_air - V_frame(t)`; the frame acceleration is applied through g; PID on the liquid
   centroid. The drop's shape and wobble are free.

## Fixes found on the way (all pushed)

- **Symmetry planes and walls in the curvature fit** (7656032, c5d5afa). zoneDistribute stencils include boundary faces; on
  symmetry planes and walls those are copies/projections, not interface points. A quarter drop rested 8% oblate; wall
  cells had curvature errors up to 32%. Now skipped, with mirror images limited to full-domain neighbours: quarter drop
  round (aspect 1.0000), wall cells 0.3% mean. Particle cases re-checked (settling within 1.6%, bubble column heights 0.5 mm).
- **Absolute pressure level** (846973a). The compressible solver carried 101325 Pa inside `p_rgh`: a resolved sphere
  drifted sideways by 1% of its fall. Optional `constant/pRef` makes `p_rgh` a gauge pressure; runs at pRef 101325 and at
  level 0 are identical step by step.
- **Particle surface (probe) force** (846973a). The sampled surface normals do not sum to zero, so a uniform pressure
  level gave a spurious force. Option `probeGaugePressure` subtracts the mean surface pressure (default off pending Sia's
  decision; changes demInterFoam's settling depth near the floor by 1.2%).
- Earlier: curvature not updated with `solveEnergy false`; liquid removed twice; Stefan flow blowing liquid off the
  interface; capillary dt limit missing cells next to faces where alpha crosses 0.5 (parallel first-step ripple);
  `periodicImages` reduced over processor patches (4-slab crash, 0ac5c9b).

## Results

| Test | Reference | Result |
|---|---|---|
| T1 Water/air contact, 1D | Exact (two semi-infinite media) | Heat into water 0.01% (compressible and demInterFoam identical, ratio 0.9999). Stock: 4.1x |
| T2 50 um drop in 400 K air, 3D | 1D spherical reference | Mean drop T within 0.03 K (5 cells/R) of a 70 K rise |
| M1 Stefan tube | `rho D/L ln[(1-Yinf)/(1-Ys)]` | Compressible -0.006%, demInterFoam -0.002% (mean, t > 0.15 s) |
| M2 Isothermal drop, B = 0.43 | 1D ALE reference | Rate +1.2% (5 cells/R), +0.6% (8 cells/R) |
| M3 50 um drop, 150 C dry air | Wet bulb 36.36 C (36.56 C with mixture properties) | Compressible 36.11 C, demInterFoam 36.10 C at 30 ms (5 cells/R), still rising; rate within 1.3% |
| M4/M5 Drop held in 5 m/s, 150 C stream | Ranz-Marshall Sh 3.58 / Abramzon-Sirignano 3.26 | Sh 3.40-3.45 |
| F1 Drop in a moving frame, 5 m/s | Schiller-Naumann + Basset | Velocity at 2 ms: -7% (5 cells/R), -1.1% (8 cells/R); drop round within 1% |
| S1 Static drop | 0 | 1.4e-4 m/s (stock curvature 0.61 m/s) |
| S2 Lamb n = 2 oscillation | Lamb | Period within 0.5%, damping 0.88 of theory at 12 cells/R (nMuSmooth 0; nMuSmooth 2 injects energy) |
| X1 Resolved sphere settling, compressible vs demInterFoam | same case | Same time step: z(0.05 s) 2.740 vs 2.735 mm; forces equal to 4 digits over the first steps |
| X2 Unresolved sphere settling, compressible vs demInterFoam | same case | z(0.05 s) 10.718 mm in both |
| P1 Parallel: evaporating film, processorCyclic / cyclics kept / 4 procs | serial | Compressible and demInterFoam: alpha 8e-7, T 2e-6 K, U 4e-11 m/s at 20 ms |
| P2 Parallel: drop with processor boundary through it | serial | Evaporation rate within 0.02% at 0.5 ms |
| P3 Parallel: resolved and unresolved spheres on processor and periodic planes (compressible) | serial | Resolved z within 0.02 mm; unresolved identical |
| P4 Parallel: moving frame, 4 procs | serial | 1.7e-13 m/s after a step with converged solvers; default tolerances give 9e-5 m/s in the gas (density ratio 1000 amplifies the p_rgh tolerance) |

Figures in `/mnt/project-files/evaporation/`: `T1_two_layer_conduction.png`, `T2_drop_heating.png`, `M1_stefan_tube.png`,
`M2_d2_law.png`, `M3_wet_bulb.png`, `M3b_wet_bulb_air_vapour.png`, `M4_stream_fields.png`, `M5_stream_vs_correlations.png`,
`P1_serial_vs_parallel.png`.

## Mesh convergence of the Sherwood number and the long wet-bulb run (v0.6.0)

**Sherwood number.** Drop held in a hot stream (`stream3D` quarter, 50 um water drop, dry air 423 K at 5 m/s,
compressible solver, perfect gas, `nD 1.75`, holding force), run to 0.6-1.2 ms at 5, 8 and 12 cells per radius;
Sh from the evaporation rate over 0.4-0.6 ms at the computed drop temperature (`tools/evap/sherwood_convergence.py`):

| cells per radius | cells (quarter) | Sh |
|---|---|---|
| 5 | 24 200 | 3.638 |
| 8 | 39 208 | 3.532 |
| 12 | 71 680 | 3.475 |
| extrapolated (observed order 1.09) | | **3.37** |

Re 11.3, Sc 0.54. The converged value lies 1.8% above Abramzon-Sirignano/Clift (3.31) and 7.5% below Ranz-Marshall
(3.64); the error at 12 cells/R is +3.1%. First order matches the first-order interface position in the vapour flux
(see "Physics" 2). The 0.2 ms window averages change Sh by < 0.5% between 0.4 and 1.2 ms. (Earlier table: 3.40-3.45 for
a different gas set-up, Re 9; not comparable digit by digit.) Plot `sherwood_convergence.png`.

**Wet bulb run long (M3, demInterFoam, 5 cells/R, octant, from 27 C).** There is no steady state at this
resolution: the mean liquid temperature passes the wet bulb (36.36 C) at 17 ms, rises to 38.7 C, falls back to
35.9 C at 35 ms and rises again to 38.9 C at 40 ms (`wet_bulb_steady.png`). The bulk (alpha > 0.999, 35 cells)
follows the same cycle (35.5 to 38.4 C in 3 ms), so it is not a sampling artefact. The evaporation rate swings
between 0.6 and 1.2 times the quasi-steady rate with the same ~25 ms period, while the drop radius shrinks smoothly
(25 to 22.8 um). The cycle starts when interface cells change sides of alpha = 0.5 (16-19 liquid interface cells in
the octant): the vapour flux is evaluated on liquid/gas faces, so a cell switching sides changes the evaporating
area in steps that the drop temperature integrates. The earlier "36.10 C at 30 ms, still rising" was a point on
this cycle. Mean of the written fields over 20-40 ms: about 37 C (+0.7 K). At 8 cells/R (50653 cells, run to 32 ms, `wet_bulb_steady_c8.json`) the cycle is smaller and shorter but does not go away: between episodes the liquid relaxes to 36.16-36.18 C (-0.2 K from theory) and episodes at 13, 21 and 28 ms (period ~8 ms instead of ~25 ms) lift it by +0.4, +0.4 and +1.3 K (37.65 C at 31 ms, still rising). The evaporation rate averages 1.01 times the wet-bulb rate over 30-32 ms. So refinement shrinks the error between episodes (5 cells/R: -0.5 K at 37 ms; 8 cells/R: -0.2 K) but the stepwise liquid/gas switch of the flux faces remains; a smooth (alpha-weighted) switch is the likely fix (not done). The 8 cells/R run slows down 10x during an episode (spurious velocities raise the Courant limit), which is why it stopped at 32 ms.

## Not yet

- Heat transfer and evaporation together with **unresolved** particles (fluid-fraction energy and vapour equations), and
  particle temperature (needed for the drying drop with solid particles).
- Boiling (> 100 C core).
- Single global composition for the smeared vapour source (one drop only).
- `capillaryDtCoeff` is an option in demInterFoam, off by default so validated cases are unchanged (boundary regression bit-identical). Set e.g. `capillaryDtCoeff 1;` for small drops or fine meshes. Checked: 0.5 mm cells, coefficient 0.05 gives 1.848e-5 s, the exact formula value, serial and parallel. The resolved settling sphere falls 1.5% less with it on.

## Reproduce

- Cases: `tools/evap/mkcase.py <dir> --geom slab1D|drop3D|film3D|stream3D --json '{...}'` (compressible), then `<dir>/Allrun`.
- `tools/evap/to_incompressible.py <src> <dst> [rhoG]`: demInterFoam copy of a mkcase case.
- `tools/evap/to_compressible.py <src> <dst> [pAbs] [--absolute]`: compressible copy of a demInterFoam case (e.g.
  `cases/parallelBoundaryTests`), gauge `p_rgh` + `constant/pRef`.
- Analysis: `slab_analysis.py`, `drop_heat_analysis.py`, `stefan_analysis.py`, `d2_compare.py`, `wb_analysis.py`,
  `stream_analysis.py`, `frame_analysis.py`, `lamb_analysis.py`, `par_compare.py`; references `ref1d.py`, `wetbulb.py`.
