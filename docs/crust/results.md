# Crust module: test 2 results

## Update 2026-12-18: four methods, after the liquid-volume fix

The runs below supersede the explicit DEM numbers in the next section. Those earlier runs had a bug in
`conserveLiquidVolume` with point particles: it measured alpha*V while the sink and the reference count liquid as
alpha*alphac*V, so once particles crowd the surface it added back up to 20% of the evaporated liquid per step
(6.6% even without the crust). New option `conserveLiquidVolumeFluidFraction true` (resolvedCouplingProperties,
default true since 2026-12-18) measures alpha*alphac*V; corrections drop to ~4e-4% per step. It also removed the CG/MP-PIC blow-ups.
`residualEvaporation true` (evaporationProperties, default false) drains isolated cells with alpha <= 0.5.
Both are on in the crust cases (`mkcase.py crust=1`). Plot `test2_four_methods.png` (`compare_crust.py`).

| Method | t_lock (ms) | crust outer / R0 | crust inner / R0 | porosity | dry (ms) |
|---|---|---|---|---|---|
| explicit DEM (58 particles) | 2.59 | 0.68 | 0.43 | 0.58 | 3.66 |
| CG-DEM ratio 2 (7 parcels) | 3.80 | 0.51 | 0.25 | 0.51 | 4.31 |
| MP-PIC (7 parcels) | 3.76 | 0.52 | 0.22 | 0.55 | 4.39 |
| continuum (suspension crust) | 2.96 (cells lock 2.2-4.8) | ~0.8 | ~0.5 (80% of solids) | ~0.65 | 4.92 |

- Explicit DEM is the reference. Lock radius 0.68 R0 is unchanged from the earlier run; lock is 0.2 ms earlier and the
  grain dries 1.1 ms earlier, because the old correction had been putting liquid back.
- CG-DEM and MP-PIC: 7 parcels cannot form a skin; they lock only when the liquid has shrunk onto them (shell-model
  radius 0.51-0.52 R0, 4 of 7 parcels locked). Need far more parcels (lower coarse-graining) for a crust.
- Continuum: locks cell by cell from 2.2 ms. 80% of the solids end in a shell at 0.5-0.8 R0 with solids fraction
  0.3-0.38 (one or two cells thick at 5 cells/R); the last 20% deposit inward as the core dries, so 10/90% percentiles
  (table: 0.14-0.82) overstate the shell. Too porous and too thick versus DEM, as expected for one-cell resolution.
- Continuum serial vs 2 processors (split at x = 8 um through the shell), at 3.44 ms: crust solids 6.561 vs 6.557e-16
  m3 (0.07%), liquid 1.2365 vs 1.2407e-15 m3 (0.34%), max cell difference in sCrust 0.012.
- Continuum without the crust is bit-identical to 6ae5970 (all fields after 0.34 ms).
- Making `conserveLiquidVolumeFluidFraction` the default (2026-12-18): parallel-boundary regression unchanged (kernel
  case bit-identical: box full of water; resolved/surface/contact cases do not use alphac). Bubble column (point
  particles, free surface), 0.1 s: particles move by at most 0.022 mm, corrections 1e-4% per step either way.

## First run (2026-12-17, before the liquid-volume fix)

50 um water drop, 58 x 3 um silica in the octant (phi0 0.1), 150 C air, liquid rho/50, sigma 0.002, 5 cells per radius,
explicit DEM. Reference = same case without the crust module. Plot: `test2_crust.png`; numbers from
`cases/dryingDrop/analyse_crust.py` (`/mnt/project-files/crust/test2_crust.json`).

| Quantity | Value |
|---|---|
| Skin jammed (coverage 0.80, 40 surface particles) | t_lock = 2.79 ms |
| Lock radius (crust outer radius, 90th pct of r + R_p) | 16.8 um = **0.68 R0** (shell model with phi_c 0.6: 0.55 R0) |
| Crust inner radius / thickness | 0.44 R0 / 0.23 R0 (about 2 particle layers) |
| Crust porosity | 0.54 |
| Locked fraction | 0.91 at jamming, 1.0 by 3.1 ms |
| Outer radius after locking | constant (by construction: locked particles are fixed) |
| Liquid after locking | recedes inside the crust: liquid-equivalent radius 0.59 R0 at lock, 0.45 at 4 ms, 0.20 at 4.75 ms |

- Without the crust the drop kept shrinking (0.57 R0 at 3.35 ms) and pushed the shell inward and into the core
  (particles down to 0.32 R0), as before. With it, the shell stays where it jammed and the grain is a hollow shell of
  outer radius 0.68 R0: at this Peclet number the particles collect at the surface, so the skin jams well before the
  shell model's fully packed sphere (0.55 R0).
- Drying rate before locking is unchanged (same curve as the reference). Right after locking it drops to ~0.1-0.2 of
  the initial rate for ~0.3 ms (the surface leaves the outer skin and vapour has to cross the dry pores, rho D eps^1.5),
  then recovers to ~0.2-0.35 as the surface sits inside the crust.
- **Serial vs parallel** (restart at 2.5 ms, 3 processors, processor boundaries at x = 8 um and y = 8 um through the
  shell): lock at 2.814 vs 2.796 ms, crust outer radius 16.73 vs 16.74 um, inner 11.01 vs 11.01 um, porosity 0.548 vs
  0.542, liquid radius 13.77 vs 13.81 um at 3.0 ms; 56 vs 57 of 58 locked. Every processor took the same lock decisions
  (inactive parcels after reconstructPar = locked count). The small differences are DEM trajectory divergence from the
  pressure-solver tolerance (as in the earlier frame test), not a boundary error.
- **Off = bit-identical**: test 2 without crustProperties, 624 steps, fields, particles and lagrangian identical to 6ae5970.

## Limitations found

- 5 cells per radius is coarse for a 2-layer crust (about one cell thick) and for the shrinking core after locking.
- (Fixed by `residualEvaporation`.) Evaporation stalls with 0.8% of the liquid left (t > 4.75 ms): 4 cells with alpha < 0.24 that never hold a liquid
  cell (alpha > 0.5), so the interface evaporation model has no surface there; the residue then heats to 144 C.
  Independent of the crust module; needs a sub-cell drain for isolated low-alpha cells (next step), and a finer mesh.
- The receding-front radius (|grad alpha|-weighted) is noisy once the liquid sits in the crust pores.
- One drop per case (radii from `centre`).
