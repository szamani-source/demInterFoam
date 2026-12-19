# M4: drying drop vs experiment (Nesic & Vodnik colloidal silica)

First comparison of the solver's drying drop with measurements: the colloidal-silica drops of
Nesic & Vodnik (1991, Chem. Eng. Sci. 46, 527) at 101 and 178 C air.

## Experiment and data

| | 101 C | 178 C |
|---|---|---|
| drop radius R0 | 0.98 mm | 0.96 mm |
| initial mass (measured) | 4.578 mg | 4.287 mg |
| solids | 30 wt% colloidal silica, 16 nm (volume fraction 0.163) | same |
| air speed | 1.73 m/s | 2.5 m/s (Bhattacharjee 2024; Handscomb 2009 gives 1.4 m/s) |
| air humidity | RH 0.4 % | not stated (run with dry air) |
| initial drop temperature | 29.8 C | 17 C |

The measured points (mass and centre temperature against time) are in
`cases/nesicVodnik/nesic_vodnik_data.json`. They were taken from the vector (EPS) figures of
Bhattacharjee & Gnanaskandan (2024, arXiv 2402.13480, CC BY-NC-SA 4.0): each marker's position
in the PostScript code, mapped to the axes through the tick positions. These are exact
re-plots of the figure, so no hand digitising was needed. The original 1991 tables are not open access.

Consequence for the method: 16 nm particles cannot be explicit DEM (about 1e16 particles in
the drop). This case uses the **continuum suspension module** (`src/demModules/suspension`,
with the crust/locking option of M1). DEM, CG-DEM and MP-PIC stay on the 3 um test-2 drop.

## Case

`cases/nesicVodnik/mknv.py <out> case=101|178 F=100 cpr=8 nProcs=4 endReal=90` builds on
`tools/evap/mkcase.py --geom stream3D` + `to_incompressible.py`, so it uses the validated
demInterFoam defaults: paraboloid curvature, potential force, geometric PLIC face fraction,
capillary time-step limit, and stencils that are safe on parallel and cyclic boundaries.
- Quarter domain (symmetry planes y = 0, z = 0), uniform core of R0/cpr cells to 1.5 R0, graded to
  5 R0 upstream and sideways and 12 R0 downstream. The drop is held at the origin by the holdDrop force (filament).
- Water near the wet bulb (rho, mu, k), slurry heat capacity. Air at the film temperature
  (1/3 rule): rho, mu, k, D_v from standard correlations. Vapour pressure from IAPWS.
- Suspension: c0 = 0.163, cMax 0.64, crust on (cLock 0.95, Kozeny-Carman with d = 16 nm,
  vapour diffusion through the crust rho D (1 - s)^1.5), Krieger viscosity.
- New option `DBrownian` (suspension module, default 0, so existing cases are unchanged):
  constant Brownian diffusivity of the solids added to the packing diffusivity. It is set
  to the Stokes-Einstein value of a 16 nm sphere (3.8e-11 m2/s) times F.
- Drying acceleration F = 100 (liquid density / F, viscosity kept), real time = F x simulated
  time. Mass: m = m0 - F * 4 * integral(mDot dt), where mDot is the real gas-side rate.
- `analyse_nv.py` plots mass and centre temperature against the measured points.

## Why the scaled runs are valid (Peclet and capillary numbers)

`cases/nesicVodnik/scaling_numbers.py` prints the groups. With the liquid density divided by F and
everything else kept, the times that matter change as follows:

| group | test 2 real | test 2 scaled (F 50, sigma 0.002) | NV 101 real | NV scaled (F 100) |
|---|---|---|---|---|
| drying Peclet R Rdot / D (Brownian) | 1.2e4 | 5.8e5 | 390 | 390 (D x F) |
| capillary number mu Rdot / sigma | 1e-6 | 1.8e-3 | 1.6e-7 | 1.6e-5 |
| particle drag / capillary force 3 pi mu Rdot / sigma | 9e-6 | 1.7e-2 | 1.5e-6 | 1.5e-4 |
| drying time / capillary time | 1.7e4 | 400 | 1.8e4 | 1.8e3 |
| drying time / liquid viscous time | 282 | 282 | 51 | 51 |
| drying time / liquid conduction time | 60 | 60 | 11 | 11 |
| drying time / gas diffusion time | 1.4e4 | 280 | 2.1e3 | 21 |
| gas Weber number | 0 | 0 | 0.09 | 0.09 |

(Rdot = R0 / drying time; order-of-magnitude values.)

1. **Exactly preserved.** The liquid viscous, thermal and recession times all shrink by F, so the
   internal Reynolds and Fourier numbers and the Biot number are unchanged. The gas side is not
   scaled at all, so the evaporation flux, Re, Sh, Nu and wet-bulb temperature are the real ones.
2. **Peclet number.** For colloids (Nesic-Vodnik) the Brownian diffusivity is multiplied by F,
   so Pe is preserved exactly. For the 3 um particles of test 2 Pe is 1e4 in the real drop and
   6e5 in the scaled one. Both are far into the ballistic limit: the back-diffusion length
   D/Rdot is 2 nm (real) against a 3 um particle, so the surface sweeps up every particle it meets,
   and the shell structure no longer depends on Pe. Scaling only moves the run deeper into the
   same limit. Tatsumi et al. and Xia & Kamlah accelerate their runs in the same way.
3. **Capillary number.** It rises by F (test 2 also lowers sigma, so 1750x in total), but it stays
   below 2e-3. The particle-capture ratio (Stokes drag on a particle against the capillary force
   that pins it to the surface) stays at or below 1.7e-2, so particles are still captured by the
   receding surface as in the real drop. The drop is still quasi-static: drying is at least
   400 capillary times long.
4. **Gas side quasi-steady.** The gas diffusion time is at least 20 times shorter than the scaled
   drying time, so the gas still sees a steady drop.
5. **Not preserved, and why it is acceptable.**
   (a) The liquid:gas density ratio falls (1200 to 24 in test 2, 930 to 9 in NV). No result
   depends on it: there is no gravity, and the held drop's inertia is controlled.
   (b) Internal circulation driven by gas shear (NV stream) is not sped up: its speed is set
   by the shear stress and viscosity, which are kept, so circulation turns over F times less
   often per drying time. In the real 1 mm drop the circulation Peclet number is about 1e5. In
   the scaled one it is about 1e3, which still mixes the solids. Checked from the run, see results.
   (c) Marangoni stresses: use `sigmaTScale 1` with F-scaling (marangoni-module rule), which keeps the
   Marangoni:shear ratio.

## Results

(filled in below as runs finish)

## Cost of production runs (M3 sizing)

See the section "Run sizing" below.
