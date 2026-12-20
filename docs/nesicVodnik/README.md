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

### Gas side: grid and F check (101 C, 0.4 s real, `gas_side.py`)

Sh from the evaporation rate, Nu from the energy balance of the drop, against Ranz-Marshall (RM) at Re 183, Sc 0.60,
Pr 0.71 (RM Sh 8.84, Nu 9.25; Whitaker Nu 8.41):

| cells per radius | 6 | 8 | 12 | 16 | 8 at F = 10 |
|---|---|---|---|---|---|
| Sh | 8.25 | 8.21 | 7.94 | 8.25 | 8.49 |
| Nu | 7.44 | 7.53 | 7.70 | 8.05 | 7.41 |

- Sh is grid-converged and 7% below RM (RM is known to run high at Re ~ 200).
- Nu is still climbing at 16 cells/R. The thermal boundary layer (~0.16 mm, Pr > Sc) is only 1.5-2.7 cells thick.
  At 8 cells/R the heat reaching the drop is ~19% low against RM, so the drop settles ~4 K below the psychrometric
  wet bulb (~32.5 C) and evaporates ~20% slower (lower vapour pressure at the surface).
- F = 10 and F = 100 give the same Sh and Nu within 3%: the drying acceleration leaves the gas side alone, as argued above.

### 101 C drop (8 cells/R, F 100, 4 cores, ~5 h)

![Nesic-Vodnik 101 C](nesic_vodnik_101C.png)

`make_figure.py`: (a) mass, (b) centre temperature, (c) mass against time multiplied by the ratio of first-stage rates
(simulated 0.0295 mg/s against a fit of 0.0437 mg/s to the measured points up to 48 s; ratio 0.68). Runs:
close-packing lock (cMax 0.64) from 0 to 33 s, then the gel-point run (cMax 0.42, lock at 0.40) restarted from 30 s.

1. **First stage.** The drop dries at 0.68x the measured rate and sits at 28.5-29.5 C against the measured 32-35 C.
   Both follow from the under-resolved heat transfer above (Nu -19% at 8 cells/R). The measured points scatter a lot
   (10-20 drops per curve; the 19.7 s point is 0.5 mg below its neighbours). The thermocouple and radiation also add
   heat in the experiment.
2. **Internal circulation mixes the drop.** At Re 184, shear-driven circulation keeps the 16 nm solids nearly uniform:
   the highest local fraction fell from 0.52 at 9 s to 0.33 at 30 s while the mean rose. A crust locking at close
   packing (0.61) would therefore form only when the mean reaches ~0.6, at ~95 s (the run, rescaled).
   The measured mass at the temperature jump (2.3 mg at ~63 s) puts the mean at ~0.39.
   That is the gel point of colloidal silica, not close packing. With the lock at 0.40, the crust starts at 92 s of
   simulated time: **62 s after rescaling by the first-stage rate, against ~63 s measured**, at 2.38 mg (measured ~2.3 mg).
   The lock fraction was chosen from the same data, so this checks that the mixing and lock dynamics are consistent;
   it is not a blind prediction. For comparison, the 1D reduced model (calibrated on the still-air test 2, Pe_mix 28)
   locks at 50 s because it does not have this mixing.
3. **Second stage: not reproduced.** In the experiment the rate collapses and the centre reaches 95 C within 16 s of
   locking. In the run the rate falls only 20% in the 23 s after locking (1.67e-8 to 1.32e-8 kg/s) and the temperature
   stays at 30 C. Causes:
   (a) at 8 cells/R the crust is 1-2 cells thick;
   (b) the interface coupling at a meniscus inside a crust cell uses the free-gas diffusivity, so only gas-gas faces
   feel the crust;
   (c) there is no Knudsen diffusion: 16 nm pores against a 0.14 um mean free path cut D ~10x (D_K ~ 3e-6 vs 3.1e-5 m2/s).
   v0.6.5 adds (b) and (c) as options; see "Crust drying physics" below.

### Why the drop is cold: each cause tested (v0.6.5, `temperature_gap.py`)

The first-stage drop is 4 K cold at 101 C and 7-12 K cold at 178 C against the thermocouple. Each candidate was
tested with runs or with the surface heat and vapour balance fed by the runs' own Nu and Sh (the balance reproduces
the 8 cells/R run within 0.2 K at 101 C and 1.8 K at 178 C).

| cause | test | effect on the drop temperature |
|---|---|---|
| gas-side resolution (Nu) | grid runs 6-16 cells/R: Sh converged (8.2, -7% vs Ranz-Marshall), Nu still rising (7.5, 7.7, 8.05 = -19, -17, -13%) | +0.8 K at 16 cells/R; +2.6 K (101 C) / +3.2 K (178 C) if Nu reaches Ranz-Marshall |
| interface-cell conduction model | runs at 8/12 cells/R: sharp series conduction on the interface faces (Nu 7.46, 7.71) and phase-wise cell conductivity (7.36) change nothing; arithmetic mixing raises Nu to 8.54 only by smearing liquid conductivity into gas cells | not the cause |
| radiation from the hot duct | new `radiation` option, run from 90 s (101 C): absorbed 3.9 mW, drying rate +4% | +0.8 K (101 C, run), +1.2 K (178 C, balance) |
| supply-air humidity | 101 C: RH 0.4% given (Y 0.0025). 178 C: not stated, run dry; lab air Y 0.0025 | 0 (101 C), +0.7 K (178 C) |
| sensor/holder conduction | fin estimate: 5 mW per element (50 um thermocouple wire, 0.2 mm glass filament) to 20-45 mW (copper wire, 0.5 mm filament) at 101 C, twice that at 178 C; the published papers do not give the holder | +0.55 K per 5 mW at 101 C, +0.3 K per 5 mW at 178 C (balance) |
| what the thermocouple reads | the measured MASS loss implies the surface temperature: 101 C 32-36 C (agrees with the thermocouple, 33-35 C); 178 C 38-42 C (thermocouple 44-49 C) | at 178 C the thermocouple reads 4-8 K above the drop that the mass data imply |

Conclusion. At 101 C the drop really is ~33 C (mass and temperature data agree); the model is cold by the unconverged
gas-side heat transfer (~2.6 K at 8 cells/R) plus the radiation that v0.6.4 lacked (0.8 K, now an option).
At 178 C the mass data put the drop at ~40 C, so most of the 7-12 K gap is the thermocouple reading high (conduction
along the sensor, larger at 178 C), and the remaining ~2-3 K is again Nu. Bhattacharjee's 1D model reaches 33.3 C at
101 C with Ranz-Marshall transfer; Handscomb et al. (2009) also under-predicted the 101 C temperature. The fix on
our side is resolution of the thermal boundary layer (12-16+ cells/R near the drop, or local refinement), which is
the big-machine run in the sizing table.

### 178 C drop, first stage (8 cells/R, F 100, to 35 s)

![Nesic-Vodnik 178 C](nesic_vodnik_178C.png)

Air at 2.5 m/s (Re 213), dry, lock at the gel point as at 101 C. The drop plateaus at 36.5-37.8 C, against a converged-transfer wet bulb
of 40.9 C (42.1 C with radiation, 44.4 C with humid air) and 44-49 C measured. It dries at 0.56x the measured rate
(mass 3.74 vs 3.12 mg at 10.2 s, 2.75 vs 1.62-1.72 mg at 28 s), so no crust forms before 35 s; the measured temperature
jump is at ~28-30 s. The deficit is larger than at 101 C because the higher Re thins the thermal boundary layer further.
The boiling stage (centre above 100 C, measured after ~40 s) needs a boiling model (the evaporation module caps the
surface vapour pressure below ambient).

### Crust drying physics (v0.6.5) and the second stage

Three options, all off by default (off = bit-identical to v0.6.4, checked on the gas-side case):

| option | where | what |
|---|---|---|
| `knudsen true; molWeightVapour 18.015; dPore 0;` | suspensionProperties (crust true) | vapour diffusion in the crust pores in series with Knudsen diffusion: D/(1 + D/D_K), D_K = d_pore/3 sqrt(8RT/(pi M)), d_pore = (2/3)(1-s)/s dCrust (16 nm silica: d_pore 16 nm, f_K ~ 0.1) |
| `crustLimitedEvaporation true;` | suspensionProperties | the interface (meniscus) coupling of the evaporation module uses the pore factor (1-s)^n f_K of the gas-side cell, as the vapour diffusion does; before, a meniscus inside the crust evaporated as a free surface |
| `radiation { active true; emissivity 0.95; Tsurroundings 374.15; }` | evaporationProperties | grey exchange with the duct walls, q = eps sigma (Tw^4 - Ts^4) on the condensed surface (liquid, plus crust solids), area density 2 phi |grad phi|, implicit linearisation; both solvers (`src/demModules/heat/surfaceRadiation`) |

All parallel/cyclic-safe: cell-local factors with `correctBoundaryConditions`, the coupled-face loop of the evaporation
module reads the neighbour factor with `patchNeighbourField`, the radiation area uses `fvc::grad`.
`mknv.py ... knudsen=1 crustEvap=1 radiation=1` writes them.

Runs (8 cells/R, all three options on), restarted from the v0.6.4 runs just before the crust forms:

| | 101 C (restart 90 s, to 135 s) | 178 C (restart 35 s, to 58 s) |
|---|---|---|
| crust starts (1% of solids) | 92 s, unchanged | 36.6 s (old run had none by 35 s) |
| drying rate after the crust | -44% by 135 s (1.79e-8 to 1.00e-8 kg/s); v0.6.4: -20% by 115 s | -30% by 55 s (1.04e-8 to 7.2e-9 kg/s, quarter) |
| centre temperature after the crust | 28.8 C at 90 s (+0.8 K radiation) to 44.9 C at 135 s, rising 0.6 K/s; v0.6.4 stayed at 29.7 C | 37 C at 36 s to 57 C at 58 s, rising 1.3 K/s at the end |
| measured | rate collapses, centre 35 to 95 C in 16 s | centre ~60 to 178 C between 35 and 47 s (boiling) |

![Nesic-Vodnik 101 C with the crust physics](nesic_vodnik_101C_crust.png)

![Nesic-Vodnik 178 C with the crust physics](nesic_vodnik_178C_crust.png)

The second stage now starts: the centre heats once the crust closes, where v0.6.4 stayed at the wet bulb. It is still
5-10 times slower than measured. At 8 cells/R the crust is 1-2 cells thick and the wet core keeps a free liquid
volume; the meniscus only recedes into the crust one cell at a time. The crust also holds liquid that cannot move
(16 nm Darcy drag, no capillary suction), so the core cannot drain to the surface or open a central void, which is a
likely reason the measured centre heats so early (the thermocouple sits at the centre). Next: 12-16 cells/R on the big
machine, and a capillary-pressure option for the liquid in the crust. The 178 C boiling stage needs a boiling model.

## Run sizing (M3 and M4 production)

Measured costs on this 4-core container:
- Test 2 (50 um drop, octant, 5 cells/R, rho/50 and sigma 0.002): about 900 CPU s per simulated ms, ~1 CPU-h per run
  (fluid dominates; DEM, CG-DEM and MP-PIC cost the same).
- Nesic-Vodnik 101 C (quarter stream domain, 8 cells/R, 24.7k cells, F 100): 0.073 s per step on 4 cores,
  dt 4.8e-6 s (capillary limit), 0.9 s simulated = 189k steps = 3.6 h wall, ~15 CPU-h.

The capillary limit dt ~ sqrt(rho_avg h^3 / (2 pi sigma)) sets the step. At real properties (F 1,
sigma 0.072) test 2 gets dt about 15% larger than in the scaled run (rho/50 and sigma/36 nearly cancel). It needs
the real drying time (~0.2 s to the end of the shell stage instead of 4 ms), so 43x the steps.
Refining from 5 to 10 cells/R gives 8x the cells and 2.8x the steps.

| run | CPU-h | wall on this 4-core container | wall on a 32-core machine |
|---|---|---|---|
| M3 test 2 real properties, 5 cells/R, 1 run | ~45 | ~12-15 h (in-turn babysitting) | ~6-8 h (octant has ~25k cells: 4-8 cores per run is the useful limit) |
| M3 F sweep at real sigma, 5 cells/R (F 5, 20, 50) | ~20 + 10 + 6 | ~10 h | concurrent with the above |
| M3 test 2 real properties, 10 cells/R, 1 run | ~1000 | ~10-12 days (not feasible) | ~40-45 h |
| M4 Nesic-Vodnik, 12 cells/R (grid check), each temperature | ~90 | ~1 day | ~4 h |
| M4 Nesic-Vodnik, 16 cells/R (gas boundary layer at Re 184 resolved by ~3 cells), each temperature | ~360 | ~4 days | ~14 h |

**Verdict: the 16-32 core machine is needed for M3.** The 5 cells/R set (~80 CPU-h) can just about run here, but only as
~1 day of in-turn runs that die if the session restarts. The 10 cells/R runs that Paper 3 needs (~1000 CPU-h), and the M4 grid
convergence (~450 CPU-h per temperature at 12 + 16 cells/R), need 16-32 cores. That is ~2 days of wall time on 32 cores, against
weeks here. 32 cores pays off mainly by running the M3 set concurrently (one F sweep + seeds = 6-8 jobs of 4 cores).
