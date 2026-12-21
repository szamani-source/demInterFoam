# Dissolved solids (solute) module (roadmap D4b)

Switched on by `constant/soluteProperties` (absent: off; both solvers bit-identical to v0.6.x, checked field by field).
Code: `src/demModules/solute/soluteModel` (libdemModules), created in `createSolute.H` of `demInterFoam` and
`compressibleDemInterFoam`. Builds on the validated interface setup (paraboloid curvature, potential force, PLIC face
fraction) and on the existing modules: evaporation (water activity hook), suspension crust (precipitate feedback),
variable surface tension (solutal Marangoni through `soluteField`). Nothing validated was changed; the only edits
outside the new module are a default-1 activity factor in the evaporation module and a `crustSolids()` accessor in the
suspension (both bit-identical when the solute module is off).

## Model

| Part | What it does | Keys (`constant/soluteProperties`) |
|---|---|---|
| Transport | `d(alpha w)/dt + div(alphaPhi w) - div(D grad w) = 0` for the solute mass fraction `w` (field `wSolute`), with the liquid flux of the VoF advection, on faces between cells that hold liquid only. Water that evaporates leaves its solute behind, so `w` rises at a receding surface. Solute conserved to round-off (log `postProcessing/solute/solute_<t>.dat`). | `D` (1e-9 m2/s), `w0` (0.05), `alphaMin` (1e-3), `transport` (true) |
| Hardt-Wondra drift correction | With the default smeared liquid sink of the evaporation module the evaporated volume vanishes in pure liquid cells about two cells under the surface, and the liquid between drifts into them. Carried by that flux the solute piled up at the sink layer, not at the surface (film test below: errors 25-50% of the enrichment, surface cells depleted). The correction removes the drift from the solute flux: `laplacian(psi) = (mDot - psiL)/rho_l` on the liquid, flux `alphaPhi - grad(psi).Sf`, so the solute sees the liquid leave where the evaporation module puts the interface flux. | `hardtWondraCorrection` (true; no effect without evaporation or with `liquidSink sharp`) |
| Water activity | Interface vapour pressure `a_w(w) pSat(T)` of each liquid cell, in the face flux, liquid-cell Ys and residual evaporation. | `activity none / raoult / norrish / constant / table`; `molWeightSolute` (58.44), `molWeightSolvent` (18.015), `vantHoff` (i, 1), `norrishK`, `activityValue`, `activityTable ((w aw) ...)` |
| Solubility, precipitation | `wSat(T) = wSat + dWSatdT (T - TSat0)`. A liquid cell nucleates at `w >= supersaturation wSat` if it touches the surface (default) or anywhere; cells holding crystals, or next to a cell holding `sGrowthMin`, grow as soon as `w > wSat`. Excess solute goes (instantly, or relaxed over `precipitationTime`) into the immobile crystal field `sSolute` (crystal volume per cell volume). | `precipitation` (false), `wSat` (0.264), `dWSatdT`, `TSat0`, `supersaturation` (1), `nucleation surface / anywhere`, `rhoCrystal` (2165), `precipitationTime` (0), `sGrowthMin` (1e-3) |
| Dry residue | Solute of a cell that dries out (alpha < alphaMin) is deposited into `sSolute` (no solute lost). This thin residue (~alphaMin w rho_l/rho_crystal per emptied cell) does not seed crystal growth. | |
| Crust feedback | With `constant/suspensionProperties` `crust true` (use `c0 0` for a drop without insoluble particles) `sSolute` is added to the crust solids the fluid sees: Kozeny-Carman drag, pore diffusion `(1 - s)^n`, Knudsen and crust-limited evaporation options of the suspension crust. Particle locking unchanged. `cases/solute/addCrust.py` writes it. | suspension keys |
| Solutal Marangoni | `surfaceTensionProperties`: `soluteField wSolute; dSigmadC <N/m per unit w>; c0 <w ref>;` (existing hook of the Marangoni module). | |

Schemes and solvers (`cases/solute/addSolute.py` adds them): `div(phiLSolute,wSolute)` (vanLeer), laplacian default,
solvers `wSolute` (PBiCGStab/DILU, 1e-14) and `soluteDrift` (PCG/DIC, relTol 1e-8).

Limitations: constant solution density and viscosity; precipitation does not shrink the solution volume; precipitate
does not redissolve; the activity and nucleation use the cell-average `w` of the surface cells, so the enrichment layer
`D/v` (v = surface speed) must be resolved (about 2 cells: see the onset results); with unresolved (point) particles
the module counts liquid as alpha (not alpha alphac) per cell; in the compressible core the suspension (and so the
crust feedback) does not exist yet. With a drying acceleration F (scaled runs) scale `D` by F to keep the solute Peclet
number.

## Verification (`cases/solute`)

Cases: `mkfilm.py` (film on a wall evaporating isothermally into a short gas column, periodic cross-section, 368 K),
`mkdrop.py` (isothermal 25 um drop, octant, still dry gas, d2-law drying), `mklayers_solute.py` (two-layer Marangoni
benchmark driven by a frozen solute field). Reference: `soluteRef1d.py` (1D moving-boundary diffusion, planar and
spherical, Landau transform, conservative implicit, driven by the run's own surface position; self-check: steady
drop enrichment 1.211 vs Vehring 1.202 at Pe 1). Analysis: `analyse_film.py`, `analyse_activity.py`,
`analyse_precip.py`, `analyse_drop.py`.

| Test | Reference | Result |
|---|---|---|
| T0 Module off | v0.6.x binaries, same cases | All written fields bit-identical: demInterFoam film (evaporation, point particle), compressible film, demInterFoam film with suspension crust + Knudsen + crust-limited evaporation |
| T1 Receding film, 1D moving-boundary reference (`solute_film_profiles.png`) | `soluteRef1d.planar` with the run's film thickness | Without the drift correction: peak two cells under the surface, max profile error 50% of the enrichment (panel a). With it: Pe 4 (cell Pe 0.2) max 1.7%; Pe 40 at 1.5 um cells (cell Pe 2) 5.5%, at 0.75 um 3.5%. Solute conserved to 1e-11 |
| T2 Water activity | Stefan `rho_g D/L ln[1/(1 - Y_s)]`, Y_s from a_w pSat | Rate/analytic 1.011 pure water, 1.005 with a_w = 0.7 (rate 0.44x of pure water), 1.009 Raoult NaCl (i = 2, w 0.10-0.13 at the surface) (30 um gas column) |
| T3 Precipitation onset, film (wSat 0.2, Pe 40) | reference, same nucleation criterion | Onset +233% / +45% / +20% late at 1.5 / 0.75 / 0.375 um cells (0.5 / 1 / 2 cells per enrichment layer D/v); crystals + dissolved conserved to 1e-11 |
| T4 Drying drop, octant 5 cells/R, d2 law (`solute_drop_enrichment.png`, `solute_drop_profiles.png`) | `soluteRef1d.spherical` with the run's R(t), sampled over the same one-cell shell | E within 1.0% (Pe 1.1), 2.0% (Pe 3.5, before the crust), 5.2% (Pe 11) on average, max 4/6/18%. Radial profiles match inside the drop. At 5 cells/R the surface-cell mean is well below the true surface value (Pe 3.5: 1.24 vs 1.72; Vehring steady 1.72, reference 1.21 at Pe 1.1 vs Vehring 1.23) |
| T4b Crust onset in the drop (Pe 3.5, wSat 0.12, w0 0.05) | true surface reaches wSat 1.25 ms (Vehring estimate 1.23 ms); one-cell shell 2.03 ms | 1.69 ms; 12% of the solute crystallised by 2.5 ms. Onset needs about 2 cells per enrichment layer R/Pe (cpr ~ 2 Pe) to converge to the surface value |
| T5 Crust feedback | film with the precipitate in the suspension crust vs without | Thin NaCl crust (s ~ 0.01-0.02): evaporation rate -1% after 3 ms; runs normally |
| T6 Solutal Marangoni | two-layer exact Stokes solution; thermal run with the same sigma field | Velocity equals the thermal run to 2e-5; interface velocity -2.5% vs exact at N = 32, as the thermal case |
| T7 Compressible = incompressible | film, Raoult + precipitation, 1.5 ms | Liquid volume 3e-6, surface w 1e-5, crystals 0.16% |
| T8 Serial vs 3 procs (processorCyclic in the periodic film, Raoult + precipitation) | serial | Cell by cell: w 6e-7, crystals 3e-7, alpha 4e-7, U 2e-7 m/s (pressure-solver tolerance level, as the other modules) |

What it means for the drying-drop work: the solute module reproduces the classic enrichment physics where the
enrichment layer is resolved. For spray-drying salts or sugars (D ~ 5e-10 m2/s, kappa ~ 1e-8 m2/s for a 50 um drop in
150 C air, Pe ~ 2-3) 5 cells/R gives the bulk profile but not the surface value; crust timing needs ~8-10 cells/R
(a cluster run). With F-scaled runs scale D by F.
