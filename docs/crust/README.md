# Crust / locking module (milestone M1)

Switched on by `constant/crustProperties` (absent: off, results bit-identical). Code: `src/demModules/crust/particleCrust`,
called from the point-particle coupling (`resolvedCoupling::updateCrust`); locked parcels are fixed bodies in
`sphereContact`. Needs `unresolved true; unresolvedCapillary true;` (FatalError otherwise). demInterFoam only for now:
compressibleDemInterFoam builds with it but has no heat/evaporation with point particles yet.

## Model (porous shell resolved in 3D, Sia's choice D2)

1. **Skin jamming** (`criterion coverage`, default). Particles cut by the liquid surface form the skin. Its coverage =
   projected particle area / area of the sphere through their centres (within the domain; 1/8 sphere for the octant).
   The skin is jammed once coverage >= `coverageLock` (0.8; random close packing of frictional discs is ~0.77-0.84)
   for `nLockSteps` (5) steps.
2. **Locking.** At jamming every surface particle with a contact locks; the network below locks through particles with
   >= `zLock` (3) contacts touching a locked one; particles caught later lock when they touch the crust. Contacts:
   centre distance < (R1+R2)(1+`contactTol`), periodic and symmetry-plane images counted.
   `criterion contacts` (per particle, >= zLock contacts) is kept but locks small surface clusters far too early
   (a 5-particle cluster at R/R0 0.85 in test 2). `criterion solidsFraction` (kernel solids fraction >= `phiLock`)
   is for MP-PIC parcels, which have no contacts.
3. **Locked particle** = OpenFOAM inactive parcel (the `active` flag is written with the cloud, so locks survive
   restarts and decomposition): zero velocity, immovable in contacts (local pairs and ghosts across processor/cyclic
   boundaries). It keeps its volume in the fluid fraction, its drag (fixed porous medium, two-way coupled) and the
   sub-cell capillary reaction on the liquid.
4. **Liquid recedes into the shell.** The VoF surface moves through the locked shell (pores are sub-cell). In the dry
   crust vapour diffuses through the pores: rho D eps^n, `diffusionExponent` n (1 = the fluid-fraction form already in
   YEqn; 1.5 = Bruggeman tortuosity).
5. **Output for the 1D model** (`postProcessing/crust/crust_<startTime>.dat`): t, locked/total, locked fraction, mean
   radius of locked particles, crust inner/outer radius (10th/90th percentile of r -/+ R_p), porosity, receding-front
   radius (|grad alpha|-weighted), liquid volume, liquid-equivalent radius, t_lock and R_lock (locked fraction reaches
   `lockFraction`, 0.5), skin coverage, number of surface particles. Radii from `centre` (one drop per case).

```
// constant/crustProperties
criterion coverage; coverageLock 0.8; zLock 3; contactTol 0.02; nLockSteps 5;
lockFraction 0.5; centre (0 0 0); diffusionExponent 1.5; writeInterval 10;
```

Companion options (on in `mkcase.py crust=1` cases; `conserveLiquidVolumeFluidFraction` is the default since
2026-12-18, the others default off):

```
// constant/resolvedCouplingProperties: liquid-volume correction counts alpha*alphac*V (default true; false = old alpha*V)
conserveLiquidVolumeFluidFraction true;
// constant/evaporationProperties: drain isolated cells with residualAlphaMin < alpha <= 0.5 (sub-cell droplet)
residualEvaporation true; residualAlphaMin 1e-6;
// constant/suspensionProperties: continuum crust (cells lock at c >= cLock*cMax next to dry or crust cells)
crust true; cLock 0.95; dCrust 3e-6; darcy true; diffusionExponent 1.5;
```

Four-method comparison: `cases/dryingDrop/compare_crust.py out.png <dem> <cg> <mppic> <cont>`.

## Test 2 (50 um drop, 3 um silica, phi0 0.1, liquid rho/50, sigma 0.002, octant, explicit DEM)

Cases: `cases/dryingDrop/mkcase.py <wbI> <case> dem 0.1 50 1 endTime=0.008 sigma=0.002`, then add
`constant/crustProperties`. Analysis/plot: `cases/dryingDrop/analyse_crust.py <ref> <crust> out.png`.
Results: see `results.md` in this folder.
