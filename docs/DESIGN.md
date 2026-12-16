# DEM-VOF solver design (v0.1, 13 Dec 2026; implementation status at the end)

Working name: **demInterFoam**. Base: ESI OpenFOAM v2606, pinned. The DEM lives inside OpenFOAM's Lagrangian
library. This is the plan for the recommended option, "resolved first, unresolved later". It changes if Sia picks another option.

## Requirements (from Sia)
- Fully (two-way) coupled: the fluid moves the particles and the particles move the fluid, in both air and water.
- Interface interactions: the particle deforms the free surface (splash, cavity, pinch-off), wetting with a
  contact angle, capillary forces on particles at or near the interface, and particle-particle and particle-wall contact.
- First target: a 5 mm sphere entering water from air at 0.5 to 8 m/s (the baseline case in ../water-entry/).

## Architecture
| Layer | Choice | Reuses from v2606 |
|---|---|---|
| Two-phase flow | VOF (interFoam algorithm), isoAdvector or MULES, CSF surface tension | interFoam, isoAdvector, interfaceProperties |
| Particle representation | Fictitious domain / direct-forcing immersed boundary (Hager-type, as in cfdemSolverIB) | – (new) |
| DEM | Spring-slider-dashpot contact, velocity-Verlet translation and rotation | CollidingCloud / CollidingParcel, PairCollision, pairSpringSliderDashpot, wallSpringSliderDashpot |
| Coupling glue | A ParticleForce model that hands each parcel its resolved hydrodynamic + capillary force and torque | ParticleForce runtime selection |
| Wetting | Contact angle at the immersed surface: alpha extrapolated into the particle so the interface normal meets the surface at theta (Xia & Kamlah 2023, after Fujita) | – (new) |

## Time step (one PIMPLE step)
1. DEM sub-steps (CollidingCloud::evolve). Fluid force and torque are held constant; contacts are resolved at dt_DEM << dt_CFD.
2. Rebuild the solid fraction lambda (0 to 1) per cell for each particle. Sub-cell sampling is used in cut cells. Store the cell lists per particle.
3. Alpha transport (isoAdvector/MULES), then the contact-angle step: overwrite alpha in lambda > 0.5 cells by
   extrapolation along the particle normal, so the virtual interface inside the solid has angle theta.
4. Momentum predictor + pressure (PISO/PIMPLE) on the whole domain (fictitious fluid inside the particles).
5. Direct forcing: U <- (1-lambda) U + lambda (U_p + omega x r) in lambda cells. Then a projection
   (Poisson for a potential phi_c, U -= grad phi_c) restores div U = 0, as in cfdemSolverIB.
6. Particle force: F = -sum_cells lambda rho (U_p + omega x r - U*) V/dt + rho_f V_p dU_p/dt (momentum exchange),
   T = sum r x (...). Surface tension enters automatically through the CSF term in step 4. Capillary force is
   filtered over a few cells to suppress spurious currents (Xia & Kamlah).
7. Pass F and T to the parcels through the ResolvedForce ParticleForce model, then the next DEM sub-cycle.

## Mesh and cost
- Resolution: d/dx >= 16 near the particle (dx ~ 0.3 mm for d = 5 mm). For a single on-axis sphere, use a quarter domain with symmetry planes.
  Static refinement in a column around the path and a band around the free surface. Dynamic refinement comes later:
  the Lagrangian interaction lists must be rebuilt after each topology change.
- Rough size: 1 to 2 M cells for a quarter-domain water-entry case. The current cloud machine is 4 cores / 15 GB, so a run takes
  hours. A bigger machine, or Sia's laptop if it has more cores, will help for the grid study.

## Verification ladder (each step is a regression test)
1. Settling sphere in quiescent water: terminal velocity vs Clift–Gauvin and the experiment of ten Cate et al. (2002).
2. Static floating sphere: equilibrium immersion depth vs analytic capillary + buoyancy balance for theta = 30°, 60°, 90°, 120°.
3. Two floating spheres: capillary attraction ("Cheerios effect") force vs Vella & Mahadevan (2005).
4. Water entry 0.5 to 8 m/s (our case): no cavity below ~7 m/s for hydrophilic, cavity above (Duez 2007);
   hydrophobic theta = 120° cavity regimes, pinch-off depth and time (Aristoff & Bush 2009); deceleration vs the ODE-B model.
5. Contact: sphere bouncing on a wall in water, restitution vs Stokes number (Gondret 2002 / Joseph 2001).

## Later: unresolved mode
The same DEM and interface code, with a point-particle coupling. A kernel-smoothed void fraction and source term fix the self-induced-velocity
error found in the baseline. Interface force models: capillary, added-mass impulse, and drag switching by immersion.

## References
- Xia & Kamlah (2023), cfdemSolverVoFIB, https://publikationen.bibliothek.kit.edu/1000167303/152526136
- Washino et al. (2023) Chem. Eng. Sci. 118335, resolved CFD-DEM for three-phase flow with non-spherical particles
- Hager (2014) PhD, cfdemSolverIB (fictitious domain in CFDEMcoupling)
- Duez et al. (2007) Nat. Phys.; Aristoff & Bush (2009) JFM 619

## Status after the first implementation (13 Dec 2026)
- `code/demInterFoam` compiles against v2606 and runs (serial tested). Coupling class: `resolvedCoupling`. DEM contact: `sphereContact`, a
  collision model with no cell-based lists. OpenFOAM's PairCollision interaction lists did not finish building in 10 min on a 346k-cell mesh with a 15 mm particle.
- Settling sphere (ten Cate E4, Re 32): 0.121–0.122 m/s at d/h = 6 and 9 (mesh-independent), versus u∞ = 0.128 m/s in unbounded fluid.
  The box walls (d/D = 0.15) should account for most of the difference.
- Floating sphere at g = 0: displacement has the right sign for theta = 60/90/120 deg (−0.33 / 0 / +0.40 mm), but theory is −R cos(theta) = ∓1.25 mm.
  At d/h = 10 the capillary effect is only ~30% of what it should be, so the contact-angle model is too weak or under-resolved. A d/h = 20 check was started.
- Water entry at 2 m/s, theta = 20 deg: the free surface deforms and an air cavity forms. Duez (2007) says a hydrophilic sphere should
  NOT form a cavity below ~7 m/s. This is consistent with the weak contact-angle imposition, which makes the sphere act more hydrophobic.
- Known issues: a velocity chatter of about ±0.015 m/s at rest on a wall (explicit IBM–contact feedback); contacts across processors not detected (fixed Dec 2026: referred particles in sphereContact); particles were not periodic across cyclic
  patches (fixed Dec 2026: `periodic/periodicImages.H`, minimum-image distances in the IB, kernel and interface search, periodic ghost
  images in sphereContact; tests in `cases/parallelBoundaryTests`);
  alpha overwriting inside particles is not exactly mass-conserving.
- Next: (1) stronger and consistent contact-angle model (interface normal correction in the curvature next to the surface, plus
  extrapolation), checked at d/h = 20; (2) damp the IBM–contact chatter (implicit added-mass treatment); (3) water entry at 2 and 8 m/s
  for theta = 20 and 120 deg against Duez and Aristoff & Bush; (4) parallel runs.
