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
- Settling sphere (ten Cate E4, Re 32, v0.6.0 with virtualMassCoeff 1): u_max 0.109/0.117/0.116 m/s at d/h 6/9/12 vs 0.122 measured (see docs/verification/paper1_verification.md).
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

## Parallel and periodic boundaries (audit, 16 Dec 2026)

Rule: every operation that reads a neighbour (face, point or cell stencil) must give the same answer on an internal
face, a processor face, a cyclic face and a processorCyclic face. Tools used:

| Need | Tool |
|---|---|
| Face-neighbour cell value on a coupled face | `patchNeighbourField()`; cell flags via `syncTools::swapBoundaryCellList` |
| Point-neighbour stencil (curvature fit, smoothing, K copy) | `zoneDistribute` + periodic shift of the neighbour centres (`periodicImages::minImage`) |
| Point sums | `syncTools::syncPointList(..., plusEqOp)` |
| Samples owned by another processor (IB probes, surface-force samples) | gather, interpolate on the owner, reduce |
| Wall geometry near a processor face | wall faces of all processors in one octree |

Eulerian operations made boundary-safe in this audit: slip-cell growth, alpha extrapolation into particles (Fujita and
default sweeps), liquid-volume correction gradients, direct-forcing reconstruction probes, probe surface force,
phiIB reference cell, paraboloid curvature (wall mirror, periodic images, in-particle K copy, coupled Kf), interface
normal correction, capillary-potential smoothing and extension layers, advective and hybrid face fractions, solid
face transport, unresolved interface search.

OpenFOAM v2606 issues found and worked around:
- `plicRDF` / `reconstructedDistanceFunction` shift only neighbours across `cyclicPolyPatch`, not across
  `processorCyclic` (a periodic plane split between processors). Our copy `plicRDFperiodic` uses the minimum image
  instead; the solver stops if `plicRDF` is used with processorCyclic patches.
- `decomposePar` writes owner-side cell values into processorCyclic patch values (neighbour values on processor
  patches). The solver used them until the first evaluation, giving a 6% error in grad p_rgh next to the plane on the
  first step. `refreshCoupledPatches.H` evaluates the coupled patches of every volume field after start-up.

Restart (fixed in v0.6.0): the coupling state (momentum integrals, reference liquid volume, previous forces, the
particle volume fraction and its old time, virtual-mass history, and fIB with forcingMemory) is written to
`<time>/uniform/resolvedCouplingState` (switch `writeRestartState`, default true) and read back at start-up. A resolved
restart now continues to 2e-9 m/s (was 1e-4 m/s). The remaining unresolved restart difference (2e-4 m/s) also appears
in a VOF-only run, so it comes from stock isoAdvector, not from the coupling.

Light particles: explicit direct-forcing coupling is unstable below a density ratio of about 1.2 (Uhlmann 2005).
`virtualMassCoeff Cv` (default 0 = off) adds the stabilisation of Schwarz, Kempe & Froehlich (2015, JCP 281): a virtual
mass Cv*rho_f*V_p on both sides of the particle equation, the right side using the previous-step acceleration. Cv 1
makes ten Cate E4 (rho_p/rho_f 1.17) stable; without it the run blows up near t = 0.12 s.
