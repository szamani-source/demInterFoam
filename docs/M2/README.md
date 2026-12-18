# M2: particle temperature and liquid-phase forces

Milestone M2 of the spray-drying roadmap. Everything is in the shared library `src/demModules` and is switched on by
dictionary; with all new options absent or off, results are **bit-identical to v0.3.0** (test 2 drying drop,
40 us: U, T, alpha, p_rgh and particle positions identical, logs identical).

## What was added

| Capability | Switch | Where |
|---|---|---|
| Particle temperature, two-way heat exchange (point and resolved particles, both solvers) | `constant/particleHeatProperties` | `particles/particleHeat`, `resolvedCoupling/particleHeatCoupling.C`, solver `TEqn.H` |
| Unsteady conduction (heat analogue of the Basset force) for point particles | `history true` (default when the module is on) | same |
| Sub-grid lubrication (normal + tangential squeeze film) | `sphereContactCoeffs { liquidForces { lubrication true; ... } }` | `sphereContact/SphereContact.H` |
| van der Waals adhesion (liquid / gas Hamaker constants) | `liquidForces { vanDerWaals true; ... }` | same |
| Electric double layer (DLVO, constant potential, Derjaguin) | `liquidForces { doubleLayer true; ... }` | same |
| Pendular liquid bridges (Rabinovich 2005, rupture Lian 1993) | `liquidForces { liquidBridge true; ... }` | same |
| Brownian force (fluctuation-dissipation with the local drag) | `resolvedCouplingProperties: brownianMotion true` | `resolvedCoupling.C` |
| Drag and fluid forces integrated inside the DEM sub-steps | `resolvedCouplingProperties: contactDrag true` | `sphereContact/contactDrag.H` |

All parameters and formulas are documented in the headers (`particleHeat.H`, `SphereContact.H`, `contactDrag.H`).
Generator for every test below: `cases/particleM2/mkcase.py <type> <dir> key=value ...`.

### Particle temperature

- Point particles: lumped heat balance `m cp dTp/dt = Q`, with `Q = hA (Tf - Tp)` (Ranz-Marshall or Nu = 2) plus,
  by default, the history integral of the exact conduction solution around a sphere
  (`q = 4 pi k R (1 + R sqrt(s/alpha)) dT` in Laplace space). Both sides are integrated implicitly in one step and the
  exchange is exactly energy conserving. Stencil (`stencil auto`, default): a particle smaller than its cell sees and
  heats only its own cell; larger particles use the drag kernel weights (processor and cyclic safe). The kernel
  (width max(3h, 3d)) must not be used for sub-cell particles: at a drop surface it averages hot gas and liquid over
  three cells and carries gas heat into the liquid, which made test 2 dry 30% too fast (see below).
- Resolved particles: the solid is a third phase of the energy equation (lambda-weighted rho cp, harmonic
  conductivity, solid heat-capacity flux). The particle temperature is the lambda-weighted mean over its cells.
- State in `<time>/uniform/particleTemperature` (restart and decomposePar keep it). Log `postProcessing/particleHeat/Tp.dat`.
- Limitation: compressibleDemInterFoam still stops with heat + **point** particles (its energy equation has no
  fluid-fraction form yet). Resolved particles work in both solvers.

### Why contactDrag

Point particles normally get the whole step's drag in one implicit kick before the DEM sub-steps. Contact and surface
forces then act on an undamped particle inside the step: a 3 um silica particle in water (response time ~1 us) moves
ballistically under van der Waals or capillary forces instead of at its drag-limited speed. With `contactDrag true`
the drag (towards the drag-limited velocity `u + F_other/beta`) is applied in every sub-step together with the
contact forces. The sub-step is limited so that `beta dt_s/m <= 0.1` and, with lubrication, `c dt_s/m* <= 0.1`
(velocity-dependent forces use the sub-step's starting velocity; larger values make drag-limited speeds too fast by
`1 + c dt/m`).

## Verification

| Test | Result |
|---|---|
| Point particle heating, 20 um silica in water, d/h 2 (`hp20qs`, quasi-steady Nu = 2) | matches the lumped exponential to 0.1% of dT (backward Euler); energy drift 0 (12 digits) |
| Same against exact 1D conduction (sphere + fluid shell, `ref1d_sphere.py`) | quasi-steady law **41%** off at t ~ tau (fluid boundary-layer heat capacity) |
| With the history term (`hp20`, `hp40`) | **10% / 3%** of dT from exact conduction; energy drift 0 |
| Resolved sphere 40 um, d/h 8 (`hr40`) | within **9%** of exact 1D conduction; compressible solver gives the same Tp to all printed digits |
| vdW pair, 3 um, 20 nm gap, lubrication on (`pair_vdw`) | contact at 1.88 ms vs 1.98 ms overdamped reference (5%) |
| DLVO pair (Debye 10 nm, 50 mV) (`pair_dlvo`) | repelled; follows the overdamped reference until the force cut-off (6 Debye lengths) |
| Wall lubrication, 20 um settling onto a wall (`lw_a`, `lw_b`) | identical for dt 2e-5 and 4e-6 s; within ~15% of the model (Stokes + lubrication); plot also shows Brenner's exact result |
| Brownian, 300 x 1 um neutrally buoyant (`br`) | D = 1.03 x Stokes-Einstein (1.01 on a second run); per-direction scatter matches 300-particle statistics |

Plots: `particle_heating.png`, `pair_vdw_dlvo.png`, `lubrication_wall.png`, `brownian_msd.png`.

Bugs found while testing (fixed before any result above): inside the cloud evolution `time().deltaTValue()` already
is the collision sub-step (lubrication had used dt/nSub, which made it oscillate); the first contactDrag version
relaxed towards the post-kick velocity, which made settling onto a wall depend on the fluid time step.

## Serial vs parallel

100 x 3 um silica particles in a 60 um water box, periodic in x, 3 processors (processor, processorCyclic and wall
patches all crossed), every M2 option on (heat with history, contactDrag, lubrication, vdW, DLVO, bridges, Brownian).
Injected serially, decomposed at 10 us, run to 0.3 ms (`cases/particleM2/mkcase.py mix`, `compare_SP.py`):
100/100 particles matched, max position difference 0.9 nm, max velocity difference 2e-7 m/s (mean speed 3e-4),
max particle temperature difference 3e-5 K. The Brownian random numbers are keyed by particle origin and time step,
so they do not depend on the decomposition.

Performance note: the parallel run needed ~40x the serial wall time (1819 DEM sub-steps per fluid step for
lubrication at 1% gap, each with a global ghost exchange). Fine for verification; M3 production runs need either a
larger `lubricationMinGap` or a neighbour-only ghost exchange.

## Test 2 (drying drop with crust)

58 x 3 um silica in a 50 um water drop, air 423 K, octant, crust module on (as in v0.3.0, `mkcase.py crust=1`), to 4 ms.
`m2=1` switches every M2 option on (silica cp 730, k 1.4; Hamaker 0.8e-20 in water, 6.5e-20 in air; Debye 10 nm,
50 mV; bridges 30 deg, 1% volume; Brownian at 309.5 K).

| Run | lock time (ms) | crust outer / inner radius (R0) | crust porosity | packing | dry (ms) |
|---|---|---|---|---|---|
| v0.3.0 settings | 2.65 | 0.685 / 0.426 | 0.580 | 0.42 | 3.69 |
| M2, all options | 2.72 | 0.674 / 0.415 | 0.563 | 0.44 | 3.56 |
| M2 without vdW, DLVO, bridges | 2.68 | 0.681 / 0.418 | 0.578 | 0.42 | 3.53 |

![test 2](test2_crust_m2.png)

- Packing rises only from 0.42 to 0.44 with all M2 physics; the literature value for a dried colloidal shell is
  ~0.58. The particle forces are not what keeps the shell loose here. The likely reasons are
  the shell thickness (two particle layers: boundary porosity dominates and a bulk value is not comparable), the
  coverage-based lock (particles freeze at first contact network, before capillary compaction), and 58 particles at
  5 cells per drop radius. These go to M3 (more particles, finer mesh, lock criterion check).
- Drying is 4% faster with particle heat (likely the particles carrying heat into the shell as it forms; not checked); lock time moves by
  under 0.1 ms.
- First pass (before the stencil fix) dried 30% too fast: the heat exchange used the drag kernel (3 cells wide), so
  particles at the surface averaged hot gas and liquid and moved gas heat into the liquid (mDot +9% from the second
  step). With `stencil auto` (own cell for sub-cell particles) the liquid radius with heat on matches v0.3.0 within
  0.03% to 0.53 ms.
