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
| Wall lubrication, 20 um settling onto a wall (`lw_a`, `lw_b`) | identical for dt 2e-5 and 4e-6 s; v0.5.1 was 15-19% slower than the model (Stokes + lubrication): added-mass inconsistency in the sub-steps, fixed in v0.6.0 (within 2% for gaps 0.05-0.45 R, see below) |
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

Performance note (v0.4.0, superseded): the parallel run needed ~40x the serial wall time (1819 DEM sub-steps per fluid step for
lubrication at 1% gap, each with a global ghost exchange). Fine for verification; M3 production runs need either a
larger `lubricationMinGap` or a neighbour-only ghost exchange.

## Verification gaps closed (v0.6.0)

### Wall lubrication: the 15% gap was an added-mass inconsistency

With `contactDrag` and the implicit added mass, the drag in the DEM sub-steps acts with the rate
`beta/(m + m_a)` (the coupling stores `beta m/(m + m_a)`), but the contact and liquid-phase forces of the same
sub-steps accelerated the bare mass `m`. In the overdamped balance a sub-step force was therefore opposed by a drag
`(m + m_a)/m` too weak, and a particle settling onto a wall under lubrication moved `m/(m + m_a)` times too slowly:
`1/(1 + rho_f/(2 rho_p))` = 0.815 for silica in water, i.e. the 15-19% seen in `lw_a`/`lw_b`. Far from the wall
(gravity only, which goes into the drag-limited velocity) the two agree, which is why free settling was right.

Fix: the sub-step contact and liquid forces of a contactDrag parcel are scaled by `m/(m + m_a)`, so every force
sees the same inertia and the drag-limited velocity `U = Ut + F_contact/beta` no longer depends on `m_a`
(`resolvedCouplingProperties: contactDragAddedMass true`, default; `false` gives v0.5.1). The particle torque is
not scaled (no rotational added mass for a sphere).

| `lubWall`, 20 um silica in water, d/h 2, g 9.81 | v/v_model, 0.05 < h/R < 0.45 | 0.01 < h/R < 0.05 |
|---|---|---|
| v0.5.1 | 0.84-0.94 | 0.84-0.85 (run stopped at h/R 0.024) |
| v0.6.0 | 0.98-1.02 | 1.02-1.07 |

The remaining +2-7% below h/R 0.05 is the explicit-velocity effect of the sub-steps (`dampingCourant` 0.1 at the
smallest gap, documented in `SphereContact.H`). Plot: `lubrication_wall.png` (with Brenner's exact result for context:
the point-particle model, like every unresolved CFD-DEM code, carries the wall effect only through the lubrication
term below `lubricationCutoff`).

### Liquid bridge: force against the exact Young-Laplace bridge

`cases/particleM2/bridge_yl.py` solves the axisymmetric Young-Laplace equation for a pendular bridge between two
equal spheres at fixed volume and contact angle (integrated from the contact line to the neck, curvature and
filling angle by root finding; force at the neck). `analyse_bridge.py` compares it with the solver.

* Implementation: two 20 um spheres in a wet gas (alpha 0.01, sub-cell capillary force off) attracted from a gap of
  3.9 um. The solver's pair force equals the closed form it implements to 7e-12, the gap history follows an ODE with
  that force to 0.4% (contact at 9.1 us vs 9-10 us), and a pair released just beyond the Lian rupture gap
  (4.5 um > 4.38 um) feels no force.
* The closed form (Rabinovich et al. 2005 without its filling-angle term, the default) is a small-volume limit.
  Against the exact bridge it overestimates the force at contact by 10-85% and underestimates it by up to 43% near
  rupture:

| contact angle | bridge volume (of a particle) | exact F/(2 pi R sigma) at contact | rabinovich | toroidal | Lian rupture / exact |
|---|---|---|---|---|---|
| 10 | 0.1% | 0.890 | +10.5% | -2.0% | 1.02 |
| 10 | 1% | 0.814 | +20.9% | -2.9% | 1.00 |
| 10 | 5% | 0.722 | +36.4% | -3.3% | 0.96 |
| 30 | 0.1% | 0.765 | +13.0% | -1.5% | 1.01 |
| 30 | 1% | 0.683 | +26.6% | -2.1% | 0.98 |
| 30 | 5% | 0.586 | +47.6% | -2.0% | 0.93 |
| 50 | 0.1% | 0.534 | +20.0% | -0.9% | 0.96 |
| 50 | 1% | 0.448 | +43.3% | -1.0% | 0.92 |
| 50 | 5% | 0.348 | +84.9% | -0.3% | 0.88 |

* New option `liquidForces { bridgeModel toroidal; }`: circular-arc meridian at fixed volume (filling angle by
  bisection on the closed-form arc volume, gorge force). Within 3.3% at contact and 7% up to 0.8 of the rupture gap,
  for every case above; the solver reproduces the Python version to 3e-12. Default stays `rabinovich` (results of
  v0.5.1 unchanged); `toroidal` is recommended for new runs.
* Rupture gap `(1 + theta/2) V^(1/3)` (Lian et al. 1993): within 0-12% of the exact last stable bridge.

Plot: `liquid_bridge.png`.

### Parallel liquid-phase forces: neighbour-only ghost exchange

The referred (ghost) parcels for processor and cyclic contacts were gathered from all processors every DEM
sub-step (`allGatherList`). Now each processor sends a near-boundary parcel only to the processors whose mesh
(bounding box grown by the interaction reach) it, or one of its periodic or mirror images, can reach, by
point-to-point messages between neighbouring processors (`PstreamBuffers::finishedNeighbourSends`; neighbour lists
from the global mesh boxes, the same on every processor). The ghosts that are dropped cannot touch any parcel of
the receiver and the others arrive in the same order, so the forces are **bit-identical** to the global gather.
Also, `collide()` reuses the step's global largest diameter from `nSubCycles()` (two global reductions fewer per
sub-step).

| `mix` case (100 x 3 um silica, all M2 options, periodic x, 910 sub-steps per step), 0.1 ms | wall time |
|---|---|
| serial | 36.5 s |
| 2 processors, v0.5.1 (global gather) | 27.6 s |
| 2 processors, v0.6.0 (neighbour exchange) | 24.4 s; particle output md5-identical to v0.5.1 |
| serial vs 2 processors (v0.6.0, all fixes on, injected serially) | max 5e-12 m, 1.6e-7 m/s, 1.4e-7 K |

The "~40x slower in parallel" of v0.4.0 does not reproduce: on free cores the 2-processor run is 1.9x faster than
serial. The v0.4.0 measurement shared cores with other jobs (oversubscribed MPI, see the gotcha in the project notes).
The neighbour exchange matters for many processors (the global gather grows with the processor count); it was
checked here on 2 (4 cores in the cloud machine).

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
