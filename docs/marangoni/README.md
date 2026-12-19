# Marangoni stress: temperature- and concentration-dependent surface tension

Module `src/demModules/interface/surfaceTension/variableSurfaceTension`, used by
`resolvedCoupling` (both `demInterFoam` and `compressibleDemInterFoam`). Switched
on by `constant/surfaceTensionProperties`. Without that file the solvers are
bit-identical to v0.4.0 (checked below).

## What it does

* `sigma(T, c) = sigma0 + sigmaTScale*(g(T) - g(T0)) + dSigmadC*(c - c0)` with
  `g` = linear (`dSigmadT`) or IAPWS water
  (`235.8e-3 tau^1.256 (1 - 0.625 tau)`, `tau = 1 - T/647.096`).
  The concentration term is there so the planned solute module can use it:
  point `soluteField` at its field.
* Normal (capillary) force: still the validated paraboloid curvature,
  potential form `-alpha_f snGrad(sigma K)` and PLIC face fraction. The only change
  is that the local sigma replaces the constant one (`normalForce variable`), or stays
  at sigma0 (`normalForce reference`, for F-scaled cases). The CSF and
  paraboloid-CSF branches and the point-particle capillary force use the local
  sigma too.
* Tangential (Marangoni) force: `f = grad_s(sigma) |grad alpha|` with
  `grad_s = (I - n n) grad`. The default `marangoniForm cell` builds it at cell centres
  and interpolates it to faces. `face` (compact snGrad) left a spurious normal
  force at the sigma kink and did not converge (+23 to +29% return-flow error).
* Surface temperature (`surfaceTemperature liquid`, the default): the liquid temperature
  (alpha >= 0.99) is extended over `nLayers` point-neighbour layers across the
  interface, then smoothed `nSmooth` times. The gas-side normal temperature gradient is about 20
  times steeper and would otherwise leak into `grad_s sigma`. `cell` uses T
  directly, which is exact when T is smooth across the interface.
* `marangoniStart` / `marangoniRamp` keep the stress off at first, then raise it
  linearly. This skips the impulsive start of a drop placed in hot gas.
* All stencils go through `syncPointList` and coupled patch evaluation, so they work
  on processor, cyclic and processorCyclic boundaries.

Dictionary (all keys, defaults): see the header of `variableSurfaceTension.H`.
Minimal example (real water drop):

```
model water; T0 309.5; marangoni true;
```

F-scaled drying drop (test 2, liquid density / F, sigma0 0.002 N/m):
`mkcase.py ... marangoni=1`. It writes `sigmaTScale F` (keeps the Marangoni number and
the Marangoni speed relative to the recession speed), `normalForce reference`,
`liquidDepth 1; nSmooth 8;` and a ramp from 0.15 ms over 0.1 ms.

## Verification

### 1. Bit-identity with the module off

Test 2 octant with crust and particle heat (`crust=1 heat=1`), 4e-5 s: U, T,
alpha, p_rgh and Yv are bit-identical to the v0.4.0 binaries. The compressible stream case is also
bit-identical (2e-5 s).

### 2. Thermocapillary two-layer benchmark (exact Stokes solution)

Two fluid layers between walls, with a cosine temperature on the lower wall and a
linear sigma(T). Exact steady Stokes solution after Pendse & Esmaeeli (2010) (plot `benchmark_two_layers.png`),
`cases/marangoni/layers_exact.py`. Case generator: `mklayers.py`, scoring:
`cmp_layers.py`, plot: `plot_layers.py`. The surface speed is 2.4 mm/s
(Re ~ 0.02).

| case | interface speed error | L2(u) |
|---|---|---|
| N = 16 | -8.8% | 0.060 |
| N = 32 | -2.1% | 0.034 |
| N = 64 | -0.4% | 0.018 |
| N = 32, unequal fluids (fluid 2 with half rho, mu, k) | -5.7% | 0.049 |
| N = 32, compressibleDemInterFoam | -2.1% (U within 1e-7 m/s of incompressible) | 0.034 |
| N = 32, serial vs 3 processes (x slabs: processor + processorCyclic) | max U diff 9.5e-12 m/s (4e-9 relative) | |

Effect of the surface-temperature settings on the interface speed error (N = 16 / 32):

| liquidDepth, nSmooth | N = 16 | N = 32 |
|---|---|---|
| 0, 0 | -10.9% | -4.7% (N64: -2.2%) |
| 0, 8 (default) | -8.8% | -2.1% (N64: -0.4%) |
| 1, 0 | +8.6% | +5.6% |
| 1, 8 | +4.8% | +5.6% (N64: +3.6%) |

`liquidDepth 1` samples the temperature one layer deeper. That bias is fixed in
cells, so it shrinks only slowly with refinement. The default is therefore 0.

### 3. Spurious surface flow in a symmetric drying drop

Octant test 2 drop in still hot air, sigmaTScale 50, with the stress on from 0.15 ms. By symmetry the
mean surface flow should be zero. Mean interface speed at 0.25 ms:

| settings | mean / max interface speed (m/s) | surface T noise (rms) |
|---|---|---|
| Marangoni off | 0.002 / 0.012 | 0.14 K |
| no smoothing | 0.20 | |
| nSmooth 8 (default) | 0.034 / 0.089 | 0.18 K |
| nSmooth 16 | 0.024 / 0.044 | 0.07 K |
| liquidDepth 1 + nSmooth 8 | 0.012 / 0.021 | 0.16 K |

At 5 cells per radius, the liquid cells next to the staircase interface take the
latent-heat sink unevenly. That gives cell-scale surface temperature noise of about 0.5 K
peak to peak. Times sigmaTScale 50, this noise drives spurious Marangoni flow. For
under-resolved drops, use `liquidDepth 1; nSmooth 8;` (the mkcase default).

## Drying drop in a hot stream (test 2, F = 50, held drop)

Quarter domain (symmetry y = 0, z = 0), gas at 423 K and 1 m/s along +x, 116 neutrally
buoyant 3 um particles (`domain=quarterX rhoP=19.96 crust=1`). The drop is held
in place by the holdDrop force (PD+I controller on the liquid centroid).

**Marangoni off** (`dd/st1_off`): the gas shear alone reshapes the shell
(`stream_shell_marangoni_off.png`).
* Surface temperature: the fitted front-to-rear difference swings between -0.24
  and +0.39 K over time. The cell noise is 0.2-0.3 K rms, so even the sign is not resolved
  at 5 cells per radius.
* Surface flow: rearward, about 0.015-0.04 m/s (fitted `u_theta = k sin theta`).
* Particles: by 2.2 ms, 108 of 116 particles are in the rear half. The cloud then
  re-centres while the shell locks (all locked at 2.98 ms, porosity 0.53).
* Final shell: 1.29 times the uniform density around the equator, 0.62 at the front
  cap and 0.79 at the rear cap. The rear cap sits closer to the centre than
  the rest of the shell (0.34 vs 0.45 R0), so the shell is flattened at the rear.
* Caveat: once little liquid is left, the holding acceleration grows to about 3e5 m/s².
  The last ~1 ms (the re-centring) is not reliable.

**Marangoni on** (`st1_on`, `st1_onS`): not achieved. Scaled by 50, the
temperature noise drives surface flows of order 0.1-0.4 m/s, which push the
drop around. The holding controller then oscillates (up to 2e6 m/s², 40 um drift)
within 0.3 ms of the stress switching on. The run with real sigma (0.072, no
F-scaling of sigma) needs dt ~ 6e-8 s (6-9 h on 2 cores) and was stopped.

### Real-drop estimates (50 um water drop at 309.5 K in air at 423 K, 1 m/s)

| quantity | value |
|---|---|
| front-to-rear surface temperature difference | ~0.1 K, front cooler (st1_off early times) |
| Marangoni surface speed, dsigma/dT dT / (6 mu_L) | ~2.7 mm/s, towards the cold front |
| gas-shear surface speed (Hadamard) | ~9 mm/s, towards the rear |
| surface recession speed | ~0.15 mm/s |

So in a real drop, Marangoni flow opposes the shear sweep at about 30% of its strength.
Both are 20-60 times faster than the surface recedes, so both reorganise the particles
before the shell locks. Marangoni alone (no gas flow past the drop) would collect particles at
the cold end. In a stream it mainly weakens the rearward sweep. Surfactants, if present, would
suppress the thermal Marangoni flow.

## Fine drop in a hot stream, real properties (v0.5.x)

Particle-free 50 um water drop, real liquid density and sigma (no F-scaling),
`sigma(T)` of water (IAPWS), 10 cells per radius, quarter domain (`stream3D`),
air at 423 K and 1 m/s, drop held by the holdDrop force, 2 processes each.
Marangoni on vs off from the same wet-bulb start, 1 ms (about 1.7 liquid
viscous times). Analysis: `cases/marangoni/fine_stream.py`; plot
`fine_drop_marangoni_on_off.png`. Surface flow = fitted `u_theta = k sin(theta)`
of the liquid just below the surface, in the drop frame (positive = towards the rear).

| mean over 0.5-1.0 ms | Marangoni off | Marangoni on |
|---|---|---|
| rearward surface flow k | 9.8 mm/s (7.5-14.6) | 5.2 mm/s (3.7-6.3) |
| front minus rear surface temperature | -0.31 K | -0.22 K |

* The shear-only surface flow matches the Hadamard estimate (about 9 mm/s).
* The front is cooler, so the higher surface tension at the front pulls the surface forward,
  against the shear. Marangoni flow cuts the rearward sweep by about half (the estimate
  was about 30%). It also carries warm liquid forward, which cuts the front-to-rear
  difference by about 30%.
* The single-time velocity profiles carry cell-scale parasitic currents of about ±30 mm/s.
  The fitted sin(theta) mode is stable to about ±2 mm/s from one write to the next.

Consequence for the shell: in pure water, Marangoni flow weakens the rearward sweep but does not
reverse it. The sweep (about 5 mm/s) is still about 30 times faster than the surface recedes (about
0.15 mm/s), so particles still collect towards the rear and equator. With surfactants
(no Marangoni flow), the shear-only result applies.

### Particle shell, F = 50, Marangoni on with the net force removed (5 cells per radius)

Run `dd/st3_on`: the same setup as `st1_off`, with `marangoniNetForce remove`. The drop now stays held
(drift of a few um). Plot: `shell_sweep_on_off.png`.
* In both runs the particles end up swept to the rear: 80-95% are in the rear half between 2.0 and 2.4 ms.
* With Marangoni on the cloud sloshes: rear at 1.1-1.5 ms, front at 1.6 ms, then rear again.
  It does not settle into a weaker steady sweep.
* At 2.6 ms, before the shell locked (2.98 ms without Marangoni), the remaining film broke up.
  Evaporation jumped 25 times and the particles were blown downstream. So no final shell exists for this run.
* Not conclusive: at 5 cells per radius the F-scaled particle case cannot separate a sweep
  reduction of the size measured in the fine drop (about half) from this unsteadiness.

### Particle shell at 10 cells per radius, Marangoni on vs off (v0.5.2)

Runs `dd/p10_off` and `dd/p10_on1`: test 2 drop held in the hot stream (quarter domain, 1 m/s,
423 K, F = 50, sigma 0.002 N/m, 116 particles of 3 um per quarter = 464 in the drop, crust module on),
10 cells per radius, 2 cores each, to 4 ms (dry). The on run uses the real dsigma/dT
(`sigmaTScale 1`) with the net Marangoni force removed. Figure `shell_polar_on_off.png`/`.pdf`
(`cases/marangoni/shell_polar.py`), data `shell_polar_on_off.json`.

**Why sigmaTScale 1.** A first on run with `sigmaTScale 50` (dsigma/dT x F, as at 5 cells per radius)
tore a liquid jet off the drop at 1.42 ms. With the F-scaled sigma (0.002 instead of 0.072 N/m),
x50 makes the Marangoni stress relative to the capillary pressure about 4 dT (dT in K) instead
of the real 0.002 dT, 1800 times too strong. With `sigmaTScale 1` the Marangoni and shear surface
flows keep their real ratio, and both are slowed relative to the F-times-faster recession
by the same factor. `mkcase.py marangoni=1` now writes `sigmaTScale 1` (option `sigmaTScale=`).

Shell after drying (polar angle theta from the upstream pole; 30-degree bins, full drop by symmetry):

| | off | on |
|---|---|---|
| lock time | 2.51 ms | 2.58 ms |
| coverage, front cap 0-30 deg (1 = uniform) | 0.26 (8 of 31 expected) | 0.39 (12 of 31) |
| coverage, equator 60-120 deg | 1.10-1.14 | 1.07-1.14 |
| coverage, rear cap 150-180 deg | 0.90 | 0.90 |
| thickness / d, front cap / equator / rear cap | 1.1 / 2.1-2.3 / 2.0 | 1.1 / 2.2-2.4 / 1.9 |
| outer radius / R0, equator / rear cap (rear flattening) | 0.67 / 0.58 | 0.65-0.67 / 0.56 |
| mid-shell packing (peak of radial profile) | 0.56 | 0.55 |
| crust packing (10/90 percentile shell) | 0.41 | 0.42 |

* Both shells have the same shape: a nearly bare upstream pole (one particle layer, a quarter to
  a third of uniform coverage), particles gathered at the equator, and a flattened rear.
  This is the gas-shear sweep. It empties the front cap from about 1.5 ms on in both runs (panel f).
* Every on/off difference is within the sampling noise of single particles (coverage
  error bars are sqrt(n)/n; one particle in the 0-30 degree cap is 0.03 of coverage).
  At 1 ms the two runs were nearly identical.
* Consistent with the fine particle-free drop: Marangoni weakens the rear-ward surface sweep by
  about half but does not reverse it. In the F-scaled particle run both sweeps act 50 times
  more briefly before lock than in a real drop, so the shear-made asymmetry is a lower bound and
  the Marangoni correction to it stays small.
* Conclusion for pure water feeds at these conditions: thermal Marangoni flow does not change
  shell uniformity measurably; the non-uniform shell comes from gas shear. Solutal Marangoni
  (soluteField, after the solute module) is still open.
* One realisation each (same seed). Ensemble runs or the M3 F sweep would put error bars on the
  shape measures themselves.

## Surface-temperature noise (5 cells per radius)

Tried on the still-air octant drop (Marangoni off, so all variants have the same flow;
noise = std of the surface temperature over interface cells at 0.25 ms):

| change | noise |
|---|---|
| none (liquid sampling, no smoothing) | 0.103 K |
| sample on the PLIC interface (local linear fit) | 0.104 K (no gain, dropped) |
| smooth the latent-heat sink into the liquid | halves it, but moves the cooling inward and inverts the near-surface profile (dropped) |
| smooth the latent-heat sink along the surface layer | 0.098 K (dropped) |
| nSmooth 8 + liquidDepth 1 (surface filter) | 0.025 K |
| 10 cells per radius, no smoothing | 0.024 K (grid-pattern part gone) |

Part of the noise has the cubic symmetry of the grid (stair-step anisotropy of heat and vapour
transfer). It is not tied to particle positions. Resolution is the effective remedy.
`marangoniNetForce remove` takes the net Marangoni force out with a uniform force
along the interface band (same construction as `zeroNetCapillaryForce`). F-scaled drops need it:
their Marangoni migration force relative to drag is about F times too strong.

## Limitations and next steps

* The resolved-particle contact-line force and the capillary time step still use
  the reference sigma.
* Interface speed converges at first order or better (-8.8, -2.1, -0.4% at N 16, 32, 64).
* At 5 cells per radius, the surface temperature noise is as large as the physical
  front-to-rear difference. Use 10+ cells per radius for Marangoni runs (done above).
* F-scaling: with `sigmaTScale F` Marangoni keeps its real ratio to recession but is about
  1800 times too strong against capillarity (drop tears) and 50 times too strong against drag.
  Use `sigmaTScale 1`: Marangoni and shear keep their real ratio, both 50 times too weak against
  recession.

## Files

`cases/marangoni/`: `mklayers.py`, `layers_exact.py`, `cmp_layers.py`,
`cmp_fields.py`, `plot_layers.py`, `sym_check.py`, `analyse_stream.py`,
`shell_stream.py`, `fine_stream.py`, `shell_polar.py` (thickness, coverage and packing
against polar angle; paper figure).
