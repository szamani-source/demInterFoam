# Sphere crossing the water surface at constant speed (IB vs body-fitted)

5 mm sphere, 0.3 m/s downward, bottom 1 mm above a flat water surface at t = 0, contact angle 20 deg.

- Body-fitted: `makeBodyFittedPrescribed.py <case> 20` (axisymmetric wedge, interFoam + sixDoF with mass x1e5 and a
  long linear spring that cancels its weight, so the speed stays at 0.3 m/s; forces function object on the sphere,
  multiply by 72).
- IB: the resolved fall case with `fixedParticles true; prescribedVelocity (0 0 -0.3);`.

Result (Dec 2026, d/h 10): total vertical force on the sphere once submerged

| t (s) | body-fitted | IB forcing sum | IB stress integral (forceMethod stress) |
|---|---|---|---|
| 0.010 | 0.80e-3 N | 2.7e-3 | 1.0e-3 |
| 0.020 | 1.11e-3 | 3.3e-3 | 2.3e-3 |
| 0.025 | 1.05e-3 | 3.5e-3 | 2.7e-3 |

(Superseded, see "Resolution" below: these IB runs used water viscosity 5e-5 m2/s by mistake.)

Diagnostics added Dec 15 (crossing at 0.3 m/s, total force once submerged, body-fitted ~1.05e-3 N):

| Variant | Force at 0.025 s |
|---|---|
| default | 3.5-4.0e-3 |
| contactLineSlip (3 layers) | 3.6e-3 |
| contact angle 90 | 3.9e-3 |
| solidFaceTransport | 4.1e-3 |
| interiorAlpha 1 (test) | 3.3e-3 |
| d/h 20 | 3.9e-3 |
| syncRhoOld (now default) | 3.7e-3 (early entry 1.3e-3 vs 2.8e-3) |

Slow crossing (0.03 m/s, sigma 0): force = submerged buoyancy + ~1.3e-4 N, so the static part is right and the
error is dynamic (~rho U^2 A). Body-fitted without surface tension (bfP_s0) also leaves the sphere top dry but
has the normal force, so the dry top is not the cause. IB shows a surface depression around the sphere where
the body-fitted run has a raised crown.

## Resolution (Dec 15)

1. **Setup error.** The IB crossing and fall cases had been cloned from the floating-sphere tests and used water
   `nu 5e-05` (50x real water, Re 30 instead of 1500). The body-fitted references use `nu 1.004e-06`. Every IB vs
   body-fitted gap in the tables above is confounded by this. Check `constant/transportProperties` when cloning.
2. **Force error for moving spheres.** The forcing sum (-sum fIB V + interior weight + interior momentum) over-counts
   for a body that moves through the grid: 1.8x the body-fitted drag for a sphere moving at 0.3 m/s in plain water
   (time average, real water, d/h 10). New `forceMethod probe` (Balaras 2004 / Yang & Balaras 2006 style): pressure
   and wall shear sampled on Fibonacci points 1.5 and 2.5 cells out along the normal, pressure carried
   hydrostatically to the surface and extrapolated linearly, shear from a quadratic no-slip profile
   (`probeExtrapolate true`, default). It uses only physical fluid, so the fictitious interior and the forcing band
   do not enter.
3. **Default `forceMethod auto`**: forcing sum below particle Re 10, probe above Re 100, log-linear blend between
   (`forceBlendRe (10 100)`). Re uses the probe-averaged fluid velocity.

Results with real water (d/h 10, 40x40 mm box):

| Test | body-fitted | probe (extrapolated) | forcing sum |
|---|---|---|---|
| Sphere moving at 0.3 m/s in water, mean drag 5-25 ms | 3.99e-4 N | 3.92e-4 (0.98x) | 7.2e-4 (1.8x) |
| Crossing at 0.3 m/s, force at 10 / 20 / 24 ms (without line force) | 0.81 / 1.11 / 1.03e-3 | 0.74 / 1.10 / 1.29e-3 | ~2e-3 |
| Fixed sphere, Re 0.07, d/h 5 (wall-corrected Stokes) | 9.1e-4 | 0.78x | 1.02x |
| Fixed sphere, Re 1000, d/h 10 | 1.9e-4 | 0.74x | 1.5x |

The body-fitted forces function object and sixDoF do not include the contact-line (line tension) force, which
is up to ~1e-3 N for this sphere during entry (FclZ column); compare IB force minus FclZ.

Options kept for diagnosis (off by default): `inertiaForce residual` (interior inertia from the solved momentum
equation; small), `debugIB` prints `IBinertia` and `IBterms` (body-cell sums of the momentum-equation terms).
