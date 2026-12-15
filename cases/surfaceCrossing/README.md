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

Open problem: the IB force is 2.5-3x too high after the surface crossing, with every force evaluation tried
(forcing sum, surface integral, stress integral). A moving sphere in single-phase water is fine.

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
