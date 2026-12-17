# Floating sphere (g = 0), contact-angle check — 2026-12-13

Sphere d = 5 mm, flat interface, sigma = 0.07, nu_l = 5e-5. Equilibrium: z_c - z_i = -R cos(theta).
Targets: 60° -> -1.25 mm, 90° -> 0, 120° -> +1.25 mm. Box 12 mm (20 mm for the first set).

| Variant | d/h | 60° | 90° | 120° |
|---|---|---|---|---|
| MULES + directional extrapolation (old) | 10 | -0.33 | 0 | +0.39 |
| isoAdvector + directional | 10 | -0.31 | | |
| isoAdvector + Fujita model B | 10 | -0.35 | | +0.35 |
| isoAdvector + directional | 20 | -0.26 | | |
| isoAdvector + Fujita model B | 20 | -0.34 | | +0.31 |
| MULES + directional | 20 | -0.26 | | |
| + wetting normal on particle-surface faces (surfaceFacesOnly) | 10 | -1.23 plateau, drifts to -1.4 | 0.00 | +1.33 (±0.1) |
| same | 20 | -1.00 (converged) | | +1.02 at t=0.29, still rising |
| surface faces + CSF removed inside solid | 10 | +0.35 (wrong sign) | | +0.78 |

Settings for the surface-face runs (constant/resolvedCouplingProperties):
correctNormal true; surfaceFacesOnly true; zeroCSFInSolid false; contactLineForce false;
extrapolation fujita; nPseudo 30. fvSolution alpha.water: isoAdvector yes; reconstructionScheme plicRDF.

Findings: isoAdvector and model B alone do not change the result, at either resolution (the fluid
interface stays flat; the kink lives only inside the solid). Enforcing the angle on the solid/fluid
faces fixes most of it, but the error grows from ~0-6% (d/h 10) to ~20% (d/h 20): not mesh-consistent yet.
Next: height-function curvature / filtered CSF near the contact line (Tavares & Popinet 2024).

## Paraboloid curvature (2026-12-13, afternoon)
Static drop (R = 2.5 mm, exact dp = 56 Pa): CSF 47 / 48 Pa at d/h 10 / 20; paraboloid 58 / 56.6 Pa.
Peak parasitic velocity: CSF 0.21 / 0.081 m/s; paraboloid 0.004 / 0.032 m/s.
Floating sphere (interface shifted to z = 10.1 mm so it is not on cell faces; positions relative to it):
| Variant | d/h | 60° | 90° | 120° |
|---|---|---|---|---|
| paraboloid, solid facets in fit | 10 | -0.34 | | +0.49 |
| + contact-angle ghost points, curvature extended into solid | 10 | +0.15 (wrong sign) | ~0 | -0.39 (wrong sign) |
| + ghost points, no CSF in solid, explicit contact-line force | 10 | ~-0.1 (no motion) | ~0 | ~+0.05 |
With ghost points the meniscus climbs a 60° sphere correctly (wetting now reaches the fluid interface),
but the force transferred through the IB sum cancels the contact-line force (Fibm ≈ -Fcl).
Next: diagnose the force path on a fixed sphere (force vs immersion depth), surface-integrated force.

## Contact-line force fixed (2026-12-13, evening)
Setup: curvature paraboloid; contactGhost true; contactLineForce true (no CSF inside the solid);
contact-line direction at the prescribed angle, position corrected for the sampling offset; isoAdvector plicRDF.
Fixed sphere, 60°, total vertical force zero crossing: -1.22 mm (d/h 10), -1.28 mm (d/h 20); theory -1.25.
Free sphere, d/h 10: 60° -1.18 (settled), 90° -0.02, 120° +1.29 mm.
Free sphere, d/h 20: 60° damped oscillation (period ~0.1 s) about -1.04 mm at t = 0.18 s;
120° +1.33 at t = 0.12 s, still moving. Static balance is mesh-consistent; the moving case at d/h 20
lags (likely numerical contact-line pinning on the moving staircase surface; Navier slip is the next step).

## Volume conservation and the old-time bug (2026-12-14)

The advection (isoAdvector and MULES) updates alpha from `alpha1.oldTime()`, which OpenFOAM stores at
`++runTime`, before `extrapolateAlpha` runs. The new field was therefore built from the un-extrapolated old
field plus fluxes reconstructed from the extrapolated one, so the contact-angle extrapolation was thrown away
in the update and liquid was created next to the particles (+1.1 % over 0.3 s at 120°). Fix: copy the
extrapolated alpha into `oldTime()` (`syncOldTime`, default on). An optional global interface shift
(`conserveLiquidVolume`, default on; delta alpha = c |grad alpha| in fluid interface cells) then holds the liquid
volume outside the solid at its reference minus boundary outflow.

Free sphere, d/h = 10, t = 0.3 s, centre height relative to the far-field level, released from above / below:

| Config | 60° (target -1.25) | 120° (target +1.25) | Liquid volume drift |
|---|---|---|---|
| potential, before fix | -1.37 / -1.24 | +1.47 / +1.11 | +1.1 % (120°) |
| potential, correction without old-time sync | | +2.97 / +2.13 | broken |
| potential, sync only | | +1.13 / +1.09 | +0.6 % |
| potential, sync + correction | -1.14 / -1.22 | +1.17 / +1.08 | < 0.002 % |
| CSF + contact-line force, sync + correction | | +1.03 / +1.04 | < 0.002 % |

The above/below gap (numerical pinning) falls from 0.36 mm to 0.02-0.09 mm. Remaining error is a 7-17 %
under-prediction of the displacement at d/h = 10.
