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
