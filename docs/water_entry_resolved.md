# Resolved water entry, 5 mm glass sphere (demInterFoam, 14 Dec 2026)

Setup: 30 x 30 x 80 mm tank, water to 60 mm, open top. Sphere d = 5 mm, rho_p = 2500, released at z = 65.5 mm.
0.5 mm cells (10 per diameter, 576k cells), 2 processes. Contact angle 20 deg (hydrophilic), isoAdvector + plicRDF,
paraboloid curvature, contact-angle ghost points, CSF + contact-line force, liquid-volume conservation on.
Reference "ODE-B": Clift-Gauvin drag, buoyancy and added mass growing with the immersed cap, d(m_a)/dt entry impulse.

## Sphere velocity [m/s] versus depth of the centre below the undisturbed surface

| depth [mm] | 2 m/s resolved | 2 m/s ODE-B | 8 m/s resolved | 8 m/s ODE-B |
|---|---|---|---|---|
| -2.5 (touch) | 2.01 | 2.01 | 7.93 | 8.00 |
| 0 | 1.68 | 1.82 | 6.61 | 7.21 |
| 2.5 (immersed) | 1.52 | 1.61 | 5.92 | 6.32 |
| 5 | 1.40 | 1.54 | 5.37 | 5.96 |
| 10 | 1.17 | 1.41 | 4.42 | 5.30 |
| 20 | 0.81 | 1.19 | 2.67 | 4.21 |

Liquid volume drift over the run: 1e-4 %.

## Findings

1. **Cavity at 2 m/s (not expected).** Snapshots `entry_2ms.png` show an air cavity behind the sphere. Experiments
   (Duez et al. 2007) find no cavity for hydrophilic spheres below about 7 m/s; the threshold is set by contact-line
   dynamics, which a static 20 deg angle at 10 cells per diameter does not capture. At 8 m/s the deep cavity
   (`entry_8ms.png`) is the expected regime. A dynamic contact-angle model (Cox-Voinov) and finer cells at the contact
   line are needed for the threshold.
2. **Drag too high at this resolution.** Fully submerged sphere, same tank and mesh (case drag_2): after the start
   transient the deceleration is about 1.9x the unbounded Clift-Gauvin value at Re ~ 5000. About 1.25x is expected
   from the tank walls (d/D = 1/6, Di Felice 1996 wall factor); the rest is under-resolution (boundary layer
   ~ d/sqrt(Re) = 0.07 mm vs 0.5 mm cells). The impulsive start also shows an apparent added-mass coefficient of
   ~1.8 instead of 0.5: the fluid inside the fictitious particle starts at rest (internal-momentum term not
   initialised at t = 0). Worth fixing before quantitative submerged-start comparisons.
3. **OpenFOAM v2606 plicRDF leaks memory in parallel** (~100 MB per step on one process in this case; none with
   isoAlpha, none in serial small cases). The 8 m/s run was finished in 0.5 ms restart segments.
