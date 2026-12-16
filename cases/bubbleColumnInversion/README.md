# Bubble column: light and dense particles swap places (unresolved CFD-DEM-VOF)

Water column bubbled from the bottom; 20 light spheres start at the bottom, 20 dense spheres near the top.

| Item | Value |
|---|---|
| Column | 40 x 40 mm, 180 mm tall, water to 150 mm, air above (open top, p = 0) |
| Mesh | 20 x 20 x 90 hexes, 2 mm (particle d/h = 1, fully unresolved) |
| Sparger | 8 x 8 mm patch at the bottom centre, air at 0.2 m/s (superficial gas velocity 0.8 cm/s) |
| Particles | 2 mm spheres. 0-19: EPS-like 100 kg/m3 at z = 3-13 mm; 20-39: steel 7800 kg/m3 at z = 130-140 mm |
| Coupling | unresolved: Di Felice drag (Clift-Gauvin Cd), pressure force, implicit added mass, sub-cell capillary force (90 deg), two-way |
| Surface tension | potential form + paraboloid curvature |
| Contact | sphereContact, kn 2e4 N/m, e 0.9, mu 0.3; the sparger is a contact patch |

Run: `NPROC=4 ./Allrun` (injects in serial for 1 ms, then 4 horizontal slabs). The 2 s results below were run
before contacts across processors were added (see sphereContact); only particles passing
each other across a slab boundary were affected. ~45 min to 2 s on 4 cores.
Visualisation: `visualisation/export.py` (water surface + particle tracks), `plot_heights.py`, `render_column.py` (Cycles).

## Result (2 s, with the wall pressure-gradient fix, commit 6a4641b)
- Mean heights cross at t = 0.20 s. Steel is on the bottom by ~0.35 s (bounces ~10 mm with e = 0.9; all below
  3 mm by 0.56 s) and stays there.
- EPS beads rise at ~0.2 m/s; the steel falling through them at ~0.2 s and the wall downflow driven by the central
  bubble plume slow some of them. All 20 are above 140 mm by 1.67 s and float at the free surface (z 145-160 mm,
  the level rises with gas holdup).

## Fixed: beads sticking to the walls
The first run (before commit 6a4641b) had EPS beads that touched a wall stall for 0.3-0.5 s at z ~ 45-55 mm; all were
above 140 mm only at 1.84 s. Cause: with `surfaceForce potential`, p_rgh is the physical pressure minus alpha*mu, and
muCap had calculated (= 0) patches while mu ~ -117 Pa in the liquid. Wall-adjacent cells therefore carried a
wall-normal grad p of 5e4-8e4 Pa/m; the fluid does not feel it (the surface force cancels it) but the point
particles' pressure force -Vp grad p did: 25-50x a bead's net buoyancy, into the wall, where friction held it.
Fix: particles use grad p - f_st (`physicalPressureGradient`, default true) and muCap is zero-gradient on patches.
Remaining wall effect: small air films on the walls (90 deg wall contact angle) can still capture beads by the
capillary force; a hydrophilic wall angle would be more realistic for glass.
