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

Run: `NPROC=4 ./Allrun` (injects in serial for 1 ms, then 4 horizontal slabs). ~45 min to 2 s on 4 cores.
Visualisation: `visualisation/export.py` (water surface + particle tracks), `plot_heights.py`, `render_column.py` (Cycles).

## Result (2 s)
- Steel reaches the bottom by 0.30-0.35 s (bounces ~10 mm with e = 0.9) and stays there.
- The mean heights cross at t = 0.20 s. EPS beads rise at ~0.2 m/s at first, then many are slowed by the downflow
  along the walls that the central bubble plume drives; all 20 are above 140 mm by 1.84 s and float at the free surface (z 148-162 mm, the level rises with gas holdup).
- Open question: beads touching a wall stall for 0.3-0.5 s at z ~ 45-55 mm. The force breakdown (`debugIB true`)
  shows a wall-ward pressure-gradient force of 1e-4 to 2e-4 N (25-50x the bead's net buoyancy), which presses them onto
  the wall where friction holds them. The near-wall grad p is ~1e4 Pa/m, larger than any physical lateral gradient in
  this flow. `particlePressureGradient kernel` reduces it only partly. Not yet resolved.
