# Water entry: body-fitted vs resolved vs unresolved

5 mm glass sphere (rho 2500) entering real water (nu 1.004e-6) at 0.3 m/s, first 40 ms.

| Case | Model | Mesh |
|---|---|---|
| anim_bf | interFoam + sixDoF, axisymmetric 5 deg wedge (reference; no contact-line force) | body-fitted, moving |
| anim_res | demInterFoam resolved IB (forceMethod auto, contact-line force on) | 0.5 mm cells (d/h 10) |
| anim_unr | demInterFoam unresolved point particle | 2.5 mm cells (d/h 2) |

Results: resolved speed within 1-4.5% of body-fitted (without line force); resolved vs unresolved within ~2%
beyond 6 mm depth, up to 8% at 1-4 mm. Unresolved water barely moves (max ~2 mm/s): reaction force is spread
over a 3d kernel and the surface is captured on 2.5 mm cells.

`visualisation/`: `plotfall.py` (speed vs depth), `export3d.py` (alpha=0.5 surfaces to npz/obj),
`build_scene.py` (Blender/Cycles scene: `blender -b -P build_scene.py -- --samples 64 --res 1600x680`),
`overlay.py` (labels). Paths in the helper scripts point at the run directories used in development.
