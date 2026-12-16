# Parallel and periodic boundary tests for particles

Checks that every particle operation in demInterFoam gives the same answer whether a particle sits in the
middle of a processor, on a processor boundary, or on a cyclic (periodic) plane, in serial and in parallel.

```
./mkcases.py <dir>                 # builds the cases from ../bubbleColumnInversion
for c in <dir>/*; do $c/Allrun; done
./summarise.py <dir>
```

Box periodic in x (cyclic `left`/`right`), walls in y and at the bottom, open top. `_S` = serial;
`_P` = 2 processors split at x = 0, so the processor boundary is at x = 0 and the cyclic pair becomes
processorCyclic; `_pp` = 2 processors with the cyclic pair kept on one processor (preservePatches).
`_Sold` = the same case run with the solver from before the boundary fixes (commit fd28b19).

| Test | What it checks |
|---|---|
| contact | Two 2 mm steel spheres at x = -9.9 and +9.9 mm (period 20 mm): the upper one falls onto the lower one across the cyclic plane. The periodic centre distance must stay >= 2 mm. |
| kernel | One 2 mm steel sphere, unresolved (d/h = 1, Gaussian kernel wider than half the period), settling from z = 20 mm at x = 0.05 mm (processor boundary in `_P`) or x = -9.95 mm (cyclic plane). Box filled with water. |
| resolved | One 4 mm glass sphere, resolved IB (d/h = 8), settling at x = 0.05 or x = -5.95 mm (cyclic plane, period 12 mm). |
| surface | The same sphere starting half immersed in the free surface (water to 12 mm): contact angle, curvature, capillary potential, slip cells and probes all act across the planes. |

## Results

Second audit (16 Dec 2026, every Eulerian operation; see docs/DESIGN.md "Parallel and periodic boundaries"). Serial runs
now restart once like the parallel ones, and the centre position is x = 0.05 mm so both positions sit at the same
offset from a mesh face. Fluid uses `reconstructionScheme plicRDFperiodic`.

| Case | centre S | centre P | plane S | plane P |
|---|---|---|---|---|
| kernel z(0.05 s) / z(0.15 s), mm | 10.718 / 5.538 | 10.718 / 5.538 | 10.718 / 5.538 | 10.718 / 5.538 |
| resolved z(0.02 s) / z(0.05 s), mm | 7.129 / 2.774 | 7.129 / 2.775 | 7.129 / 2.773 | 7.129 / 2.774 |
| surface z(0.02 s), mm | 10.972 | 11.003 | 10.976 | 10.974 |

Contact: minimum periodic centre distance 2.007 mm (S), 2.000 mm (P and pp).

Cell-by-cell check, sphere half immersed in the free surface, serial vs 2 processors after 10 steps (largest difference
anywhere; U scale 0.49 m/s, p_rgh scale 130 Pa):

| Sphere on | Solver | alpha | U (m/s) | p_rgh (Pa) |
|---|---|---|---|---|
| processor boundary | after audit | 5e-7 | 4e-5 | 6e-3 |
| periodic plane split between processors | before audit (fd28b19 + first fixes) | 6e-4 | 4e-3 | |
| periodic plane split between processors | after audit | 3e-7 | 4e-6 | 5e-4 |
| (no particle, water bump on the plane) | stock plicRDF | | 0.1 | |
| (no particle, water bump on the plane) | plicRDFperiodic | 5e-6 | 1e-5 | |

The free-surface case is chaotic after the start-up: the lateral drift at 0.04 s ranges from 0.08 to 0.27 mm even
between the two serial positions, so it is compared field by field over the first steps instead of by trajectory.

### First audit (particles only, before the Eulerian audit)

| Case | Result |
|---|---|
| contact_plane_Sold (fd28b19) | min distance **0.205 mm**: the spheres pass through each other across the cyclic plane |
| kernel_plane_Sold | volume deposited on one side of the plane only: min(alphac) 0.983 instead of 0.992 |
| resolved_plane_Sold | solid volume **0.52** of the sphere (the half across the plane was missing); z(0.02 s) 6.69 mm instead of 7.13 |
