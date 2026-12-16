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
| kernel | One 2 mm steel sphere, unresolved (d/h = 1, Gaussian kernel wider than half the period), settling from z = 20 mm at x = 0 (processor boundary in `_P`) or x = -9.95 mm (cyclic plane). Box filled with water. |
| resolved | One 4 mm glass sphere, resolved IB (d/h = 8), settling at x = 0 or x = -5.95 mm (cyclic plane, period 12 mm). |

## Results (Dec 2026)

| Case | Result |
|---|---|
| contact_plane_Sold | min distance **0.205 mm**: the spheres pass through each other across the cyclic plane |
| contact_plane_S / _P / _pp | min distance 2.007 / 2.001 / 2.001 mm |
| kernel centre vs plane, serial | z(0.05 s) = 10.734 / 10.734 mm, z(0.15 s) = 5.273 / 5.274 mm, x drift 0 |
| kernel centre vs plane, parallel | z(0.05 s) = 10.718 / 10.718 mm, z(0.15 s) = 5.534 / 5.536 mm, x drift 0 |
| kernel_plane_Sold | volume deposited on one side of the plane only: min(alphac) 0.983 instead of 0.992 |
| resolved centre / plane, serial | z(0.05 s) = 2.801 / 2.781 mm; solid volume 1.001 / 1.001 of the sphere |
| resolved centre / plane, parallel | z(0.05 s) = 2.795 / 2.775 mm; solid volume 1.001 of the sphere |
| resolved_plane_Sold | solid volume **0.52** of the sphere (the half across the plane was missing); z(0.02 s) 6.69 mm instead of 7.13 |

Serial and parallel runs agree to 0.02 mm until the sphere bounces off the bottom (about 0.07 s); after the bounce the
kernel cases differ by up to 0.26 mm because the bounce amplifies round-off differences between the linear
solvers.

Note: with a free surface on this 2 mm mesh the start-up sloshing (air velocities up to 0.4 m/s) is not
symmetric in x, so a free-surface version of the kernel test is position dependent for reasons that have
nothing to do with the boundaries. That is why the kernel box is filled with water.
