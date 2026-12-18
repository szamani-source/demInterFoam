# Why does the test 2 shell look loose? (after M2)

Question: the crust module reports a shell porosity of 0.56-0.58 in test 2 (packing 0.42-0.44), while dried colloidal
shells are reported at ~0.58 packing. Three suspects were tested in the cloud: shell thickness / edge gaps, the lock
criterion, and resolution (plus the octant symmetry planes).

**Answer: the shell is not too loose. The crust measure is biased by the shell thickness.** A shell only about
two particles thick, cut from a perfect random packing (0.58-0.62), scores just 0.39-0.40 on the same measure, because
the gaps at its inner and outer surfaces count as shell volume. Our shells score 0.41-0.44, slightly *above* that
reference, and their mid-shell packing is 0.56-0.58, which is random packing. Thicker shells (more solids) move the
crust measure up to 0.48-0.51 with mid-shell packing 0.61-0.64. The literature value is for thick shells or bulk
cakes and should be compared with the mid-shell value, or with a reference of the same thickness.

![shell packing](shell_packing.png)

## Measures (`cases/dryingDrop/shell_packing.py`)

- **crust measure**: what `particleCrust` writes: all solids over the shell between the 10th-percentile inner edge and
  the 90th-percentile outer edge of the particles.
- **mid-shell packing**: peak of the radial solids-fraction profile (exact sphere-slice volumes, averaged over one
  diameter).
- **reference**: random packings of 8000 spheres in a periodic box (`random_packing.py`, overlap relaxation, 0.58 and
  0.62), cut into a spherical shell with the same particle count and mean radius as the run, then measured the same way.
- Octant runs are mirrored into the full drop before measuring.

## Runs (58 x 3 um silica in the octant unless noted; crust on, F = 50, to 4 ms)

| Run | shell thickness (d) | crust measure | random packing, same shell | mid-shell packing |
|---|---|---|---|---|
| v0.3.0 settings | 2.2 | 0.41 | 0.40 | 0.56 |
| M2, all physics | 2.2 | 0.42 | 0.41 | 0.58 |
| 2x solids (116) | 3.0 | 0.48 | 0.48 | 0.61 |
| 2.5x solids (145) | 3.3 | 0.51 | 0.50 | 0.64 |
| later, stricter lock (coverage 0.95, 50 steps, 4 contacts) | 2.2 | 0.49 | 0.42 | 0.66 |
| mirror contacts at the symmetry planes | 2.7 | 0.42 | 0.44 | 0.55 |
| 8 cells per drop radius (3 processors) | 2.1 | 0.44 | 0.41 | 0.58 |

- **Thickness** is what moves the crust measure toward 0.58; at every thickness the run matches the random-packing
  reference within 0.02 (except the later lock, below).
- **Lock timing**: a later, stricter lock lets capillary forces compact the shell further (mid-shell 0.66, slightly
  above random close packing, so the soft contacts start to overlap). Without any lock (coverageLock 2), the surface
  crushes the particles into a ball with ~15% overlaps (mid-shell packing 0.82-0.87) and the end of drying blows the
  particles apart: the lock is needed, or much stiffer contacts.
- **Resolution**: 8 instead of 5 cells per drop radius changes the packing by 0.02 and the lock time by 0.08 ms.
- **Octant symmetry planes**: in all runs above except "mirror contacts", ~30% of the particles sat closer than a radius
  to a symmetry plane (the planes only stop particle centres), i.e. they overlapped their mirror images. New option
  `sphereContactCoeffs { symmetryImages true; }` (default false) refers particles near symmetryPlane patches as mirror
  images, so the octant behaves as the full drop. With it the packing is unchanged (0.42), the lock comes 0.26 ms later
  and the shell ends thicker and smaller (outer radius 0.64 instead of 0.69 R0). Serial and 3-processor runs give the
  same particle paths (1e-11 m at 0.5 ms, 0.06 d at 1 ms). Recommended for all octant runs from M3 on.

## Robustness fix found on the way

The mirror-contact run stopped at 3.06 ms with a floating-point exception in the vapour equation: one gas cell whose
gas volume vanished while alpha and alphac changed got a zero diagonal (time derivative minus the continuity-error
term). Both solvers now keep such cells at their old vapour fraction (`YEqn: n cell(s) with non-positive diagonal kept
at old Yv` in the log). Cells with a positive diagonal are untouched: test 2 with default settings gives the same log
as before.

## What this means for M3

- Report shell density as the mid-shell packing (or the ratio to a random packing of the same thickness), not the raw
  crust porosity, when comparing with literature.
- Use `symmetryImages true` in octant runs.
- The physically interesting levers are the solids loading (shell thickness) and the lock criterion; resolution and
  the M2 particle forces are second order at these conditions.
