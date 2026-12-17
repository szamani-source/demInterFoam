# Fixed-sphere drag check (resolved IB vs body-fitted)

A 5 mm sphere is held fixed in a uniform upward stream, and the IB drag (column
FibmZ of postProcessing/resolvedCoupling/particles.dat) is compared at equal
times with a body-fitted axisymmetric reference (5-degree wedge, pimpleFoam, forces
function object; multiply the patch force by 72).

- `makeBodyFitted.py <case> 90`: 30x30 mm box equivalent (equal-area radius), U = 0.2 m/s, water (Re 1000)
- `makeBodyFittedSmallBox.py <case> 90`: 15x15 mm box equivalent, inlet 10 mm upstream, outlet 15 mm downstream

The IB case: a box of the same size, sides and inlet fixedValue U, outlet zeroGradient,
`fixedParticles true` in constant/resolvedCouplingProperties.

Results (Dec 2026, Re 1000, IB drag / body-fitted drag around t = 0.05 s):

| Forcing | d/h 10 | d/h 20 |
|---|---|---|
| volume-fraction (old default, retraction 0.3) | 1.43 | - |
| fully covered cells only (forcingThreshold 0.99) | 0.95 | - |
| linear reconstruction (new default) | 1.34 | 1.00 |

Low Re (Re 0.07, d/h 5, wall-corrected Stokes reference): reconstruction 1.10, volume
fraction 0.67-0.77, fully covered only 0.52. Only reconstruction is close in both regimes.
