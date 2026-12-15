#!/usr/bin/env python3
"""Random non-overlapping start positions: 20 light particles in a layer at the
bottom (z 3-13 mm), 20 dense particles in a layer just below the free surface
(z 130-140 mm; water level 150 mm). Writes constant/kinematicCloudPositions and
the particleDensities list (injection order = origId) into
constant/resolvedCouplingProperties."""
import random, math, sys, os
here = os.path.dirname(os.path.abspath(__file__))
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
d, half = 0.002, 0.016            # diameter, half-width of the seeding area
rhoL, rhoD, n = 100, 7800, 20
pts = []
def place(z0, z1):
    while True:
        p = (random.uniform(-half, half), random.uniform(-half, half), random.uniform(z0, z1))
        if all(math.dist(p, q) > 1.6*d for q in pts):
            pts.append(p); return
for _ in range(n): place(0.003, 0.013)
for _ in range(n): place(0.130, 0.140)
with open(os.path.join(here, "constant/kinematicCloudPositions"), "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n")
    for p in pts: f.write("    (%.5f %.5f %.5f)\n" % p)
    f.write(")\n")
rp = os.path.join(here, "constant/resolvedCouplingProperties")
s = open(rp).read()
s = s.replace("PARTICLE_DENSITIES", "(%s)" % " ".join([str(rhoL)]*n + [str(rhoD)]*n))
open(rp, "w").write(s)
