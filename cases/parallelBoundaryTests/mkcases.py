#!/usr/bin/env python3
"""Parallel / periodic boundary tests for the particle code of demInterFoam.

Builds small cases from ../bubbleColumnInversion (same physics settings) in a
box that is periodic (cyclic) in x and has walls in y and at the bottom,
water below an open top. Each family is run in serial and on 2 processors
split in x, so the processor boundary lies at x = 0 and the cyclic pair
becomes processorCyclic (method simple, n (2 1 1)); variant 'pp' keeps the
cyclic pair on one processor (preservePatches).

  contact   two 2 mm steel spheres, the upper one falls onto the lower one
            across the cyclic plane (x = -9.9 and +9.9 mm, period 20 mm):
            the periodic centre distance must not drop below 2 mm.
  kernel    one 2 mm steel sphere (unresolved, d/h = 1) settling at x = 0.05
            (processor boundary in parallel) or x = -9.95 mm (on the cyclic
            plane), box filled with water (a free surface on this 2 mm mesh
            sloshes at start-up and makes the flow position dependent):
            z(t) must not depend on where the sphere is.
  resolved  one 4 mm glass sphere (resolved IB, d/h = 8) settling at x = 0.05
            or x = -5.95 mm (on the cyclic plane, period 12 mm).
  The 'centre' and 'plane' positions sit at the same offset (0.05 mm) from a
  mesh face, so they differ only by where the boundaries are. Serial runs
  (except contact) restart after the first steps exactly like the parallel
  ones (inject in serial, then decompose), because a restart itself changes
  the resolved results slightly.
  surface   the same sphere starting half immersed in the free surface
            (water to 12 mm): contact-angle extrapolation, curvature,
            capillary potential, slip cells and probes all act across the
            processor and cyclic planes.

Usage: mkcases.py <outdir>     (writes <outdir>/<family>_<pos>_<run>/)
"""
import os, re, shutil, sys

here = os.path.dirname(os.path.abspath(__file__))
tmpl = os.path.join(here, "..", "bubbleColumnInversion")
out = sys.argv[1]

FAM = {
    # half-width (mm), height, water level, cells (nx ny nz), d (m), rho,
    # start z (mm), endTime, positions {name: x (mm) list}
    "contact": dict(L=10, H=30, W=25, n=(10, 10, 15), d=0.002, rho=7800,
                    pts={"plane": [(-9.9, 0, 1.2), (9.9, 0, 6.0)]}, T=0.12),
    "kernel": dict(L=10, H=30, W=30, n=(10, 10, 15), d=0.002, rho=7800,
                   pts={"centre": [(0.05, 0, 20.0)],
                        "plane": [(-9.95, 0, 20.0)]}, T=0.15),
    "resolved": dict(L=6, H=16, W=14, n=(24, 24, 32), d=0.004, rho=2500,
                     pts={"centre": [(0.05, 0, 8.0)],
                          "plane": [(-5.95, 0, 8.0)]}, T=0.05),
    "surface": dict(L=6, H=16, W=12, n=(24, 24, 32), d=0.004, rho=2500,
                    pts={"centre": [(0.05, 0, 12.0)],
                         "plane": [(-5.95, 0, 12.0)]}, T=0.04),
}
RUNS = {"S": 1, "P": 2, "pp": 2}


def sub(path, pattern, repl, count=0):
    s = open(path).read()
    s2, n = re.subn(pattern, repl, s, count=count, flags=re.M)
    if n == 0:
        raise SystemExit("no match for %r in %s" % (pattern, path))
    open(path, "w").write(s2)


for fam, c in FAM.items():
    for pos, pts in c["pts"].items():
        for run, nproc in RUNS.items():
            if run == "pp" and fam != "contact":
                continue
            case = os.path.join(out, "%s_%s_%s" % (fam, pos, run))
            if os.path.exists(case):
                continue
            shutil.copytree(tmpl, case, ignore=shutil.ignore_patterns(
                "visualisation", "README.md", "makePositions.py", "Allrun"))
            L, H, W = c["L"], c["H"], c["W"]
            nx, ny, nz = c["n"]
            open(os.path.join(case, "system/blockMeshDict"), "w").write(
                "FoamFile { version 2.0; format ascii; class dictionary; object blockMeshDict; }\n"
                "scale 0.001;\n"
                "vertices ( (-%g -%g 0) (%g -%g 0) (%g %g 0) (-%g %g 0)"
                " (-%g -%g %g) (%g -%g %g) (%g %g %g) (-%g %g %g) );\n"
                % (L, L, L, L, L, L, L, L, L, L, H, L, L, H, L, L, H, L, L, H) +
                "blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );\n" % (nx, ny, nz) +
                "boundary\n(\n"
                "    left       { type cyclic; neighbourPatch right; faces ( (0 4 7 3) ); }\n"
                "    right      { type cyclic; neighbourPatch left;  faces ( (1 2 6 5) ); }\n"
                "    walls      { type wall;  faces ( (0 1 5 4) (3 7 6 2) (0 3 2 1) ); }\n"
                "    atmosphere { type patch; faces ( (4 5 6 7) ); }\n);\n")
            sub(os.path.join(case, "system/setFieldsDict"),
                r"\(1 1 0\.15\)", "(1 1 %g)" % (W*1e-3))
            if W >= H:
                # filled to the top: water also flows back in there
                sub(os.path.join(case, "0.orig/alpha.water"),
                    r"inletValue uniform 0;", "inletValue uniform 1;")
            for f in ("U", "alpha.water", "p_rgh"):
                p = os.path.join(case, "0.orig", f)
                sub(p, r"^\s*inlet .*\n", "")
                sub(p, r"^(\s*walls .*\n)", r'\1    "(left|right)" { type cyclic; }\n')
            cd = os.path.join(case, "system/controlDict")
            sub(cd, r"^endTime .*", "endTime         %g;" % c["T"])
            sub(cd, r"^writeInterval .*", "writeInterval   %g;" % (c["T"]/5))
            kc = os.path.join(case, "constant/kinematicCloudProperties")
            sub(kc, r"value 0\.002;", "value %g;" % c["d"])
            sub(kc, r"contactPatches\s*\(inlet\);", "contactPatches ();")
            # Periodic planes split between processors need the corrected
            # PLIC-RDF reconstruction (OpenFOAM v2606 plicRDF is wrong across
            # processorCyclic patches; the solver stops if it is used there)
            sub(os.path.join(case, "system/fvSolution"),
                r"reconstructionScheme plicRDF;", "reconstructionScheme plicRDFperiodic;")
            rc = os.path.join(case, "constant/resolvedCouplingProperties")
            sub(rc, r"^clearPatches.*", "clearPatches        ();")
            sub(rc, r"^particleDensities.*",
                "particleDensities (%s);" % " ".join([str(c["rho"])]*len(pts)))
            with open(os.path.join(case, "constant/kinematicCloudPositions"), "w") as f:
                f.write("FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n")
                for p in pts:
                    f.write("    (%g %g %g)\n" % tuple(v*1e-3 for v in p))
                f.write(")\n")
            dp = os.path.join(case, "system/decomposeParDict")
            open(dp, "w").write(
                "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n"
                "numberOfSubdomains 2;\nmethod simple;\ncoeffs { n (2 1 1); }\n" +
                ("constraints { cyc { type preservePatches; patches (left right); } }\n"
                 if run == "pp" else ""))
            with open(os.path.join(case, "Allrun"), "w") as f:
                f.write("#!/bin/bash\ncd \"${0%/*}\" || exit 1\n"
                        "rm -rf 0 && cp -r 0.orig 0\n"
                        "blockMesh > log.blockMesh 2>&1\nsetFields > log.setFields 2>&1\n"
                        "SOLVER=${SOLVER:-demInterFoam}\n")
                if nproc == 1 and fam == "contact":
                    f.write("$SOLVER > log.demInterFoam 2>&1\n")
                else:
                    # inject in serial (particle ids), then decompose
                    f.write("T=$(sed -n 's/^endTime *\\([^;]*\\);/\\1/p' system/controlDict)\n"
                            "sed -i -e 's/^endTime .*/endTime 0.0002;/' -e 's/^writeInterval .*/writeInterval 0.0002;/' system/controlDict\n"
                            "$SOLVER > log.demInterFoam.serial 2>&1\n"
                            "sed -i -e \"s/^endTime .*/endTime $T;/\" -e \"s/^writeInterval .*/writeInterval $T;/\" system/controlDict\n"
                            + ("decomposePar -force -latestTime > log.decomposePar 2>&1\n"
                               "mpirun -np %d $SOLVER -parallel > log.demInterFoam 2>&1\n" % nproc
                               if nproc > 1 else
                               "$SOLVER > log.demInterFoam 2>&1\n"))
            os.chmod(os.path.join(case, "Allrun"), 0o755)
            print(case)
