#!/usr/bin/env python3
"""Hindered settling of monodisperse silica spheres in water (test 1 of the
crowded-particle comparison). Closed column, periodic (cyclic) in x and y,
walls at bottom and top, liquid only. Particles start at random,
non-overlapping positions at solids fraction PHI. The mean particle velocity
in the middle of the column, once the return flow is established, is compared
with the hindered settling function u/u0 = (1 - phi)^n measured for
1-3 um silica (Brzinski & Durian 2018, Brownian branch n = 5.6) and for large
spheres (non-Brownian branch n = 4.48; Richardson & Zaki 1954 n = 4.65).

Usage: mkcase.py <outdir> <phi> [d_um=3] [method=dem] [seed=1]
Template: ../bubbleColumnInversion (same solver settings)."""
import math, os, random, re, shutil, sys

here = os.path.dirname(os.path.abspath(__file__))
tmpl = os.path.join(here, "..", "bubbleColumnInversion")
out, phi = sys.argv[1], float(sys.argv[2])
d = float(sys.argv[3])*1e-6 if len(sys.argv) > 3 else 3e-6
method = sys.argv[4] if len(sys.argv) > 4 else "dem"
seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
# Options key=value after the positional arguments:
#   bed=1      run until the particles have settled into a bed (test 1b)
#   gScale=G   gravity G times 9.81 (centrifuge; Stokes regime kept while
#              Re and the particle Stokes number stay << 1)
#   Hd=N       column height in diameters (default 100)
#   overlap=f  contact stiffness from the bed weight at overlap f*d
#   method mppic<l>: coarse-grained parcels, contacts off, MP-PIC stress
#   kernelD=K  kernel width K parcel diameters (kernelDiameters; solver
#              default 3). Coarse-grained parcels need 6: with 3, the l^3
#              point force drags the nearby liquid and dilute parcels settle
#              17 % fast (CG l=2 at phi 0.01)
#   pack=ss    MP-PIC stress: Srivastava-Sundaresan frictional pressure
#              (default hc: Harris-Crighton, Ps calibrated to the bed weight)
opt = dict(a.split("=") for a in sys.argv[6:])
bed = opt.get("bed", "0") == "1"
gScale = float(opt.get("gScale", 1))
Hd = float(opt.get("Hd", 100))
overlap = float(opt.get("overlap", 0))
rhoP, L, H, h = 2200.0, 20*d, Hd*d, 2*d           # box 20d x 20d x 100d, cells 2d
# method: dem (real particles), cg<l> (coarse-grained parcels of l^3 particles)
lCG = float(method[2:]) if method.startswith("cg") else \
      float(method[5:]) if method.startswith("mppic") else 1.0
dP = lCG*d                                          # simulated (parcel) diameter
n = (round(L/h), round(L/h), round(H/h))

if os.path.exists(out): shutil.rmtree(out)
shutil.copytree(tmpl, out, ignore=shutil.ignore_patterns("visualisation", "README.md", "makePositions.py"))

def sub(rel, pat, rep, fl=0):
    p = os.path.join(out, rel); s = open(p).read()
    s2, k = re.subn(pat, rep, s, flags=re.M | fl)
    if k == 0: raise SystemExit("no match for %r in %s" % (pat, rel))
    open(p, "w").write(s2)

um = 1e6
sub("system/blockMeshDict", r"^scale .*", "scale 1e-6;")
sub("system/blockMeshDict", r"^vertices .*",
    "vertices ( (%g %g 0) (%g %g 0) (%g %g 0) (%g %g 0) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) );" % (
    -L/2*um, -L/2*um, L/2*um, -L/2*um, L/2*um, L/2*um, -L/2*um, L/2*um,
    -L/2*um, -L/2*um, H*um, L/2*um, -L/2*um, H*um, L/2*um, L/2*um, H*um, -L/2*um, L/2*um, H*um))
sub("system/blockMeshDict", r"^blocks .*", "blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );" % n)
sub("system/blockMeshDict", r"^boundary\n\(.*?^\);", """boundary
(
    walls   { type wall; faces ( (0 3 2 1) (4 5 6 7) ); }
    left    { type cyclic; neighbourPatch right; faces ( (0 4 7 3) ); }
    right   { type cyclic; neighbourPatch left;  faces ( (1 2 6 5) ); }
    front   { type cyclic; neighbourPatch back;  faces ( (0 1 5 4) ); }
    back    { type cyclic; neighbourPatch front; faces ( (3 7 6 2) ); }
);""", re.S)

for f, bc in (("U", "walls { type noSlip; }"),
              ("alpha.water", "walls { type zeroGradient; }"),
              ("p_rgh", "walls { type fixedFluxPressure; value uniform 0; }")):
    p = os.path.join(out, "0.orig", f); s = open(p).read()
    s = re.sub(r"boundaryField\s*\{.*\}\s*$", "boundaryField\n{\n    %s\n    \"(left|right|front|back)\" { type cyclic; }\n}\n" % bc, s, flags=re.S)
    s = re.sub(r"internalField .*;", "internalField   uniform %s;" % ("1" if f == "alpha.water" else "0" if f == "p_rgh" else "(0 0 0)"), s)
    open(p, "w").write(s)
for f in ("system/topoSetDict", "system/createPatchDict", "system/setFieldsDict"):
    os.remove(os.path.join(out, f))

# Settling time scale: Stokes velocity u0 and the viscous time across the box
mu, rhoF = 1.004e-6*998.2, 998.2
g = 9.81*gScale
u0 = (rhoP - rhoF)*g*d*d/(18*mu)
tv = L*L/(mu/rhoF)
T = 5*tv
if bed:
    # time for the top interface to reach a bed of fraction 0.6
    # (hindered speed (1-phi)^4.48 u0), plus 50 %
    T = 1.5*H*(1 - phi/0.6)/(u0*(1 - phi)**4.48)
sub("constant/g", r"value .*;", "value (0 0 %g);" % -g)
sub("system/controlDict", r"^endTime .*", "endTime %g;" % T)
sub("system/controlDict", r"^deltaT .*", "deltaT %g;" % (tv/100))
sub("system/controlDict", r"^maxDeltaT .*", "maxDeltaT %g;" % (tv/20))
sub("system/controlDict", r"^writeInterval .*", "writeInterval %g;" % (T/(40 if bed else 10)))
sub("system/decomposeParDict", r"^numberOfSubdomains .*", "numberOfSubdomains 4;")

# Contact: overlap < 1% of d under the weight of a packed column; liquid-damped (e = 0.1)
m = rhoP*math.pi*d**3/6
kn = (rhoP - rhoF)*g*0.6*H*d*d/(0.01*d)/100   # soft: Stokes-regime contacts carry no rebound; bulk-settling test only
if overlap > 0:
    kn = (rhoP - rhoF)*g*0.6*H*dP*dP/(overlap*dP)
sub("constant/kinematicCloudProperties", r"^\s*kn .*", "        kn                       %g;" % kn)
sub("constant/kinematicCloudProperties", r"^\s*e  .*", "        e                        0.1;")
sub("constant/kinematicCloudProperties", r"^\s*contactPatches .*", "        contactPatches           ();")
sub("constant/kinematicCloudProperties", r"value 0.002;", "value %g;" % dP)
# Walls: a parcel whose track reaches a wall face must be stopped there
# ('none' loops forever in the tracking once contacts no longer hold it)
sub("constant/kinematicCloudProperties", r"patchInteractionModel none;",
    "patchInteractionModel standardWallInteraction;\n    standardWallInteractionCoeffs { type rebound; e 0; mu 0; }")
if method.startswith("mppic"):
    sub("constant/kinematicCloudProperties", r"^(\s*)kn ", r"\1particleContacts         false;\n\1kn ")
sub("constant/kinematicCloudProperties", r"rho0 .*", "rho0            %g;" % rhoP)

# Positions: random sequential addition with periodic minimum-image distance
random.seed(seed)
Np = int(round(phi*L*L*H/(math.pi*dP**3/6)))
cell = dP*1.01
grid = {}
pts = []
def key(p): return (int((p[0]+L/2)//cell), int((p[1]+L/2)//cell), int(p[2]//cell))
nx = int(L//cell)
tries = 0
while len(pts) < Np:
    tries += 1
    if tries > 200*Np + 100000: raise SystemExit("could not place %d particles (placed %d)" % (Np, len(pts)))
    p = (random.uniform(-L/2, L/2), random.uniform(-L/2, L/2), random.uniform(0.55*dP, H - 0.55*dP))
    k = key(p); ok = True
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):
            for kk in (-1, 0, 1):
                for q in grid.get(((k[0]+i) % nx, (k[1]+j) % nx, k[2]+kk), ()):
                    dx = [p[a]-q[a] for a in range(3)]
                    for a in (0, 1): dx[a] -= L*round(dx[a]/L)
                    if dx[0]**2+dx[1]**2+dx[2]**2 < (1.01*dP)**2: ok = False; break
                if not ok: break
            if not ok: break
        if not ok: break
    if ok:
        pts.append(p); grid.setdefault((k[0] % nx, k[1] % nx, k[2]), []).append(p)
with open(os.path.join(out, "constant/kinematicCloudPositions"), "w") as f:
    f.write("FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n")
    for p in pts: f.write("    (%.6e %.6e %.6e)\n" % p)
    f.write(")\n")

rc = os.path.join(out, "constant/resolvedCouplingProperties"); s = open(rc).read()
s = s.replace("PARTICLE_DENSITIES", "(%g)" % rhoP)
s = re.sub(r"^clearPatches.*\n", "", s, flags=re.M)
s = re.sub(r"^unresolvedCapillary.*", "unresolvedCapillary false;", s, flags=re.M)
s = re.sub(r"^contactLineForce.*", "contactLineForce false;", s, flags=re.M)
s += ("\ncoarseGrainRatio %g;\n" % lCG if lCG != 1 else "")
if method.startswith("mppic"):
    # Ps from the weight of the whole load carried at theta = thetaCp - 0.01
    # (Harris-Crighton, beta 3, thetaCp 0.6): a calibrated parameter
    sigmaBed = (rhoP - rhoF)*g*phi*H
    Ps = sigmaBed*0.01/0.59**3
    if opt.get("pack", "hc") == "ss":
        # Srivastava-Sundaresan frictional pressure with its literature
        # coefficients (no calibration to this bed): Fr 0.05 Pa, n 2, p 5,
        # thetaMin 0.5, thetaMax 0.63. packEps 0.1 floors thetaMax - theta
        # at 0.037 (law exact below theta 0.593); 0.01 let an overshoot at
        # the floor reach GPa and the time step collapsed (explicit stress)
        s += "\npackingStress true;\npackModel srivastavaSundaresan;\npackFr 0.05;\npackN 2;\npackP 5;\npackThetaMin 0.5;\npackThetaMax 0.63;\npackEps 0.1;\n"
    else:
        s += "\npackingStress true;\npackPs %g;\npackBeta 3;\npackThetaCp 0.6;\npackEps 0.01;   // caps tau (explicit stress; 1e-7 blew up)\n" % Ps
if "kernelD" in opt:
    s += "\nkernelDiameters %s;\n" % opt["kernelD"]
s += "\nimplicitDrag true;     // particle response time << fluid time step\ninfoParticles 0;\n// hindered-settling method: %s\n" % method
open(rc, "w").write(s)

open(os.path.join(out, "Allrun"), "w").write("""#!/bin/bash
cd "${0%%/*}" || exit 1
SOLVER=${SOLVER:-demInterFoam}
rm -rf 0 && cp -r 0.orig 0
blockMesh > log.blockMesh 2>&1
$SOLVER > log.$SOLVER 2>&1
""")
os.chmod(os.path.join(out, "Allrun"), 0o755)
import json
json.dump(dict(phi=phi, phiActual=len(pts)*math.pi*dP**3/6/(L*L*H), N=len(pts), d=d, rhoP=rhoP, L=L, H=H, h=h,
               u0=u0, tv=tv, T=T, kn=kn, method=method, seed=seed), open(os.path.join(out, "params.json"), "w"), indent=1)
print("N=%d phi=%.4f u0=%.3e m/s tv=%.3e s kn=%.3e" % (len(pts), len(pts)*math.pi*dP**3/6/(L*L*H), u0, tv, kn))
