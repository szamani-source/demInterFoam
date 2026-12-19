#!/usr/bin/env python3
"""Test 2 of the crowded-particle comparison: 50 um water drop holding 3 um
silica particles, drying in 150 C still air (octant, symmetry planes).

Usage: mkcase.py <base> <out> [method=dem] [phi=0.1] [F=50] [seed=1] key=val...
  base   : evaporating-drop octant case without particles (wet-bulb case
           made with tools/evap/mkcase.py + to_incompressible.py)
  method : dem | cg<l> (coarse-grained parcels) | mppic<l> (parcels, packing
           stress instead of contacts)
  F      : drying acceleration (accel=rho, default): liquid density / F,
           liquid viscosity kept. Real drying of this drop takes ~0.25 s;
           F = 50 brings the shell stage into a few ms. Capillary number of
           the receding surface stays ~1e-4, particle Stokes number << 1.
           accel=diff scales vapour diffusivity and gas conductivity instead
           (unstable above F ~ 10).
  domain : octant (default; symmetry planes x, y, z = 0) or quarterX (drop in
           a stream along x, tools/evap/mkcase.py --geom stream3D base:
           symmetry planes y = 0 and z = 0, particles on both sides of x = 0)
  rhoP   : particle density (2200). In a held drop (holdDrop mode force) the
           holding acceleration makes particles sediment; with the F-scaled
           liquid density the excess density is ~F times too large, so
           rhoP = liquid density (neutrally buoyant) isolates other effects.
Options: liquidSink (sharp), contactAngle (deg, 30), endTime (s, 0.004), overlap (0.01),
         sigma (0.072), kp (1: kernelPhaseWeighting),
         marangoni (0: off; 1: sigma(T) of water with Marangoni stress at real strength
                (sigmaTScale 1; sigmaTScale=F scales dsigma/dT by F, which with the
                F-scaled sigma makes Marangoni stress ~F*0.072/sigma times too strong
                against capillarity and tore the 10 cells/R drop apart),
                normalForce reference, liquidDepth 1 + nSmooth 8 (quietest at 5 cells
                per radius), stress ramped in from marangoniStart 1.5e-4 s over
                marangoniRamp 1e-4 s, net Marangoni force removed (F-scaled
                migration force is ~F times too strong vs drag); off: same file
                with the stress off),
         crust (0: off; 1: constant/crustProperties, coverage criterion,
                diffusionExponent 1.5, residualEvaporation and
                conserveLiquidVolumeFluidFraction on)
  M2 options (milestone M2, all 0 = off):
         heat (particle temperature, silica cp 730 k 1.4), cdrag (drag inside the DEM
         sub-steps), lub (lubrication), vdw (van der Waals, Hamaker 0.8e-20 water /
         6.5e-20 air), dlvo (double layer, Debye 10 nm, 50 mV), bridge (liquid bridges,
         case sigma, 30 deg, 1% volume), brown (Brownian force); m2=1 switches all on.
"""
import json, math, os, re, shutil, sys
import numpy as np

base, out = sys.argv[1], sys.argv[2]
pos = [a for a in sys.argv[3:] if "=" not in a]
opt = dict(a.split("=", 1) for a in sys.argv[3:] if "=" in a)
method = pos[0] if len(pos) > 0 else "dem"
phi0 = float(pos[1]) if len(pos) > 1 else 0.1
F = float(pos[2]) if len(pos) > 2 else 50.0
seed = int(pos[3]) if len(pos) > 3 else 1
theta = float(opt.get("contactAngle", 30))
endTime = float(opt.get("endTime", 0.004))
overlap = float(opt.get("overlap", 0.01))
sigma = float(opt.get("sigma", 0.072))

P = json.load(open(os.path.join(base, "params.json")))
R0 = P["R"]
d = 3e-6
rhoP = float(opt.get("rhoP", 2200.0))
domain = opt.get("domain", "octant")
lCG = float(method[2:]) if method.startswith("cg") else \
      float(method[5:]) if method.startswith("mppic") else 1.0
dP = d*lCG

if os.path.exists(out):
    shutil.rmtree(out)
os.makedirs(out)
for f in ["0.orig", "constant", "system", "Allpre", "params.json"]:
    src = os.path.join(base, f)
    (shutil.copytree if os.path.isdir(src) else shutil.copy)(src, os.path.join(out, f))
for f in os.listdir(os.path.join(out, "constant")):
    if f.startswith("kinematicCloud"):
        os.remove(os.path.join(out, "constant", f))

def sub(rel, pat, rep, flags=re.M):
    p = os.path.join(out, rel)
    s = open(p).read()
    s2, n = re.subn(pat, rep, s, flags=flags)
    if n == 0:
        raise SystemExit("no match for %s in %s" % (pat, rel))
    open(p, "w").write(s2)

# Physical properties and acceleration
sub("constant/transportProperties", r"^sigma .*;", "sigma %g;" % sigma)
ev = open(os.path.join(out, "constant/evaporationProperties")).read()
D0 = float(re.search(r"^D0 ([^;]*);", ev, re.M).group(1))
kG = float(re.search(r"kGas ([^;]*);", ev).group(1))
accel = opt.get("accel", "rho")
if accel == "diff":
    # unstable above F ~ 10: the explicit interface coupling needs
    # D dt/h^2 < ~1
    sub("constant/evaporationProperties", r"^D0 [^;]*;", "D0 %g;" % (D0*F))
    sub("constant/evaporationProperties", r"kGas [^;]*;", "kGas %g;" % (kG*F))
else:
    # liquid density / F, viscosity kept: the same evaporated mass flux
    # shrinks the drop F times faster; Re, Ca, particle Stokes number stay
    # << 1, so the particle kinematics relative to the surface are kept
    tp = open(os.path.join(out, "constant/transportProperties")).read()
    m = re.search(r"water \{[^}]*nu ([^;]*); rho ([^;]*);", tp)
    nuL, rhoL = float(m.group(1)), float(m.group(2))
    sub("constant/transportProperties", r"(water \{[^}]*)nu [^;]*; rho [^;]*;",
        r"\g<1>nu %.10g; rho %.10g;" % (nuL*F, rhoL/F))
# Liquid sink: sharp (default here). With the smeared Hardt-Wondra sink the
# liquid inside this 5-cells-per-radius drop flows inward faster than the
# surface recedes (no particles needed), so particles are carried along
# instead of being caught by the surface; the sharp sink leaves the liquid
# at rest with the same evaporation rate
with open(os.path.join(out, "constant/evaporationProperties"), "a") as fe:
    fe.write("liquidSink %s;\n" % opt.get("liquidSink", "sharp"))
sub("system/controlDict", r"endTime [^;]*;", "endTime %g;" % endTime)
sub("system/controlDict", r"writeInterval [^;]*;", "writeInterval %g;" % (endTime/16))
fs = open(os.path.join(out, "system/fvSchemes")).read()
if "alphaRhoPhic" not in fs:
    sub("system/fvSchemes", r"^(\s*)div\(rhoPhi,U\)(.*)$", r"\1div(rhoPhi,U)\2\n\1div(alphaRhoPhic,U)\2")

# Particles: random non-overlapping in the octant drop (mirror images kept
# apart too, so the full drop would be non-overlapping)
rng = np.random.default_rng(seed)
Nfull = phi0*(R0/(dP/2))**3
N = int(round(Nfull/(4 if domain == "quarterX" else 8)))
pts = []
rmax = R0 - 0.6*dP
tries = 0
while len(pts) < N and tries < 2000000:
    tries += 1
    p = rng.uniform(0, rmax, 3)
    if domain == "quarterX":
        p[0] = rng.uniform(-rmax, rmax)
        lowSide = np.any(p[1:] < 0.5*dP*1.02)
    else:
        lowSide = np.any(p < 0.5*dP*1.02)
    if np.linalg.norm(p) > rmax or lowSide:
        continue
    if pts and np.min(np.linalg.norm(np.array(pts) - p, axis=1)) < dP*1.02:
        continue
    pts.append(p)
if len(pts) < N:
    raise SystemExit("placed only %d of %d particles" % (len(pts), N))

w = lambda rel, s: open(os.path.join(out, rel), "w").write(s)
w("constant/kinematicCloudPositions",
  "FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n"
  + "\n".join("(%.9e %.9e %.9e)" % tuple(p) for p in pts) + "\n)\n")

# Contacts: overlap*d under the capillary load sigma*d
mP = rhoP*math.pi/6*dP**3
kn = sigma*dP/(overlap*dP)
pc = "\n    particleContacts         false;" if method.startswith("mppic") else ""
w("constant/kinematicCloudProperties", """FoamFile { version 2.0; format ascii; class dictionary; object kinematicCloudProperties; }
solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 %g; youngsModulus 1e8; poissonsRatio 0.35; }
subModels
{
    particleForces {}
    injectionModels
    {
        model1
        {
            type manualInjection; massTotal 0; parcelBasisType fixed; nParticle 1; SOI 0;
            positionsFile "kinematicCloudPositions"; U0 (0 0 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value %g; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0; mu 0; }
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel sphereContact;
    sphereContactCoeffs
    {%s
        kn                       %g;
        e                        0.1;
        mu                       0.3;
        collisionResolutionSteps 20;
        contactPatches           ();
    }
}
cloudFunctions {}
""" % (rhoP, dP, pc, kn))

s = """FoamFile { version 2.0; format ascii; class dictionary; object resolvedCouplingProperties; }
// Demonstrated demInterFoam surface-tension setup
surfaceForce potential; faceFraction geometric; nMuSmooth 0; curvature paraboloid;
correctNormal false; contactLineForce false; contactGhost true;
nSample 5; nExtrapolation 2; projection true; maxParticleCo 0.2; extrapolation fujita; nPseudo 30;
conserveLiquidVolume true;
// Point particles
unresolved true; dragCd CliftGauvin; implicitAddedMass true; implicitDrag true;
particleDensities (%g);
unresolvedCapillary true; contactAngle %g; capillaryReactionMassWeighted true;
kernelPhaseWeighting %s;
capillaryDtCoeff 1;
infoParticles -1;
""" % (rhoP, theta, "true" if opt.get("kp", "1") == "1" else "false")
if lCG != 1:
    s += "coarseGrainRatio %g;\n" % lCG
if method.startswith("mppic"):
    # stress scale from the capillary pressure 2 sigma/R0 at theta ~ 0.59
    Ps = 2*sigma/R0*0.01/0.59**3
    s += "packingStress true;\npackPs %g;\npackBeta 3;\npackThetaCp 0.6;\npackEps 0.01;\n" % Ps
s += "// drying-drop method: %s\n" % method
w("constant/resolvedCouplingProperties", s)

if opt.get("crust", "0") == "1":
    w("constant/crustProperties",
      "FoamFile { version 2.0; format ascii; class dictionary; object crustProperties; }\n"
      "criterion coverage;\ncoverageLock 0.8;\nzLock 3;\ncontactTol 0.02;\nnLockSteps 5;\n"
      "centre (0 0 0);\ndiffusionExponent 1.5;\nwriteInterval 10;\n")
    with open(os.path.join(out, "constant/evaporationProperties"), "a") as fe:
        fe.write("residualEvaporation true;\n")
    with open(os.path.join(out, "constant/resolvedCouplingProperties"), "a") as fr:
        fr.write("conserveLiquidVolumeFluidFraction true;\n")
# Marangoni stress (constant/surfaceTensionProperties). sigma(T) of water
# (IAPWS) scaled by F: keeps the Marangoni number and the ratio of Marangoni
# speed to surface recession speed of the real drop. normalForce reference:
# the lowered case sigma would otherwise vary ~F*0.072/sigma0 times too much.
# 0: no file (bit-identical to v0.4.0); 1: stress on; off: sigma(T) file with
# the stress switched off (same smoothing, for on/off pairs).
mar = opt.get("marangoni", "0")
if mar in ("1", "off"):
    w("constant/surfaceTensionProperties",
      "FoamFile { version 2.0; format ascii; class dictionary; object surfaceTensionProperties; }\n"
      "model water;\nT0 %g;\nsigmaTScale %g;\nnormalForce reference;\nmarangoni %s;\n"
      "surfaceTemperature liquid;\nliquidDepth %s;\nnSmooth %s;\nmarangoniStart %s;\nmarangoniRamp %s;\n"
      "marangoniNetForce %s;\n"
      % (P["TL"], float(opt.get("sigmaTScale", "1")), "true" if mar == "1" else "false", opt.get("liquidDepth", "1"),
         opt.get("nSmooth", "8"), opt.get("marangoniStart", "1.5e-4"), opt.get("marangoniRamp", "1e-4"),
         opt.get("marangoniNetForce", "remove")))

m2 = opt.get("m2", "0") == "1"
on = lambda k: opt.get(k, "1" if m2 else "0") == "1"
if on("heat"):
    w("constant/particleHeatProperties",
      "FoamFile { version 2.0; format ascii; class dictionary; object particleHeatProperties; }\n"
      "cpParticle 730;\nkParticle 1.4;\nT0 -1;\nnusselt ranzMarshall;\nhistory true;\n")
with open(os.path.join(out, "constant/resolvedCouplingProperties"), "a") as fr:
    if on("cdrag"):
        fr.write("contactDrag true;\n")
    if on("brown"):
        fr.write("brownianMotion true;\nbrownianTemperature 309.5;\nbrownianSeed %d;\n" % seed)
lf = ""
muL = P["muL"]
if on("lub"):
    lf += "            lubrication true; muLiquid %g; lubricationMinGap 0.01; lubricationCutoff 0.5;\n" % muL
if on("vdw"):
    lf += "            vanDerWaals true; hamakerLiquid 0.8e-20; hamakerGas 6.5e-20; vdwMinGap 4e-10; vdwCutoff 1;\n"
if on("dlvo"):
    lf += "            doubleLayer true; debyeLength 1e-8; surfacePotential 0.05; relativePermittivity 78.5;\n"
if on("bridge"):
    lf += "            liquidBridge true; sigma %g; bridgeContactAngle %g; bridgeVolume 0.01; bridgeAlphaMin 1e-3;\n" % (sigma, theta)
if lf:
    sub("constant/kinematicCloudProperties", r"contactPatches           \(\);",
        "contactPatches           ();\n        liquidForces\n        {\n            alphaField alpha.water;\n" + lf + "        }")

w("Allrun", """#!/bin/sh
cd ${0%%/*} || exit 1
/root/dem/of.sh "cd /dem/runs/dd/%s && ./Allpre"
python3 /home/user/deminterfoam/tools/evap/initT.py .
/root/dem/of.sh "cd /dem/runs/dd/%s && demInterFoam > log.demInterFoam 2>&1"
""" % (os.path.basename(out), os.path.basename(out)))
os.chmod(os.path.join(out, "Allrun"), 0o755)
P.update(dict(method=method, phi0=phi0, F=F, seed=seed, N=len(pts), dP=dP, lCG=lCG,
              domain=domain, rhoP=rhoP,
              contactAngle=theta, sigma=sigma, kn=kn, endTime=endTime))
json.dump(P, open(os.path.join(out, "params.json"), "w"), indent=1)
print("N=%d (full drop %.0f) dP=%.1f um kn=%.3g contact time %.2g s" %
      (len(pts), Nfull, dP*1e6, kn, math.pi*math.sqrt(mP/2/kn)))
