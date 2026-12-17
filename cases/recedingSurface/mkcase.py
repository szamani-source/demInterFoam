#!/usr/bin/env python3
"""Capture check (Sia, 2026-12-16): one 3 um point particle under a flat
water surface that recedes by evaporation. The liquid stays at rest and the
surface moves through it, as in a drying drop. Gravity off: only drag and
the sub-cell capillary force act on the particle.

Expected: the particle is left alone until the surface reaches it, then rides
with the surface, its centre R cos(theta) below it (zero of
2 pi R sigma sin(phi) sin(phi + theta)), plus a small lag where the restoring
capillary force balances the drag.

Film: periodic 18 x 18 um cross-section, liquid x < 0 (30 um), gas column
Lgas (6 um) to an outlet held at Y = 0; isothermal (T = 368 K, no latent
heat), so the surface recedes at ~ rho_g D Ysat / (rho_l L_gas), a few mm/s
(capillary number ~1e-4).

Usage: mkcase.py <out> [theta=30] [sigma=0.072] [rhoScale=1] [h=1.5e-6]
       [x0p=-2.5e-6] [kp=1] [endTime=0.0015] [T=368.15] [Lgas=6e-6]
Run: <out>/Allrun (host; uses /root/dem/of.sh)."""
import json, os, shutil, subprocess, sys
out = os.path.abspath(sys.argv[1])
opt = dict(a.split("=", 1) for a in sys.argv[2:])
theta = float(opt.get("theta", 30)); sigma = float(opt.get("sigma", 0.072))
rs = float(opt.get("rhoScale", 1)); h = float(opt.get("h", 1.5e-6))
x0p = float(opt.get("x0p", -2.5e-6)); kp = opt.get("kp", "1") == "1"
endTime = float(opt.get("endTime", 0.0015))
d = 3e-6; T = float(opt.get("T", 368.15))
evap = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap")
nyz = int(round(18e-6/h)); x0 = -30e-6; x1 = float(opt.get("Lgas", 6e-6)); n = int(round((x1 - x0)/h))
P = dict(rhoL=998.0/rs, muL=1e-3, rhoG=1.18, TL=T, TG=T, Yinf=0.0, sigma=sigma,
         x0=x0, x1=x1, xi=0.0, n=n, nyz=nyz, endTime=endTime, dt=1e-6,
         writeInterval=endTime/12, maxCo=0.3, adjust=True, g=0.0,
         YoutletFixed=True, ToutletFixed=True, recon="plicRDFperiodic",
         evap=dict(evaporation="true", latentHeat="false", solveEnergy="false",
                   D0=2.6e-5, nD=0))
tmp = out + "_src"
for p in (tmp, out):
    if os.path.exists(p): shutil.rmtree(p)
subprocess.check_call([sys.executable, os.path.join(evap, "mkcase.py"), tmp,
                       "--geom", "film3D", "--json", json.dumps(P)], stdout=subprocess.DEVNULL)
subprocess.check_call([sys.executable, os.path.join(evap, "to_incompressible.py"), tmp, out],
                      stdout=subprocess.DEVNULL)
shutil.rmtree(tmp)
def w(rel, s): open(os.path.join(out, rel), "w").write(s)
H = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
L = nyz*h
w("constant/kinematicCloudPositions", H % ("vectorField", "kinematicCloudPositions")
  + "(\n(%g %g %g)\n)\n" % (x0p, L/2, L/2))
w("constant/kinematicCloudProperties", H % ("dictionary", "kinematicCloudProperties") + """
solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 2200; youngsModulus 1e8; poissonsRatio 0.35; }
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
    sphereContactCoeffs { kn 1; e 0.1; mu 0.3; collisionResolutionSteps 20; contactPatches (); }
}
cloudFunctions {}
""" % d)
w("constant/resolvedCouplingProperties", H % ("dictionary", "resolvedCouplingProperties") + """
surfaceForce potential; faceFraction geometric; nMuSmooth 0; curvature paraboloid;
correctNormal false; contactLineForce false; contactGhost true;
nSample 5; nExtrapolation 2; projection true; maxParticleCo 0.2; extrapolation fujita; nPseudo 30;
conserveLiquidVolume true;
unresolved true; dragCd CliftGauvin; implicitAddedMass true; implicitDrag true;
particleDensities (2200);
unresolvedCapillary true; contactAngle %g; capillaryReactionMassWeighted true;
kernelPhaseWeighting %s;
capillaryDtCoeff 1;
infoParticles -1;
""" % (theta, "true" if kp else "false"))
fs = open(os.path.join(out, "system/fvSchemes")).read()
if "alphaRhoPhic" not in fs:
    fs = fs.replace("div(rhoPhi,U)", "div(alphaRhoPhic,U) Gauss linearUpwindV grad(U);\n    div(rhoPhi,U)", 1)
    w("system/fvSchemes", fs)
json.dump(dict(theta=theta, sigma=sigma, rhoScale=rs, h=h, d=d, x0p=x0p, kp=kp, T=T,
               endTime=endTime, L=L), open(os.path.join(out, "rs.json"), "w"), indent=1)
ar = open(os.path.join(out, "Allrun")).read()
ar = ar.replace("/dem/runs/%s " % os.path.basename(out), out.replace("/root/dem", "/dem") + " ")
w("Allrun", ar)
