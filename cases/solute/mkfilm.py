#!/usr/bin/env python3
"""Solute test T1: a liquid film on a wall evaporating isothermally into a
short gas column (outlet held at Yv = 0, as cases/recedingSurface without
the particle). The liquid stays at rest while its surface recedes, so the
dissolved solute is left behind and piles up under the surface. Reference:
1D moving-boundary diffusion driven by the measured recession (ref1d.py).

Film: periodic nyz x nyz cross-section (cyclic), liquid x < 0 (H, default
30 um), gas column Lgas (6 um), cell size h (1.5 um), T = 368 K, no latent
heat; surface recedes at ~ rho_g D Ysat/(rho_l L_gas), a few mm/s.

Usage: mkfilm.py <out> [solver=inc|comp] [h=1.5e-6] [nyz=2] [H=30e-6]
       [Lgas=6e-6] [T=368.15] [endTime=0.003] [nProcs=1] [decomp="simple (1 2 1)"]
       [preserveCyclic=0] [writeInterval=endTime/6] solute keys (D=... w0=...
       activity=... precipitation=...; nosolute=1 for none)
Run: <out>/Allrun (host; uses /root/dem/of.sh)."""
import json, os, shutil, subprocess, sys
out = os.path.abspath(sys.argv[1])
opt = dict(a.split("=", 1) for a in sys.argv[2:])
solver = opt.pop("solver", "inc")
h = float(opt.pop("h", 1.5e-6)); nyz = int(opt.pop("nyz", 2))
H = float(opt.pop("H", 30e-6)); Lgas = float(opt.pop("Lgas", 6e-6))
T = float(opt.pop("T", 368.15)); endTime = float(opt.pop("endTime", 0.003))
nProcs = int(opt.pop("nProcs", 1)); decomp = opt.pop("decomp", "simple (1 2 1)")
preserve = opt.pop("preserveCyclic", "0") == "1"
wI = float(opt.pop("writeInterval", endTime/6))
nosolute = opt.pop("nosolute", "0") == "1"
here = os.path.dirname(os.path.abspath(__file__))
evap = os.path.join(here, "..", "..", "tools", "evap")
x0 = -H; x1 = Lgas; n = int(round((x1 - x0)/h))
P = dict(rhoL=998.0, muL=1e-3, rhoG=1.18, TL=T, TG=T, Yinf=0.0, sigma=0.072,
         x0=x0, x1=x1, xi=0.0, n=n, nyz=nyz, endTime=endTime, dt=1e-7,
         writeInterval=wI, maxCo=0.3, adjust=True, g=0.0,
         YoutletFixed=True, ToutletFixed=True, recon="plicRDFperiodic",
         nProcs=nProcs, decomp=decomp, preserveCyclic=preserve,
         evap=dict(evaporation="true", latentHeat="false", solveEnergy="false",
                   D0=2.6e-5, nD=0))
for p in (out + "_src", out):
    if os.path.exists(p): shutil.rmtree(p)
if solver == "inc":
    subprocess.check_call([sys.executable, os.path.join(evap, "mkcase.py"), out + "_src",
                           "--geom", "film3D", "--json", json.dumps(P)], stdout=subprocess.DEVNULL)
    subprocess.check_call([sys.executable, os.path.join(evap, "to_incompressible.py"),
                           out + "_src", out], stdout=subprocess.DEVNULL)
    shutil.rmtree(out + "_src")
    H_ = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
    open(os.path.join(out, "constant/kinematicCloudPositions"), "w").write(
        H_ % ("vectorField", "kinematicCloudPositions") + "(\n)\n")
else:
    subprocess.check_call([sys.executable, os.path.join(evap, "mkcase.py"), out,
                           "--geom", "film3D", "--json", json.dumps(P)], stdout=subprocess.DEVNULL)
if not nosolute:
    subprocess.check_call([sys.executable, os.path.join(here, "addSolute.py"), out]
                          + ["%s=%s" % kv for kv in opt.items()])
json.dump(dict(h=h, nyz=nyz, H=H, Lgas=Lgas, T=T, solver=solver, solute=opt,
               A=(nyz*h)**2, x0=x0), open(os.path.join(out, "film.json"), "w"), indent=1)
ar = open(os.path.join(out, "Allrun")).read()
ar = ar.replace("/dem/runs/%s " % os.path.basename(out), out.replace("/root/dem", "/dem") + " ")
ar = ar.replace("/dem/runs/$(basename $PWD) ", out.replace("/root/dem", "/dem") + " ")
open(os.path.join(out, "Allrun"), "w").write(ar)
