#!/usr/bin/env python3
"""Solute test T4: an isothermal water drop (R0 25 um, octant, symmetry
planes x, y, z = 0) evaporating into still dry gas (outlet Yv = 0) at
368 K, no latent heat: d2-law drying (kappa ~ 3.5e-7 m2/s, drying time
~7 ms). The solute Peclet number Pe = kappa/(8 D) sets the surface
enrichment E = w_s/w_mean (Vehring et al. 2007: 1 + Pe/5 + Pe^2/525
at steady state); with precipitation the crust onset time follows
t/t_d = 1 - (E w0/wSat)^(2/3). Reference: soluteRef1d.spherical with the
run's R(t).

Usage: mkdrop.py <out> [cpr=5] [T=368.15] [endTime=0.004] [nProcs=1]
       [decomp="simple (1 1 3)"] [solver=inc|comp] solute keys (D=... w0=...)
       nosolute=1: no solute module
Run: <out>/Allrun (host; uses /root/dem/of.sh)."""
import json, os, shutil, subprocess, sys
out = os.path.abspath(sys.argv[1])
opt = dict(a.split("=", 1) for a in sys.argv[2:])
solver = opt.pop("solver", "inc")
cpr = int(opt.pop("cpr", 5)); T = float(opt.pop("T", 368.15))
endTime = float(opt.pop("endTime", 0.004))
nProcs = int(opt.pop("nProcs", 1)); decomp = opt.pop("decomp", "simple (1 1 3)")
wI = float(opt.pop("writeInterval", endTime/8))
nosolute = opt.pop("nosolute", "0") == "1"
here = os.path.dirname(os.path.abspath(__file__))
evap = os.path.join(here, "..", "..", "tools", "evap")
P = dict(rhoL=998.0, muL=1e-3, rhoG=1.18, TL=T, TG=T, Yinf=0.0, sigma=0.072,
         R=25e-6, L=2.5e-3, cpr=cpr, nGrade=25, endTime=endTime, dt=float(opt.pop("dt", 1e-6)),
         writeInterval=wI, maxCo=0.3, adjust=True, g=0.0,
         YoutletFixed=True, ToutletFixed=True, nProcs=nProcs, decomp=decomp,
         evap=dict(evaporation="true", latentHeat="false", solveEnergy="false",
                   D0=2.6e-5, nD=0))
for p in (out + "_src", out):
    if os.path.exists(p): shutil.rmtree(p)
tgt = out + "_src" if solver == "inc" else out
subprocess.check_call([sys.executable, os.path.join(evap, "mkcase.py"), tgt,
                       "--geom", "drop3D", "--json", json.dumps(P)], stdout=subprocess.DEVNULL)
if solver == "inc":
    subprocess.check_call([sys.executable, os.path.join(evap, "to_incompressible.py"),
                           out + "_src", out], stdout=subprocess.DEVNULL)
    shutil.rmtree(out + "_src")
    H_ = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
    open(os.path.join(out, "constant/kinematicCloudPositions"), "w").write(
        H_ % ("vectorField", "kinematicCloudPositions") + "(\n)\n")
    with open(os.path.join(out, "constant/resolvedCouplingProperties"), "a") as f:
        f.write("capillaryDtCoeff 1;\n")
if not nosolute:
    subprocess.check_call([sys.executable, os.path.join(here, "addSolute.py"), out]
                          + ["%s=%s" % kv for kv in opt.items()])
json.dump(dict(R0=P["R"], cpr=cpr, T=T, solver=solver, solute=opt, octant=True),
          open(os.path.join(out, "drop.json"), "w"), indent=1)
ar = open(os.path.join(out, "Allrun")).read()
ar = ar.replace("/dem/runs/%s " % os.path.basename(out), out.replace("/root/dem", "/dem") + " ")
ar = ar.replace("/dem/runs/$(basename $PWD) ", out.replace("/root/dem", "/dem") + " ")
open(os.path.join(out, "Allrun"), "w").write(ar)
