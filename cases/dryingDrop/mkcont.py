#!/usr/bin/env python3
"""Continuum ("sticky fluid") version of a drying-drop case made by
mkcase.py: same drop, same scaling, no particles; the solids are the volume
fraction field cS of the suspension module (libdemModules), carried with the
liquid, concentrated by evaporation and held below cMax by a packing
diffusivity. No settling (u0 = 0, still drop).

Usage: mkcont.py <particle case from mkcase.py> <out> [cMax=0.6] [D0=1e-9]
       [beta=3] [viscosity=true] [muCap=1e3] [crust=0|1]
crust=1: continuum crust (locking) option of the suspension module; any
point-particle crust file of the source case is removed either way."""
import json, os, re, shutil, sys
src, out = sys.argv[1], sys.argv[2]
opt = dict(a.split("=", 1) for a in sys.argv[3:])
P = json.load(open(os.path.join(src, "params.json")))
if os.path.exists(out):
    shutil.rmtree(out)
os.makedirs(out)
for f in ["0.orig", "constant", "system", "Allpre", "Allrun", "params.json"]:
    s = os.path.join(src, f)
    (shutil.copytree if os.path.isdir(s) else shutil.copy)(s, os.path.join(out, f))
# the solver always builds the cloud: keep its dictionary, no parcels
open(os.path.join(out, "constant/kinematicCloudPositions"), "w").write(
    "FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n)\n")

def sub(rel, pat, rep):
    p = os.path.join(out, rel); s = open(p).read()
    s2, n = re.subn(pat, rep, s, flags=re.M)
    if n == 0:
        raise SystemExit("no match for %s in %s" % (pat, rel))
    open(p, "w").write(s2)

pc = os.path.join(out, "constant/crustProperties")
if os.path.exists(pc):
    os.remove(pc)
rc = open(os.path.join(src, "constant/resolvedCouplingProperties")).read()
rc = rc.split("// Point particles")[0] + "unresolved false;\ncapillaryDtCoeff 1;\n"
open(os.path.join(out, "constant/resolvedCouplingProperties"), "w").write(rc)
visc = opt.get("viscosity", "true")
open(os.path.join(out, "constant/suspensionProperties"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object suspensionProperties; }\n"
    "cMax %s;\nc0 %g;\nu0 (0 0 0);\nnRZ 4.48;\nD0 %s;\nbeta %s;\npackEps 0.01;\n"
    "viscosity %s;\nmuCap %s;\n"
    % (opt.get("cMax", "0.6"), P["phi0"], opt.get("D0", "1e-9"), opt.get("beta", "3"),
       visc, opt.get("muCap", "1e3"))
    + ("crust true;\ncLock 0.95;\ndCrust %g;\ndarcy true;\ndiffusionExponent 1.5;\n" % P["dP"]
       if opt.get("crust", "0") == "1" else ""))
sub("system/fvSchemes", r"(divSchemes\s*\{)",
    r"\1\n    div(phiLS,cS) Gauss upwind;\n    div(phiSettle,cS) Gauss upwind;")
sub("system/fvSchemes", r"(laplacianSchemes\s*\{)",
    r"\1\n    laplacian(Df,cS) Gauss linear corrected;\n    laplacian(muSuspension,U) Gauss linear corrected;")
sub("system/fvSolution", r"(solvers\s*\{)",
    r"\1\n    cS { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }")
if visc == "true":
    # see hinderedSettling/mkcont.py: one-outer PISO + momentum predictor is
    # unstable with the suspension viscosity
    sub("system/fvSolution", r"momentumPredictor\s+\w+", "momentumPredictor no")
sub("system/controlDict", r"writeFormat\s+\w+;", "writeFormat ascii;")
name = os.path.basename(os.path.normpath(out))
s = open(os.path.join(out, "Allrun")).read()
s = re.sub(r"/dem/runs/dd/[^ &\"]+", "/dem/runs/dd/" + name, s)
open(os.path.join(out, "Allrun"), "w").write(s)
P.update(method="cont", N=0, cMax=float(opt.get("cMax", 0.6)), D0=float(opt.get("D0", 1e-9)),
         viscosity=visc)
json.dump(P, open(os.path.join(out, "params.json"), "w"), indent=1)
print("continuum drying drop, c0 %g" % P["phi0"])
