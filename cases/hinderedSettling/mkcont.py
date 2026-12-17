#!/usr/bin/env python3
"""Continuum ("sticky fluid") version of a hindered-settling case made by
mkcase.py: no particles, solids fraction field cS (suspension module of
libdemModules) with Richardson-Zaki settling and packing pressure.

Usage: mkcont.py <template case> <out> [nRZ=4.48] [cMax=0.6] [D0=1e-7]
       [viscosity=true]"""
import json, os, re, shutil, sys
src, out = sys.argv[1], sys.argv[2]
opt = dict(a.split("=", 1) for a in sys.argv[3:])
P = json.load(open(os.path.join(src, "params.json")))
if os.path.exists(out):
    shutil.rmtree(out)
os.makedirs(out)
for f in ["0.orig", "constant", "system", "Allrun"]:
    s = os.path.join(src, f)
    (shutil.copytree if os.path.isdir(s) else shutil.copy)(s, os.path.join(out, f))
for f in os.listdir(os.path.join(out, "constant")):
    if f.startswith("kinematicCloudPositions"):
        open(os.path.join(out, "constant", f), "w").write(
            "FoamFile { version 2.0; format ascii; class vectorField; object kinematicCloudPositions; }\n(\n)\n")
rc = os.path.join(out, "constant/resolvedCouplingProperties")
s = open(rc).read()
s = re.sub(r"^unresolved\s+true;", "unresolved false;", s, flags=re.M)
open(rc, "w").write(s)
g = json.load(open(os.path.join(src, "params.json"))).get("gScale", None)
u0 = P["u0"]
open(os.path.join(out, "constant/suspensionProperties"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object suspensionProperties; }\n"
    "cMax %s;\nc0 %g;\nu0 (0 0 %g);\nnRZ %s;\nD0 %s;\nbeta 3;\npackEps 0.01;\nviscosity %s;\n"
    % (opt.get("cMax", "0.6"), P["phi"], -u0, opt.get("nRZ", "4.48"), opt.get("D0", "1e-7"),
       opt.get("viscosity", "true")))
fs = os.path.join(out, "system/fvSchemes"); s = open(fs).read()
s = re.sub(r"(divSchemes\s*\{)", r"\1\n    div(phiLS,cS) Gauss upwind;\n    div(phiSettle,cS) Gauss upwind;", s, count=1)
s = re.sub(r"(laplacianSchemes\s*\{)", r"\1\n    laplacian(Df,cS) Gauss linear corrected;\n    laplacian(muSuspension,U) Gauss linear corrected;", s, count=1)
open(fs, "w").write(s)
fv = os.path.join(out, "system/fvSolution"); s = open(fv).read()
s = re.sub(r"(solvers\s*\{)", r"\1\n    cS { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }", s, count=1)
if opt.get("viscosity", "true") == "true":
    # the suspension viscosity (up to muCap x liquid) makes the one-outer-
    # iteration PISO split unstable once the bed packs (U grows from 1e-16
    # to 0.08 m/s); without the momentum predictor, or with nOuter 3, it stays
    # at round-off and the bed is unchanged
    s = re.sub(r"momentumPredictor\s+yes", "momentumPredictor no", s)
open(fv, "w").write(s)
cd = os.path.join(out, "system/controlDict"); s = open(cd).read()
s = re.sub(r"writeFormat\s+\w+;", "writeFormat ascii;", s)
open(cd, "w").write(s)
P.update(method="cont", nRZ=float(opt.get("nRZ", 4.48)), cMax=float(opt.get("cMax", 0.6)))
json.dump(P, open(os.path.join(out, "params.json"), "w"), indent=1)
print("u0 %.4g m/s" % u0)
