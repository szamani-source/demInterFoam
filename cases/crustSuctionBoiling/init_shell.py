#!/usr/bin/env python3
"""Lay down a crust shell (sCrust, cS) and optionally set the liquid
temperature in time 0 of a mktest.py case (run in the case directory after
Allprep). Patch types: constraint types copied from the mesh, zeroGradient
elsewhere (as the suspension module creates them)."""
import json, re, sys
import numpy as np
sys.path.insert(0, "/home/user/deminterfoam/tools/evap")
from foamio import read_field
P = json.load(open("params.json")); I = json.load(open("init.json"))
R = P["R"]
C = read_field("post/C")
alpha = read_field("0/alpha.water")
r = np.linalg.norm(C, axis=1)
n = len(r)
bnd = open("constant/polyMesh/boundary").read()
patches = re.findall(r"\n\s*(\w+)\s*\{\s*type\s+(\w+);", bnd)
constraint = {"symmetryPlane", "symmetry", "empty", "cyclic", "wedge", "processor"}

def write(name, vals):
    s = ("FoamFile { version 2.0; format ascii; class volScalarField; object %s; }\n"
         "dimensions [0 0 0 0 0 0 0];\ninternalField nonuniform List<scalar> %d\n(\n" % (name, n)
         + "\n".join("%.10g" % v for v in vals) + "\n);\nboundaryField\n{\n")
    for p, t in patches:
        s += "    %s { type %s; }\n" % (p, t if t in constraint else "zeroGradient")
    open("0/" + name, "w").write(s + "}\n")

if I["shell"] > 0:
    crust = (alpha >= 0.5) & (r >= I["shell"]*R)
    sC = np.where(crust, alpha*I["sShell"], 0.0)
    cS = np.where(crust, 0.0, np.where(alpha > 1e-3, I["cCore"], 0.0))
    write("sCrust", sC); write("cS", cS)
    print("shell: %d crust cells, %d core cells" % (crust.sum(), ((alpha >= 0.5) & ~crust).sum()))
if I.get("Tliquid"):
    s = open("0/T").read()
    T = read_field("0/T")
    if isinstance(T, tuple):
        T = np.full(n, T[1])
    T = np.where((alpha > 0.5) & (r < I.get("Tradius", 1.0)*R), I["Tliquid"], T)
    i = s.index("internalField"); j = s.index("boundaryField")
    s = s[:i] + "internalField nonuniform List<scalar> %d\n(\n" % n + "\n".join("%.8g" % v for v in T) + "\n);\n" + s[j:]
    open("0/T", "w").write(s)
    print("liquid T set to", I["Tliquid"])
