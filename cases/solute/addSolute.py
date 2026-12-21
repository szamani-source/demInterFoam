#!/usr/bin/env python3
"""Switch the solute (dissolved solids) module on in an existing demInterFoam
or compressibleDemInterFoam case: writes constant/soluteProperties and adds
the solute schemes and solver.

Usage: addSolute.py <case> key=value ...   (keys of soluteProperties, e.g.
       D=1e-9 w0=0.05 activity=raoult vantHoff=2 precipitation=true wSat=0.264)
       upwind=1: first-order upwind convection of w (default: vanLeer)
"""
import os, re, sys
case = sys.argv[1]
opt = dict(a.split("=", 1) for a in sys.argv[2:])
upwind = opt.pop("upwind", "0") == "1"
keys = dict(D="1e-9", w0="0.05")
keys.update(opt)
body = "".join("%s %s;\n" % (k, v) for k, v in keys.items())
open(os.path.join(case, "constant/soluteProperties"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object soluteProperties; }\n"
    + body)

def sub(rel, pat, rep):
    p = os.path.join(case, rel); s = open(p).read()
    if rep.split()[0].strip() in s:
        return
    s2, n = re.subn(pat, rep, s, count=1, flags=re.M)
    if n == 0:
        raise SystemExit("no match for %s in %s" % (pat, rel))
    open(p, "w").write(s2)

conv = "Gauss upwind" if upwind else "Gauss vanLeer"
sub("system/fvSchemes", r"(divSchemes\s*\{)",
    r"\1\n    div(phiLSolute,wSolute) %s;" % conv)
s = open(os.path.join(case, "system/fvSchemes")).read()
if not re.search(r"laplacianSchemes\s*\{\s*default", s):
    sub("system/fvSchemes", r"(laplacianSchemes\s*\{)",
        r"\1\n    laplacian(DSolute,wSolute) Gauss linear corrected;")
sub("system/fvSolution", r"(solvers\s*\{)",
    r"\1\n    wSolute { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }"
    r"\n    soluteDrift { solver PCG; preconditioner DIC; tolerance 1e-30; relTol 1e-8; maxIter 2000; }")
