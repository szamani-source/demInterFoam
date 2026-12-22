#!/usr/bin/env python3
"""Switch on the continuum crust of the suspension module without insoluble
solids (c0 0), so that the solute precipitate (sSolute) acts on the fluid:
Kozeny-Carman drag, pore diffusion (1 - s)^n, optional Knudsen diffusion
and crust-limited evaporation.

Usage: addCrust.py <case> [dCrust=1e-6] [knudsen=false]
       [crustLimitedEvaporation=true] [diffusionExponent=1.5]"""
import os, re, sys
case = sys.argv[1]
o = dict(a.split("=", 1) for a in sys.argv[2:])
open(os.path.join(case, "constant/suspensionProperties"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object suspensionProperties; }\n"
    "cMax 0.6; c0 0; u0 (0 0 0); D0 1e-9; beta 3; viscosity false;\n"
    "crust true; dCrust %s; darcy true; diffusionExponent %s;\n"
    "knudsen %s; crustLimitedEvaporation %s;\n"
    % (o.get("dCrust", "1e-6"), o.get("diffusionExponent", "1.5"),
       o.get("knudsen", "false"), o.get("crustLimitedEvaporation", "true")))
def sub(rel, pat, rep, key):
    p = os.path.join(case, rel); s = open(p).read()
    if key in s:
        return
    s2, n = re.subn(pat, rep, s, count=1, flags=re.M)
    if n == 0:
        raise SystemExit("no match for %s in %s" % (pat, rel))
    open(p, "w").write(s2)
sub("system/fvSchemes", r"(divSchemes\s*\{)",
    r"\1\n    div(phiLS,cS) Gauss upwind;\n    div(phiSettle,cS) Gauss upwind;", "div(phiLS,cS)")
sub("system/fvSolution", r"(solvers\s*\{)",
    r"\1\n    cS { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }", "cS {")
