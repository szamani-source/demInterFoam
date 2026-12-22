#!/usr/bin/env python3
"""Solutal Marangoni check: the thermocapillary two-layer benchmark of
cases/marangoni (Pendse & Esmaeeli 2010, exact Stokes solution) driven by a
solute field instead of temperature. sigma(w) = sigma0 + dSigmadC w with
w = (T_exact - Tc)/100 frozen (soluteProperties transport false) and
dSigmadC = 100 dsigma/dT, so the surface-tension field equals the thermal
case's; the velocity must match the exact solution as the thermal run does.

Usage: mklayers_solute.py <out> [N=32] [np=1] [endTime=0.02]"""
import json, os, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
mar = os.path.join(here, "..", "marangoni")
sys.path.insert(0, mar)
import numpy as np
import layers_exact as LE
out = os.path.abspath(sys.argv[1])
opt = dict(a.split("=", 1) for a in sys.argv[2:])
subprocess.check_call([sys.executable, os.path.join(mar, "mklayers.py"), out]
                      + ["%s=%s" % kv for kv in opt.items()], stdout=subprocess.DEVNULL)
P = json.load(open(os.path.join(out, "params.json")))
S = LE.solve(P)
N, h, L, a = P["N"], P["h"], P["L"], P["a"]; Nx = 2*N
i = np.arange(Nx); j = np.arange(N); k = np.arange(2)
K, J, I = np.meshgrid(k, j, i, indexing="ij")
xc = (-L + (I + 0.5)*h).ravel(); yc = (-a + (J + 0.5)*h).ravel()
T, u, v = LE.fields(S, xc, yc)
scale = 100.0
wv = (T - P["Tc"])/scale
hdr = "FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
open(os.path.join(out, "0/wSolute"), "w").write(hdr % ("volScalarField", "wSolute") + """dimensions [0 0 0 0 0];
internalField nonuniform List<scalar>
%d
(
%s
);
boundaryField
{
    "(left|right|back|front)" { type cyclic; }
    "(bottom|top)" { type zeroGradient; }
}
""" % (len(wv), "\n".join("%.12g" % x for x in wv)))
open(os.path.join(out, "constant/soluteProperties"), "w").write(
    hdr % ("dictionary", "soluteProperties") + "transport false;\nD 0;\n")
s = open(os.path.join(out, "constant/surfaceTensionProperties")).read()
s = s.replace("model linear;", "model constant; soluteField wSolute; dSigmadC %.10g; c0 0;"
              % (P["sigmaT"]*scale))
open(os.path.join(out, "constant/surfaceTensionProperties"), "w").write(s)
P["solutal"] = True
json.dump(P, open(os.path.join(out, "params.json"), "w"), indent=1)
