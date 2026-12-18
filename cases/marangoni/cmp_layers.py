#!/usr/bin/env python3
"""Compare a layers case (latest time) with the exact Stokes solution.
Usage: cmp_layers.py <case> [time]  -> prints errors, writes <case>/cmp.json"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import layers_exact as LE

case = sys.argv[1]
P = json.load(open(os.path.join(case, "params.json")))
times = sorted([d for d in os.listdir(case) if re.match(r"^[0-9.e-]+$", d) and d != "0"], key=float)
t = sys.argv[2] if len(sys.argv) > 2 else times[-1]

def read(name):
    s = open(os.path.join(case, t, name)).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", s)
    n = int(m.group(2)); body = s[m.end():]
    if m.group(1) == "scalar":
        return np.array(body.split()[:n], float)
    v = re.findall(r"\(([^()]*)\)", body)[:n]
    return np.array([list(map(float, x.split())) for x in v])

N = P["N"]; h = P["h"]; L = P["L"]; a = P["a"]; Nx = 2*N
i = np.arange(Nx); j = np.arange(N); k = np.arange(2)
K, J, I = np.meshgrid(k, j, i, indexing="ij")
xc = (-L + (I + 0.5)*h).ravel(); yc = (-a + (J + 0.5)*h).ravel()
S = LE.solve(P)
Te, ue, ve = LE.fields(S, xc, yc)
U = read("U"); T = read("T")
umax = np.abs(ue).max()
eu = np.sqrt(np.mean((U[:, 0] - ue)**2))/umax
ev = np.sqrt(np.mean((U[:, 1] - ve)**2))/umax
emax = np.abs(U[:, :2] - np.c_[ue, ve]).max()/umax
eT = np.abs(T - Te).max()
# interface row (y = 0 cell row) u profile
row = np.abs(yc) < 0.25*h
r = dict(case=case, time=float(t), N=N, mode=P["mode"], marangoni=P["marangoni"], props=P["props"],
         np=P["np"], umaxExact=umax, umaxSim=float(np.abs(U[:, 0]).max()), L2u=eu, L2v=ev, Linf=emax,
         TmaxErr=eT, Uz=float(np.abs(U[:, 2]).max()),
         uIfaceSim=float(np.abs(U[row, 0]).max()), uIfaceExact=float(np.abs(ue[row]).max()))
print(json.dumps(r))
json.dump(r, open(os.path.join(case, "cmp.json"), "w"), indent=1)
