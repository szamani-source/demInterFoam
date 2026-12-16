#!/usr/bin/env python3
"""Mean settling velocity of the particles in the middle of the column
(20-80 % of the height) against time, and its late-time average, for each
case directory given. Prints u/u0 (u0: Stokes velocity of one sphere) and
the experimental hindered-settling values (1-phi)^n for n = 4.48, 5.6.
Usage: analyse.py <case> [<case> ...]  (writes hs_results.json in cwd)"""
import json, os, sys
import numpy as np
res = {}
for c in sys.argv[1:]:
    p = json.load(open(os.path.join(c, "params.json")))
    f = os.path.join(c, "postProcessing/resolvedCoupling/particles.dat")
    t, z, uz = np.loadtxt(f, usecols=(0, 5, 8), unpack=True, comments="#")
    ts = np.unique(t)
    H = p["H"]
    um = []
    for ti in ts:
        m = (t == ti) & (z > 0.2*H) & (z < 0.8*H)
        um.append(uz[m].mean() if m.any() else np.nan)
    um = np.array(um)
    late = ts > 0.5*ts.max()
    u = -np.nanmean(um[late])
    phi = p["phiActual"]
    res[os.path.basename(c.rstrip("/"))] = dict(phi=phi, N=p["N"], u_over_u0=u/p["u0"],
        n448=(1-phi)**4.48, n56=(1-phi)**5.6, t=ts.tolist(), u=(-um/p["u0"]).tolist())
    print("%-12s phi %.3f N %6d  u/u0 %.4f   exp (1-phi)^4.48 %.4f  ^5.6 %.4f  (steps %d)" % (
        os.path.basename(c.rstrip("/")), phi, p["N"], u/p["u0"], (1-phi)**4.48, (1-phi)**5.6, len(ts)))
json.dump(res, open("hs_results.json", "w"))
