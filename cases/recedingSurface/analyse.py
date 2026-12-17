#!/usr/bin/env python3
"""Surface position (from the liquid volume fraction printed each step) and
particle position vs time; depth = surface - particle centre, compared with
the capillary equilibrium R cos(theta).
Usage: analyse.py <case> [<case> ...]  -> rs_results.json, rs.png"""
import json, math, re, sys
import numpy as np
res = {}
for c in sys.argv[1:]:
    p = json.load(open(c + "/rs.json"))
    pp = json.load(open(c + "/params.json"))
    x0, x1 = pp["x0"], pp["x1"]
    t, xs, xp, up = [], [], [], []
    for blk in open(c + "/log.demInterFoam").read().split("\nTime = ")[1:]:
        tt = float(blk.split("\n")[0])
        m = re.search(r"Phase-1 volume fraction = ([-0-9.e]+)", blk)
        q = re.search(r"particle 0 x = \(([^)]*)\) U = \(([^)]*)\)", blk)
        if not (m and q):
            continue
        t.append(tt); xs.append(x0 + float(m.group(1))*(x1 - x0))
        xp.append(float(q.group(1).split()[0])); up.append(float(q.group(2).split()[0]))
    t, xs, xp = map(np.array, (t, xs, xp))
    R = p["d"]/2; eq = R*math.cos(math.radians(p["theta"]))
    depth = xs - xp
    # riding phase: after the surface first comes within R of the particle
    i0 = np.argmax(depth < R + 0.2e-6) if np.any(depth < R + 0.2e-6) else len(t)
    ride = slice(i0 + max(1, (len(t) - i0)//4), len(t))
    vs = np.polyfit(t[ride], xs[ride], 1)[0] if len(t) - i0 > 10 else float("nan")
    vp = np.polyfit(t[ride], xp[ride], 1)[0] if len(t) - i0 > 10 else float("nan")
    r = dict(t=t[::20].tolist(), xs=xs[::20].tolist(), xp=xp[::20].tolist(),
             eqDepth=eq, depthRide=float(np.mean(depth[ride])) if len(t) - i0 > 10 else None,
             vSurface=vs, vParticle=vp, travelled=float(xp[0] - xp[-1]),
             surfaceTravel=float(xs[0] - xs[-1]), tEnd=float(t[-1]))
    res[c] = r
    print("%s: t=%.3g s surface moved %.2f um, particle moved %.2f um; ride depth %s um (eq %.3f); v_s %.3g v_p %.3g m/s"
          % (c, t[-1], r["surfaceTravel"]*1e6, r["travelled"]*1e6,
             "%.3f" % (r["depthRide"]*1e6) if r["depthRide"] is not None else "-", eq*1e6, vs, vp))
json.dump(res, open("rs_results.json", "w"), indent=1)
