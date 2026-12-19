#!/usr/bin/env python3
"""Continuum (suspension module) cases made by mkcont.py: slab-averaged
solids fraction cS(z, t) from the written time directories (ascii), the
top-interface height (highest slab with cS > c0/2) against time, its
settling speed u/u0 (test 1a: linear fit over the run) and, for bed runs
(test 1b), the final bed packing (slabs 2 d above the floor to 2 d below
the bed top, as analyse_bed.py) and the settling time (first time the top
is within one diameter of its final height).
Usage: analyse_cont.py <case>...  (prints JSON)"""
import json, math, os, re, sys
import numpy as np

def read_field(f, n):
    s = open(f).read()
    m = re.search(r"internalField\s+uniform\s+([-\d.eE+]+)", s)
    if m:
        return np.full(n, float(m.group(1)))
    m = re.search(r"internalField\s+nonuniform\s+List<scalar>\s*(\d+)\s*\(", s)
    k = int(m.group(1))
    return np.array(s[m.end():].split(")", 1)[0].split(), float)[:k]

out = {}
for c in sys.argv[1:]:
    p = json.load(open(os.path.join(c, "params.json")))
    bm = open(os.path.join(c, "system/blockMeshDict")).read()
    nx, ny, nz = map(int, re.search(r"hex \(.*?\) \((\d+) (\d+) (\d+)\)", bm).groups())
    H, d, phi0 = p["H"], p["d"], p["phi"]
    dz = H/nz
    times = sorted((float(t), t) for t in os.listdir(c)
                   if re.fullmatch(r"[\d.eE+-]+", t) and os.path.exists(os.path.join(c, t, "cS")))
    ts, top, prof = [], [], []
    for tv, tn in times:
        cs = read_field(os.path.join(c, tn, "cS"), nx*ny*nz).reshape(nz, ny, nx).mean(axis=(1, 2))
        k = np.nonzero(cs > 0.5*phi0)[0]
        ts.append(tv); top.append((k.max() + 1)*dz if len(k) else 0.0); prof.append(cs)
    ts, top = np.array(ts), np.array(top)
    r = dict(phi0=phi0, u0=p["u0"], t=ts.tolist(), hTop=top.tolist())
    # settling speed of the top before it meets the bed (first half of the fall)
    m = top > top[0] - 0.5*(top[0] - top[-1]) if top[-1] < top[0] else np.ones_like(top, bool)
    if m.sum() >= 3:
        r["uTop_over_u0"] = -np.polyfit(ts[m], top[m], 1)[0]/p["u0"]
    cs = prof[-1]
    hb = top[-1]
    z = (np.arange(nz) + 0.5)*dz
    inner = (z > 2*d) & (z < hb - 2*d)
    if inner.any():
        r["phiBed"] = float(cs[inner].mean())
    near = np.nonzero(top <= top[-1] + 1.001*d)[0]
    r["tSettle"] = float(ts[near[0]]) if len(near) else None
    r["hTopFinal"] = float(top[-1])
    out[c] = r
print(json.dumps({k: {kk: vv for kk, vv in v.items() if kk not in ("t", "hTop")} for k, v in out.items()}, indent=1))
json.dump(out, open("cont_results.json", "w"))
