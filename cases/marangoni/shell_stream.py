#!/usr/bin/env python3
"""Shell of a drying drop held in a hot stream (quarter domain, flow +x).

Usage: shell_stream.py <case> <out.png> [out.json]

Front/rear particle counts and radii against time (theta measured from the
upstream stagnation point, about the particle x-centroid), and particle
positions (x, sqrt(y^2+z^2))/R0 at a few times.
"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

case, png = sys.argv[1:3]
js = sys.argv[3] if len(sys.argv) > 3 else None
R0 = json.load(open(os.path.join(case, "params.json")))["R"]
d = {}
with open(os.path.join(case, "postProcessing/resolvedCoupling/particles.dat")) as fh:
    for line in fh:
        if line[0] == "#":
            continue
        v = line.split()
        d.setdefault(float(v[0]), []).append([float(v[3]), float(v[4]), float(v[5])])
ts = sorted(d)
# drop incomplete frames (a step cut off at the end of a run)
nMax = max(len(v) for v in d.values())
ts = [t for t in ts if len(d[t]) == nMax]
ts = ts[::max(1, len(ts)//300)] + [ts[-1]]


def stats(p):
    xc = p[:, 0].mean()
    q = p - [xc, 0, 0]
    r = np.linalg.norm(q, axis=1)
    th = np.degrees(np.arccos(np.clip(-q[:, 0]/r, -1, 1)))
    out = {}
    for name, lo, hi in [("front", 0, 60), ("equator", 60, 120), ("rear", 120, 180)]:
        m = (th >= lo) & (th < hi)
        sa = np.cos(np.radians(lo)) - np.cos(np.radians(hi))
        out[name] = dict(n=int(m.sum()), density=float(m.sum()/sa/(len(p)/2)),
                         rMean=float(r[m].mean()/R0) if m.any() else None)
    return out


S = [stats(np.array(d[t])) for t in ts]
fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
for k, c in [("front", "C0"), ("equator", "C2"), ("rear", "C3")]:
    ax[0].plot(np.array(ts)*1e3, [s[k]["density"] for s in S], color=c, label=k)
    ax[1].plot(np.array(ts)*1e3, [s[k]["rMean"] or np.nan for s in S], color=c, label=k)
ax[0].axhline(1, color="k", lw=0.5)
ax[0].set(xlabel="t [ms]", ylabel="particles per solid angle (1 = uniform)",
          title="(a) particle distribution (front 0-60, equator 60-120, rear 120-180 deg)")
ax[1].set(xlabel="t [ms]", ylabel="mean distance from centroid / R0", title="(b) shell radius by region")
for a in ax[:2]:
    a.legend(); a.grid(alpha=0.3)
pick = [ts[np.argmin(np.abs(np.array(ts) - x))] for x in (0.5e-3, 2.2e-3)] + [ts[-1]]
for t, c in zip(pick, ["0.7", "C1", "k"]):
    p = np.array(d[t])
    ax[2].plot(p[:, 0]/R0, np.hypot(p[:, 1], p[:, 2])/R0, "o", ms=3, color=c, label=f"t = {t*1e3:.2f} ms")
ax[2].set(xlabel="x / R0 (gas flows +x)", ylabel="sqrt(y^2+z^2) / R0", title="(c) particle positions", aspect="equal")
ax[2].legend(fontsize=8)
fig.tight_layout()
fig.savefig(png, dpi=110)
if js:
    json.dump(dict(times=[float(t) for t in ts[::10]], stats=S[::10], final=S[-1]), open(js, "w"), indent=1)
print(json.dumps(S[-1]))
