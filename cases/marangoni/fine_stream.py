#!/usr/bin/env python3
"""Particle-free drop held in a hot stream (stream3D quarter domain, flow +x),
Marangoni on vs off: surface temperature and tangential surface velocity
against the polar angle theta (0 = upstream stagnation point).

Usage: fine_stream.py <caseOn> <caseOff> <out.png> [out.json]
Cases must be reconstructed and have 0/C.
"""
import json, os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from foamio import read_field

on, off, png = sys.argv[1:4]
js = sys.argv[4] if len(sys.argv) > 4 else None
P = json.load(open(os.path.join(on, "params.json")))
R0 = P["R"]; h = R0/P["cpr"]


def times(c):
    out = []
    for d in os.listdir(c):
        try:
            if float(d) > 0 and os.path.exists(os.path.join(c, d, "T")):
                out.append(d)
        except ValueError:
            pass
    return sorted(out, key=float)


def surface(c, t):
    C = read_field(os.path.join(c, "0", "C"))
    a = read_field(os.path.join(c, t, "alpha.water"))
    U = read_field(os.path.join(c, t, "U"))
    T = read_field(os.path.join(c, t, "T"))
    core = np.all(np.abs(C) < 2*R0, axis=1)
    m = np.sum(a[core])
    V = read_field(os.path.join(c, "0", "V")) if os.path.exists(os.path.join(c, "0", "V")) else None
    # liquid centroid (x only, y = z = 0 by symmetry) and drop velocity
    w = a*(core)
    xc = np.sum(w*C[:, 0])/np.sum(w)
    Ud = np.sum(w[:, None]*U, axis=0)/np.sum(w)
    X = C - [xc, 0, 0]
    r = np.linalg.norm(X, axis=1)
    Rl = np.median(r[(a > 0.3) & (a < 0.7)])
    th = np.degrees(np.arccos(np.clip(-X[:, 0]/np.maximum(r, 1e-30), -1, 1)))
    mL = (a > 0.99) & (r > Rl - 1.6*h)
    # velocity of the liquid just below the surface (interface cells mix in
    # the gas, which moves at up to the stream speed)
    mI = mL
    er = X[mI]/r[mI][:, None]
    ex = np.array([1.0, 0, 0])
    et = ex - (er @ ex)[:, None]*er
    et /= np.maximum(np.linalg.norm(et, axis=1), 1e-30)[:, None]
    ut = np.sum((U[mI] - Ud)*et, axis=1)
    return th[mL], T[mL], th[mI], ut, Rl, xc, Ud[0]


def binned(th, v, nb=12):
    e = np.linspace(0, 180, nb + 1); c = 0.5*(e[1:] + e[:-1])
    return c, np.array([np.mean(v[(th >= e[i]) & (th < e[i+1])]) if np.any((th >= e[i]) & (th < e[i+1])) else np.nan
                        for i in range(nb)])


def fits(thT, Ts, thU, ut):
    ct = np.cos(np.radians(thT))
    a, b = np.linalg.lstsq(np.vstack([np.ones_like(ct), ct]).T, Ts, rcond=None)[0]
    s = np.sin(np.radians(thU))
    k = np.sum(ut*s)/np.sum(s*s)
    return dict(Tmean=float(a), dT_frontMinusRear=float(2*b), uSin=float(k))


res = {"on": {}, "off": {}}
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
cols = {"on": "C3", "off": "C0"}
ts = sorted(set(times(on)) & set(times(off)), key=float)
for k, c in [("on", on), ("off", off)]:
    for t in ts:
        thT, Ts, thU, ut, Rl, xc, ud = surface(c, t)
        f = fits(thT, Ts, thU, ut)
        f.update(R=float(Rl/R0), xc=float(xc/R0), Udrop=float(ud))
        res[k][t] = f
    t = ts[-1]
    thT, Ts, thU, ut, *_ = surface(c, t)
    bc, bT = binned(thT, Ts); bu = binned(thU, ut)[1]
    ax[0].plot(bc, bT - np.nanmean(bT), "o-", color=cols[k], label=f"Marangoni {k}")
    ax[1].plot(bc, bu*1e3, "o-", color=cols[k], label=f"Marangoni {k}")
    tt = [float(x)*1e3 for x in ts]
    ax[2].plot(tt, [res[k][x]["uSin"]*1e3 for x in ts], "o-", color=cols[k], label=f"surface speed, {k}")
    ax[2].plot(tt, [res[k][x]["dT_frontMinusRear"]*10 for x in ts], "s--", color=cols[k], alpha=0.6,
               label=f"front - rear T x10 [K], {k}")
ax[0].set(xlabel="theta [deg] (0 = front)", ylabel="T_s - mean [K]", title=f"(a) surface temperature, t = {float(ts[-1])*1e3:.2f} ms")
ax[1].set(xlabel="theta [deg]", ylabel="u_theta [mm/s] (+ = towards rear)", title="(b) liquid velocity below the surface (drop frame)")
ax[2].set(xlabel="t [ms]", ylabel="mm/s   |   K x 10", title="(c) fitted u = k sin(theta), front-rear dT")
for a_ in ax:
    a_.grid(alpha=0.3); a_.legend(fontsize=8)
ax[1].axhline(0, color="k", lw=0.5); ax[2].axhline(0, color="k", lw=0.5)
fig.tight_layout(); fig.savefig(png, dpi=110)
if js:
    json.dump(res, open(js, "w"), indent=1)
for k in res:
    for t in ts:
        print(k, t, {a: round(b, 5) for a, b in res[k][t].items()})
