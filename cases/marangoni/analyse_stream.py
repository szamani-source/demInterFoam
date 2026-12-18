#!/usr/bin/env python3
"""Drying drop in a hot stream (quarter domain, flow along +x, symmetry
planes y = 0 and z = 0), Marangoni stress on vs off.

Usage: analyse_stream.py <caseOn> <caseOff> <out.png> [out.json]

Needs <case>/0/C (postProcess -func writeCellCentres -time 0).
Reads postProcessing/resolvedCoupling/particles.dat (positions every step),
postProcessing/crust/crust_*.dat and the written fields T, U, alpha.water,
sigmaST. Angles: theta = 0 at the front (upstream stagnation point, -x),
180 deg at the rear.

Panels:
 (a) surface temperature T_s(theta) at a few times (liquid-side value,
     from sigmaST), on and off
 (b) tangential surface velocity u_theta(theta) (positive: towards the rear)
 (c) x-centroid of the particles / R0 and front/rear locked counts vs time
 (d) final particle positions (x, sqrt(y^2 + z^2)) / R0, on and off
 (e) final polar distribution of particles (fraction per theta bin,
     solid-angle normalised: 1 = uniform)
"""
import glob, json, os, re, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from foamio import read_field

on, off, png = sys.argv[1:4]
js = sys.argv[4] if len(sys.argv) > 4 else None
P = json.load(open(os.path.join(on, "params.json")))
R0 = P["R"]
T0 = 309.5
dsdT = None


def times(c):
    ts = []
    for d in os.listdir(c):
        try:
            if float(d) > 0:
                ts.append(d)
        except ValueError:
            pass
    return sorted(ts, key=float)


def particles(c, every=20):
    f = os.path.join(c, "postProcessing/resolvedCoupling/particles.dat")
    t, X, ids = [], [], []
    cur, rows = None, []
    with open(f) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            v = line.split()
            tt = float(v[0])
            if tt != cur:
                if rows:
                    t.append(cur); X.append(np.array(rows))
                cur, rows = tt, []
            rows.append([float(v[3]), float(v[4]), float(v[5]), float(v[1]), float(v[2])])
    if rows:
        t.append(cur); X.append(np.array(rows))
    # a restart repeats times: keep the last occurrence
    d = {}
    for tt, x in zip(t, X):
        d[tt] = x
    ts = sorted(d)
    keep = ts[::every] + ([ts[-1]] if ts and ts[-1] not in ts[::every] else [])
    return np.array(keep), [d[tt] for tt in keep]


def crust(c):
    fs = glob.glob(os.path.join(c, "postProcessing/crust/crust_*.dat"))
    data = [np.loadtxt(f, comments="#", ndmin=2) for f in fs]
    data = [a for a in data if a.size]
    if not data:
        return None
    a = np.vstack(data)
    return a[np.argsort(a[:, 0])]


def surface(c, t):
    """Surface temperature from the liquid cells next to the interface
    (alpha > 0.99, within 1.6 h of the liquid-equivalent radius) and the
    tangential velocity in interface cells (0.05 < alpha < 0.95), both
    against the polar angle about the liquid centroid."""
    C = read_field(os.path.join(c, "0", "C"))
    a = read_field(os.path.join(c, t, "alpha.water"))
    U = read_field(os.path.join(c, t, "U"))
    T = read_field(os.path.join(c, t, "T"))
    h = R0/P["cpr"]
    core = np.all(np.abs(C) < 1.5*R0, axis=1)
    xc = np.sum(a[core]*C[core, 0])/np.sum(a[core])
    X = C - np.array([xc, 0, 0])
    Rl = (3*4*np.sum(a[core])*h**3/(4*np.pi))**(1/3.0)
    r = np.linalg.norm(X, axis=1)
    th_all = np.degrees(np.arccos(np.clip(-X[:, 0]/np.maximum(r, 1e-30), -1, 1)))
    mL = (a > 0.99) & (r > Rl - 1.6*h)
    mI = (a > 0.05) & (a < 0.95)
    er = X[mI]/np.maximum(r[mI], 1e-30)[:, None]
    ex = np.array([1.0, 0, 0])
    et = ex - (er @ ex)[:, None]*er
    et /= np.maximum(np.linalg.norm(et, axis=1), 1e-30)[:, None]
    ut = np.sum(U[mI]*et, axis=1)
    return th_all[mL], T[mL], th_all[mI], ut, Rl, xc


def binned(th, v, nb=12):
    e = np.linspace(0, 180, nb + 1)
    c = 0.5*(e[1:] + e[:-1])
    mv = np.array([np.nanmean(v[(th >= e[i]) & (th < e[i + 1])]) if np.any((th >= e[i]) & (th < e[i + 1])) else np.nan
                   for i in range(nb)])
    return c, mv


sp = {"on": on, "off": off}
res = {}
fig, ax = plt.subplots(2, 3, figsize=(16, 9))
cols = {"on": "C3", "off": "C0"}
# sigma(T) of the run: model water x sigmaTScale around T0
sigma0 = P.get("sigma", 0.002)
st = open(os.path.join(on, "constant/surfaceTensionProperties")).read()
scale = float(re.search(r"sigmaTScale\s+([^;]+);", st).group(1))
dsdT = -1.6026e-4*scale   # IAPWS slope at 309.5 K (checked by the solver log)
m = re.search(r"dsigma/dT ([-0-9.e]+)", open(os.path.join(on, "log.demInterFoam")).read(200000))
if m:
    dsdT = float(m.group(1))

for k, c in sp.items():
    r = {}
    ts = times(c)
    sel = [t for t in ts if float(t) in (0.0005, 0.001, 0.0015, 0.002, 0.003)] or ts[:3]
    for t in sel:
        try:
            thT, Ts, thU, ut, Rl, xcen = surface(c, t)
        except Exception as e:
            print("skip", c, t, e)
            continue
        cb, Tb = binned(thT, Ts, 9)
        _, ub = binned(thU, ut, 9)
        ls = "-" if k == "on" else "--"
        ax[0, 0].plot(cb, Tb - np.nanmean(Tb), ls, label=f"{k} t={float(t)*1e3:.1f} ms (mean {np.nanmean(Tb) - 273.15:.2f} C)")
        ax[0, 1].plot(cb, ub, ls, label=f"{k} t={float(t)*1e3:.1f} ms")
        r[t] = dict(theta=cb.tolist(), Ts=Tb.tolist(), ut=ub.tolist(), Rl=Rl/R0, xc=xcen/R0,
                    dTs=float(np.nanmax(Tb) - np.nanmin(Tb)), utMax=float(np.nanmax(np.abs(ut))))
    tp, X = particles(c)
    xc = np.array([x[:, 2].mean() for x in X])/R0
    ax[1, 0].plot(tp*1e3, xc, color=cols[k], label=f"{k}: particle x-centroid / R0")
    cr = crust(c)
    if cr is not None:
        ax[1, 0].plot(cr[:, 0]*1e3, cr[:, 3], ":", color=cols[k], label=f"{k}: locked fraction")
        ax[1, 0].plot(cr[:, 0]*1e3, cr[:, 10]/R0, "-.", color=cols[k], lw=0.8, label=f"{k}: R_liquid / R0")
    xf = X[-1][:, 2:5]/R0
    rr = np.linalg.norm(xf, axis=1)
    thf = np.degrees(np.arccos(np.clip(-xf[:, 0]/rr, -1, 1)))
    ax[0, 2].scatter(xf[:, 0], np.hypot(xf[:, 1], xf[:, 2]), s=10, color=cols[k], label=k, alpha=0.7)
    e = np.linspace(0, 180, 7)
    cnt, _ = np.histogram(thf, e)
    solid = np.cos(np.radians(e[:-1])) - np.cos(np.radians(e[1:]))
    dens = cnt/cnt.sum()/(solid/2)
    ax[1, 1].step(0.5*(e[1:] + e[:-1]), dens, where="mid", color=cols[k], label=k)
    front = xf[:, 0] < 0
    r.update(tEnd=float(tp[-1]), xCentroid=float(xc[-1]), nFront=int(front.sum()), nRear=int((~front).sum()),
             rFront=float(rr[front].mean()) if front.any() else None,
             rRear=float(rr[~front].mean()) if (~front).any() else None,
             polarDensity=dens.tolist(), polarEdges=e.tolist())
    if cr is not None:
        r.update(lockTime=float(cr[cr[:, 3] > 0.5, 0][0]) if np.any(cr[:, 3] > 0.5) else None,
                 lockedFinal=float(cr[-1, 3]), porosity=float(cr[-1, 7]),
                 rCrustIn=float(cr[-1, 5]/R0), rCrustOut=float(cr[-1, 6]/R0))
    res[k] = r

ax[0, 0].set(xlabel="theta [deg] (0 = front)", ylabel="T_s - mean [K]", title="(a) surface temperature (liquid side)")
ax[0, 1].set(xlabel="theta [deg]", ylabel="u_theta [m/s] (+ towards rear)", title="(b) surface velocity")
ax[1, 0].set(xlabel="t [ms]", title="(c) particles")
ax[0, 2].set(xlabel="x / R0 (flow ->)", ylabel="sqrt(y^2+z^2) / R0", title="(d) final particle positions", aspect="equal")
tt = np.linspace(0, np.pi, 100)
ax[0, 2].plot(np.cos(tt), np.sin(tt), "k:", lw=0.5)
ax[1, 1].set(xlabel="theta [deg]", ylabel="particles per solid angle (1 = uniform)", title="(e) final polar distribution")
for a in ax.flat:
    if a.has_data():
        a.legend(fontsize=7)
ax[1, 2].axis("off")
ax[1, 2].text(0, 1, json.dumps({k: {kk: (round(v, 4) if isinstance(v, float) else v)
                                     for kk, v in r.items() if not isinstance(v, (dict, list))}
                                 for k, r in res.items()}, indent=1), va="top", family="monospace", fontsize=8)
fig.tight_layout()
fig.savefig(png, dpi=110)
if js:
    json.dump(res, open(js, "w"), indent=1)
print(json.dumps({k: {kk: v for kk, v in r.items() if not isinstance(v, (dict, list))} for k, r in res.items()}, indent=1))
