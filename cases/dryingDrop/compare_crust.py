#!/usr/bin/env python3
"""Test 2 with locking: compare the four methods (explicit DEM, coarse-
grained DEM, MP-PIC parcels: crust module; continuum: suspension crust).

Usage: compare_crust.py <out.png> <case>[:label] ... (case names ending in
_cont are continuum runs; env TITLE sets the figure title). Writes <out>.json and prints a table.

Per method: liquid-equivalent radius R(t) (octant liquid volume), lock time
(locked solids reach half of all solids), crust outer and inner radius and
porosity at the end. Particle runs: postProcessing/crust/crust_*.dat
(r -/+ R_p percentiles). Continuum: sCrust in the last written time,
10th/90th percentiles of the solids-weighted cell radius -/+ h/2."""
import glob, json, math, os, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tools/evap"))
from foamio import read_field


def logR(c):
    t, V = [], []
    for f in sorted(glob.glob(c + "/log.demInterFoam*"), key=lambda f: (f.endswith("Foam"), f)):
        for b in open(f).read().split("\nTime = ")[1:]:
            m = re.search(r"liquid volume = ([-0-9.e]+)", b)
            if m:
                t.append(float(b.split("\n")[0])); V.append(float(m.group(1)))
    t, V = np.array(t), np.array(V)
    k = np.argsort(t)
    return t[k], V[k]


def crustDat(c):
    a = np.vstack([np.loadtxt(f, comments="#", ndmin=2) for f in
                   sorted(glob.glob(c + "/postProcessing/crust/crust_*.dat"))])
    return a[np.argsort(a[:, 0])]


def wpct(x, w, q):
    k = np.argsort(x); x, w = x[k], w[k]
    cw = np.cumsum(w)/np.sum(w)
    return float(np.interp(q, cw, x))


def contCrust(c, h):
    log = open(c + "/log.demInterFoam").read().split("\nTime = ")[1:]
    ts, frac = [], []
    for b in log:
        m = re.search(r"suspension: solids volume ([-0-9.e]+)", b)
        k = re.search(r"suspension: crust solids ([-0-9.e]+)", b)
        if m and k:
            ts.append(float(b.split("\n")[0])); frac.append(float(k.group(1))/float(m.group(1)))
    ts, frac = np.array(ts), np.array(frac)
    tl = float(ts[np.argmax(frac >= 0.5)]) if np.any(frac >= 0.5) else None
    tdirs = sorted([d for d in glob.glob(c + "/[0-9]*") if os.path.exists(d + "/sCrust")],
                   key=lambda d: float(os.path.basename(d)))
    if not os.path.exists(c + "/0/V"):
        os.system('/root/dem/of.sh "cd /dem/runs/dd/%s && postProcess -func writeCellCentres -time 0 > log.C 2>&1'
                  ' && postProcess -func writeCellVolumes -time 0 > log.V 2>&1"' % os.path.basename(c))
    C = read_field(c + "/0/C")
    Vc = read_field(c + "/0/V") if os.path.exists(c + "/0/V") else None
    s = read_field(tdirs[-1] + "/sCrust")
    r = np.linalg.norm(C, axis=1)
    m = s > 0
    w = s[m]*(Vc[m] if Vc is not None else 1.0)
    rIn = wpct(r[m], w, 0.1) - h/2
    rOut = wpct(r[m], w, 0.9) + h/2
    Vs = np.sum(w) if Vc is not None else None
    poro = 1 - Vs/(math.pi/6*(rOut**3 - max(rIn, 0)**3)) if Vs is not None else None
    return dict(tLock=tl, rIn=rIn, rOut=rOut, porosity=poro, ts=ts, frac=frac)


out = sys.argv[1]
cases = sys.argv[2:]
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
res = {}
for i, c in enumerate(cases):
    c, _, lab = c.partition(":")  # optional legend label: case:label
    P = json.load(open(c + "/params.json"))
    t, V = logR(c)
    R0 = (6*V[0]/math.pi)**(1/3)
    name = lab or {"dem": "explicit DEM", "cont": "continuum"}.get(P["method"], P["method"])
    col = "C%d" % i
    ax[0].plot(t*1e3, (6*V/math.pi)**(1/3)/R0, color=col, label=name + ": liquid radius")
    tDry = float(t[np.argmax(V < 1e-3*V[0])]) if np.any(V < 1e-3*V[0]) else None
    if P["method"] == "cont":
        h = R0/P.get("cpr", 5)
        cr = contCrust(c, h)
        ax[1].plot(cr["ts"]*1e3, cr["frac"], color=col, label=name)
        r = dict(tLock=cr["tLock"], rOut=cr["rOut"], rIn=cr["rIn"], porosity=cr["porosity"])
    else:
        a = crustDat(c)
        ax[1].plot(a[:, 0]*1e3, a[:, 3], color=col, label=name)
        ok = a[:, 3] >= 0.5
        pos = lambda v: float(v) if v > 0 else None
        r = dict(tLock=float(a[ok, 0][0]) if ok.any() else None, rOut=pos(a[-1, 6]),
                 rIn=pos(a[-1, 5]), porosity=pos(a[-1, 7]))
    if r["rOut"] and r["rOut"] > 0:
        ax[0].axhline(r["rOut"]/R0, color=col, ls="--", lw=0.9)
    r.update(method=name, N=P.get("N"), R0=R0, tDry=tDry,
             rOutOverR0=r["rOut"]/R0 if r["rOut"] else None,
             rInOverR0=r["rIn"]/R0 if r["rIn"] else None, tEnd=float(t[-1]))
    res[c] = r
Rl = (0.1/0.6)**(1/3)
ax[0].axhline(Rl, color="0.5", ls="-.", lw=0.8, label="shell model R_lock")
ax[0].set_xlabel("t (ms)"); ax[0].set_ylabel("radius / R0"); ax[0].set_ylim(0, 1.02)
ax[0].set_title("liquid radius (solid) and crust outer radius (dashed)"); ax[0].legend(fontsize=7)
ax[1].set_xlabel("t (ms)"); ax[1].set_ylabel("locked fraction of solids"); ax[1].set_title("locking")
ax[1].legend(fontsize=7)
fig.suptitle(os.environ.get("TITLE", "Test 2 drying drop with locking: four methods"))
fig.tight_layout(); fig.savefig(out, dpi=130)
json.dump(res, open(out.rsplit(".", 1)[0] + ".json", "w"), indent=1)
print("%-14s %8s %9s %9s %9s %9s" % ("method", "tLock ms", "Rout/R0", "Rin/R0", "porosity", "tDry ms"))
for c, r in res.items():
    f = lambda v, s=1: ("%9.3f" % (v*s)) if v is not None else "        -"
    print("%-14s %s %s %s %s %s" % (r["method"], f(r["tLock"], 1e3), f(r["rOutOverR0"]), f(r["rInOverR0"]),
                                  f(r["porosity"]), f(r["tDry"], 1e3)))
