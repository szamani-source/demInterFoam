#!/usr/bin/env python3
"""Test 2 with the crust module (M1): compare a run without and with
constant/crustProperties.

Usage: analyse_crust.py <reference case> <crust case> <out.png> [out.json]

Reads log.demInterFoam* (liquid volume and particle positions every step)
and postProcessing/crust/crust_*.dat (crust state). Plots
  (a) radii / R0: liquid-equivalent radius (both runs), crust outer and inner
      radius, receding front; the ideal shell model's locking radius;
  (b) particle radial positions / R0 (both runs);
  (c) evaporation rate -dV/dt normalised by its value at t = 0;
  (d) skin coverage and locked fraction (crust run).
Writes the quantities for the 1D model to out.json."""
import glob, json, math, re, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def logs(c):
    fs = sorted(glob.glob(c + "/log.demInterFoam*"), key=lambda f: (f.endswith("Foam"), f))
    return fs


def parse(c, every=5):
    rows = {}
    for f in logs(c):
        blocks = open(f).read().split("\nTime = ")[1:]
        if not blocks:
            continue
        # a restart overrides the earlier log from its start time on
        t0 = float(blocks[0].split("\n")[0])
        rows = {t: v for t, v in rows.items() if t < t0 - 1e-12}
        for b in blocks[::every]:
            t = float(b.split("\n")[0])
            m = re.search(r"liquid volume = ([-0-9.e]+)", b)
            xs = re.findall(r"particle \d+ x = \(([^)]*)\)", b)
            if not (m and xs):
                continue
            X = np.array([[float(v) for v in x.split()] for x in xs])
            rows[t] = (float(m.group(1)), np.linalg.norm(X, axis=1))
    ts = sorted(rows)
    return np.array(ts), [rows[t] for t in ts]


def crust(c):
    data = []
    fs = sorted(glob.glob(c + "/postProcessing/crust/crust_*.dat"),
                key=lambda f: float(f.rsplit("_", 1)[1][:-4]))
    for f in fs:
        a = np.loadtxt(f, comments="#", ndmin=2)
        if a.size:
            data = [d[d[:, 0] < a[0, 0] - 1e-12] for d in data]
            if a.shape[1] < 15:
                a = np.hstack([a, np.full((len(a), 15 - a.shape[1]), np.nan)])
            data.append(a[:, :15])
    a = np.vstack(data)
    a = a[np.argsort(a[:, 0])]
    return a


def main():
    ref, cr, out = sys.argv[1:4]
    js = sys.argv[4] if len(sys.argv) > 4 else out.rsplit(".", 1)[0] + ".json"
    P = json.load(open(cr + "/params.json"))
    tR, rowsR = parse(ref)
    tC, rowsC = parse(cr)
    VR = np.array([r[0] for r in rowsR])
    VC = np.array([r[0] for r in rowsC])
    R0 = (6*VR[0]/math.pi)**(1/3)
    Rlock = R0*(P["phi0"]/0.6)**(1/3)
    a = crust(cr)
    t, nL, nT, fL, rLm, rIn, rOut, poro, rF, Vl, Rl, tLock, RLock = a[:, :13].T
    cov = a[:, 13]

    fig, ax = plt.subplots(2, 2, figsize=(11, 8))
    ms = 1e3
    A = ax[0, 0]
    A.plot(tR*ms, (6*VR/math.pi)**(1/3)/R0, "k-", label="no crust: liquid radius")
    A.plot(tC*ms, (6*VC/math.pi)**(1/3)/R0, "C0-", label="crust: liquid-equivalent radius")
    ok = rOut > 0
    A.plot(t[ok]*ms, rOut[ok]/R0, "C3-", label="crust outer radius")
    A.plot(t[ok]*ms, rIn[ok]/R0, "C3--", label="crust inner radius")
    okF = rF > 0
    A.plot(t[okF]*ms, rF[okF]/R0, "C2:", label="receding front (liquid surface)")
    A.axhline(Rlock/R0, color="0.6", lw=0.8, ls="-.", label="shell model R_lock (phi_c 0.6)")
    A.set_xlabel("t (ms)"); A.set_ylabel("radius / R0"); A.legend(fontsize=7); A.set_title("(a) radii")

    B = ax[0, 1]
    for tt, rows, col, lab in ((tR, rowsR, "k", "no crust"), (tC, rowsC, "C0", "crust")):
        for k in range(0, len(tt), max(1, len(tt)//150)):
            B.plot(np.full(len(rows[k][1]), tt[k]*ms), rows[k][1]/R0, ".", color=col, ms=1.2,
                   label=lab if k == 0 else None)
    B.plot(tR*ms, (6*VR/math.pi)**(1/3)/R0, "k-", lw=0.8)
    B.set_xlabel("t (ms)"); B.set_ylabel("particle r / R0"); B.legend(fontsize=7, markerscale=6)
    B.set_title("(b) particle positions")

    C = ax[1, 0]
    for tt, V, col, lab in ((tR, VR, "k", "no crust"), (tC, VC, "C0", "crust")):
        n = 40
        if len(tt) > n:
            k = np.arange(n, len(tt))
            rate = -(V[k] - V[k - n])/(tt[k] - tt[k - n])
            C.plot(tt[k]*ms, rate/rate[0], color=col, label=lab)
    C.set_xlabel("t (ms)"); C.set_ylabel("evaporation rate / initial"); C.legend(fontsize=7)
    C.set_title("(c) drying rate")

    D = ax[1, 1]
    D.plot(t*ms, cov, "C1-", label="skin coverage")
    D.plot(t*ms, fL, "C3-", label="locked fraction")
    D.plot(t[poro > 0]*ms, poro[poro > 0], "C4-", label="crust porosity")
    D.axhline(0.8, color="0.6", lw=0.8, ls="-.")
    D.set_xlabel("t (ms)"); D.set_ylim(0, 1.3); D.legend(fontsize=7); D.set_title("(d) crust state")
    fig.suptitle("Test 2 drying drop (explicit DEM, %d particles in octant): crust module" % P["N"])
    fig.tight_layout()
    fig.savefig(out, dpi=130)

    lk = tLock[-1]
    res = dict(R0=R0, RlockShellModel=Rlock, tLock=float(lk), RLock=float(RLock[-1]),
               RLockOverR0=float(RLock[-1]/R0) if RLock[-1] > 0 else None,
               final=dict(t=float(t[-1]), RliquidOverR0=float(Rl[-1]/R0),
                          rCrustOutOverR0=float(rOut[-1]/R0), rCrustInOverR0=float(rIn[-1]/R0),
                          crustThicknessOverR0=float((rOut[-1] - rIn[-1])/R0),
                          porosity=float(poro[-1]), rFrontOverR0=float(rF[-1]/R0),
                          lockedFraction=float(fL[-1])),
               refFinal=dict(t=float(tR[-1]), RliquidOverR0=float((6*VR[-1]/math.pi)**(1/3)/R0)))
    json.dump(res, open(js, "w"), indent=1)
    print(json.dumps(res, indent=1))


main()
