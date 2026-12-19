#!/usr/bin/env python3
"""Test 1b: settling into a bed. For each case: top-interface and bed-top
heights against time, final bed packing fraction, the settling time (top within one particle diameter
of its final height), and the Kynch prediction
(Richardson-Zaki flux, n given) for comparison.
Interfaces from the solids-fraction profile in slabs of one (parcel)
diameter: top = highest slab with phi > phi0/2; bed = highest slab, below
the top, with phi > (phi0 + phiBed)/2. Usage: analyse_bed.py <case>..."""
import json, os, sys, math
import numpy as np
out = {}
for c in sys.argv[1:]:
    p = json.load(open(os.path.join(c, "params.json")))
    f = os.path.join(c, "postProcessing/resolvedCoupling/particles.dat")
    t, z = np.loadtxt(f, usecols=(0, 5), unpack=True, comments="#")
    ts = np.unique(t)
    H, L = p["H"], p["L"]
    dP = (p["phiActual"]*L*L*H/(p["N"]*math.pi/6))**(1/3)
    Vp = math.pi*dP**3/6
    dz = dP
    edges = np.arange(0, H + dz, dz)
    rows = []
    for ti in ts[::max(1, len(ts)//80)]:
        zz = z[t == ti]
        n, _ = np.histogram(zz, edges)
        phi = n*Vp/(L*L*dz)
        rows.append((ti, phi))
    phi0 = p["phiActual"]
    # final bed fraction: slabs between 2 d above the floor and 2 d below the bed top
    tf, phif = rows[-1]
    top = lambda ph, thr: (np.nonzero(ph > thr)[0].max() + 1)*dz if (ph > thr).any() else 0
    hb = top(phif, 0.5*phi0)
    inner = (edges[:-1] > 2*dP) & (edges[1:] < hb - 2*dP)
    phiBed = phif[inner].mean() if inner.any() else float("nan")
    ht = [top(ph, 0.5*phi0) for _, ph in rows]
    hbed = [top(ph, 0.5*(phi0 + phiBed)) for _, ph in rows]
    u0 = p["u0"]
    res = dict(phi0=phi0, phiBed=phiBed, t=[r[0] for r in rows], hTop=ht, hBed=hbed, H=H, u0=u0)
    for n_ in (4.48, 4.68, 5.6):
        Vs = u0*(1 - phi0)**n_
        res["kynch_n%.2f" % n_] = dict(Vs=Vs, Vbed=phi0*Vs/(phiBed - phi0),
                                       tEnd=H*(1 - phi0/phiBed)/Vs)
    out[os.path.basename(c.rstrip("/"))] = res
    # measured top speed (linear fit over the first half of the descent)
    tt = np.array(res["t"]); hh = np.array(ht)
    m = (hh > 0.6*H) & (hh < 0.95*H)
    vTop = -np.polyfit(tt[m], hh[m], 1)[0] if m.sum() > 2 else float("nan")
    res["vTop_over_u0"] = vTop/u0
    # settling time: first time the top is within one real particle
    # diameter of its final height (slabs of a parcel diameter: within one slab)
    near = np.nonzero(hh <= hh[-1] + p["d"]*1.001)[0]
    res["tSettle"] = float(tt[near[0]]) if len(near) else float("nan")
    res["hTopFinal"] = float(hh[-1])
    print("%-12s phi0 %.3f bed phi %.3f  top speed/u0 %.3f (RZ 4.48: %.3f)  t_end %.4f s  t_settle %.4f s  top %.1f um  (Kynch, n 4.48, its phiBed: %.4f)" % (
        os.path.basename(c.rstrip("/")), phi0, phiBed, vTop/u0, (1-phi0)**4.48, tf, res["tSettle"], 1e6*hh[-1], res["kynch_n4.48"]["tEnd"]))
json.dump(out, open("bed_results.json", "w"))
