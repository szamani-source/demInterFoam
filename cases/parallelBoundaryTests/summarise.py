#!/usr/bin/env python3
"""Summarise the parallel/periodic boundary tests (see mkcases.py).
Usage: summarise.py <outdir>"""
import glob, os, sys
import numpy as np

def load(case):
    rows = []
    for f in sorted(glob.glob(os.path.join(case, "postProcessing/resolvedCoupling/particles*.dat"))):
        rows += [l.split() for l in open(f) if not l.startswith("#")]
    a = np.array([[float(v) for v in r[:9]] for r in rows if len(r) >= 9])
    return a[np.argsort(a[:, 0], kind='stable')]  # t proc id x y z Ux Uy Uz

def period(case):
    s = open(os.path.join(case, "system/blockMeshDict")).read()
    import re
    L = float(re.search(r"vertices \( \(-([0-9.]+)", s).group(1))
    return 2*L*1e-3

out = sys.argv[1]
for case in sorted(glob.glob(os.path.join(out, "*"))):
    name = os.path.basename(case)
    try:
        a = load(case)
    except Exception as e:
        print("%-22s no data (%s)" % (name, e)); continue
    P = period(case)
    if name.startswith("contact"):
        ts = np.unique(a[:, 0]); dmin = 1e9; tmin = 0
        for t in ts:
            b = a[a[:, 0] == t]
            if len(b) < 2: continue
            x0 = b[b[:, 2] == 0][0, 3:6]; x1 = b[b[:, 2] == 1][0, 3:6]
            d = x1 - x0; d[0] -= P*round(d[0]/P)
            if np.linalg.norm(d) < dmin: dmin, tmin = np.linalg.norm(d), t
        b = a[a[:, 0] == ts[-1]]
        print("%-22s t_end %.3f  min periodic centre distance %.3f mm at t %.4f;"
              " final z %s mm" % (name, ts[-1], dmin*1e3, tmin,
              " ".join("%.2f" % (z*1e3) for z in b[np.argsort(b[:, 2]), 5])))
    else:
        t, z, w = a[:, 0], a[:, 5], a[:, 8]
        out_t = [0.02, 0.05, 0.1, 0.15]
        zs = ["z(%.2f)=%.3f" % (tt, np.interp(tt, t, z)*1e3) for tt in out_t if tt <= t[-1] + 1e-9]
        print("%-22s t_end %.3f  %s mm; Uz(end) %.4f m/s; x drift %.4f mm" % (
              name, t[-1], " ".join(zs), w[-1], (a[-1, 3] - a[0, 3] - P*round((a[-1, 3] - a[0, 3])/P))*1e3))
