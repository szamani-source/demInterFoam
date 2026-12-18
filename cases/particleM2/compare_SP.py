#!/usr/bin/env python3
"""Serial vs parallel comparison of a particle case: particle positions,
velocities and temperatures at the common times (by origProc/origId).
Usage: compare_SP.py <serial case> <parallel case>"""
import os, sys
import numpy as np
S, P = sys.argv[1], sys.argv[2]
def load(c, f):
    fs = sorted(os.listdir(os.path.join(c, 'postProcessing', f[0])))
    d = np.vstack([np.loadtxt(os.path.join(c, 'postProcessing', f[0], x), ndmin=2) for x in fs if x.startswith(f[1])])
    return d
pS = load(S, ('resolvedCoupling', 'particles')); pP = load(P, ('resolvedCoupling', 'particles'))
tS = load(S, ('particleHeat', 'Tp')); tP = load(P, ('particleHeat', 'Tp'))
tc = np.intersect1d(np.unique(pS[:, 0]).round(12), np.unique(pP[:, 0]).round(12))
L = None
for t in tc[[0, len(tc)//2, -1]]:
    a = pS[np.isclose(pS[:, 0], t)]; b = pP[np.isclose(pP[:, 0], t)]
    ka = {(int(r[1]), int(r[2])): r for r in a}; kb = {(int(r[1]), int(r[2])): r for r in b}
    keys = sorted(set(ka) & set(kb))
    dx = np.array([np.linalg.norm(ka[k][3:6] - kb[k][3:6]) for k in keys])
    du = np.array([np.linalg.norm(ka[k][6:9] - kb[k][6:9]) for k in keys])
    U = np.mean([np.linalg.norm(ka[k][6:9]) for k in keys])
    ta = tS[np.isclose(tS[:, 0], t)]; tb = tP[np.isclose(tP[:, 0], t)]
    TA = {(int(r[1]), int(r[2])): r[3] for r in ta}; TB = {(int(r[1]), int(r[2])): r[3] for r in tb}
    dT = np.array([abs(TA[k] - TB[k]) for k in keys if k in TA and k in TB])
    print('t %.3e ms: %d/%d particles matched; max |dx| %.3e m, max |dU| %.3e m/s (mean |U| %.3e), max |dTp| %.3e K'
          % (t*1e3, len(keys), len(ka), dx.max(), du.max(), U, dT.max() if len(dT) else np.nan))
