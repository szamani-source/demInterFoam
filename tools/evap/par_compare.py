#!/usr/bin/env python3
"""Serial vs parallel: evaporation-rate history from the logs and the
largest field differences (T, Yv, alpha, U) at the last common write time."""
import sys, os, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times

def series(c):
    txt = open(os.path.join(c, 'log.evapInterFoam')).read()
    t = np.array([float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)])
    m = np.array(re.findall(r'^Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)', txt, re.M), float)
    n = min(len(t), len(m)); return t[:n], m[:n]

ref = sys.argv[1]
tr, mr = series(ref)
for c in sys.argv[2:]:
    t, m = series(c)
    tc = np.linspace(max(t[0], tr[0]), min(t[-1], tr[-1]), 200)[5:]
    a = np.interp(tc, t, m[:, 0]); b = np.interp(tc, tr, mr[:, 0])
    va = np.interp(tc[-1], t, m[:, 1]); vb = np.interp(tc[-1], tr, mr[:, 1])
    common = [x for x in times(c) if x in times(ref) and float(x) > 0]
    line = f"{os.path.basename(c):12s} vs {os.path.basename(ref)}: mDot max rel diff {np.max(np.abs(a/b - 1))*100:.3f}%  liquid volume diff {abs(va/vb - 1)*100:.4f}%"
    if common:
        tl = common[-1]
        n = len(field(ref, tl, 'T'))
        for f in ['T', 'Yv', 'alpha.water']:
            x = field(c, tl, f, n); y = field(ref, tl, f, n)
            line += f"  max|d{f}| {np.max(np.abs(x - y)):.2e}"
        U1 = field(c, tl, 'U', n); U2 = field(ref, tl, 'U', n)
        line += f"  max|dU| {np.max(np.abs(U1 - U2)):.2e} (max|U| {np.max(np.abs(U2)):.2e}) at t={tl}"
    print(line)
