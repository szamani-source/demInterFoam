#!/usr/bin/env python3
"""Floating sphere: centre height relative to the far-field liquid level
vs time. Far-field level = liquid height averaged over the columns within
two cells of the side walls (the meniscus at 90 deg walls is flat).
usage: floating_level.py case [case ...]  -> prints t, z_c - z_ff (mm), and the target"""
import numpy as np, os, re, sys


def rd(f):
    s = open(f).read()
    i = s.index('internalField'); s = s[i:]
    if 'nonuniform' not in s[:40]:
        return None
    b = s.index('(') + 1; e = s.index(')', b)
    return np.array(s[b:e].split(), float)


def info(case):
    d = {}
    for l in open(os.path.join(case, 'case.info')):
        k, v = l.split(None, 1); d[k] = v.strip()
    return d


def series(case):
    I = info(case); n = int(I['n']); L = float(I['L']); h = L / n
    pts = np.loadtxt(os.path.join(case, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    pts = np.atleast_2d(pts)
    out = []
    ts = sorted([t for t in os.listdir(case) if re.match(r'^[0-9.e-]+$', t) and float(t) > 0], key=float)
    m = np.zeros((n, n), bool); m[:2, :] = m[-2:, :] = m[:, :2] = m[:, -2:] = True
    for t in ts:
        f = os.path.join(case, t, 'alpha.water')
        if not os.path.exists(f):
            continue
        a = rd(f)
        if a is None or a.size != n ** 3:
            continue
        a = a.reshape(n, n, n)       # (z, y, x) for blockMesh ordering
        H = a.sum(0) * h
        Hff = H[m].mean()
        j = np.argmin(abs(pts[:, 0] - float(t)))
        out.append((float(t), (pts[j, 5] - Hff) * 1e3, Hff * 1e3))
    return I, np.array(out)


if __name__ == '__main__':
    for c in sys.argv[1:]:
        I, s = series(c)
        print(c, 'target %.3f mm' % (float(I['zeq']) * 1e3))
        for r in s[-4:]:
            print('  t %.3f  zc-zff %.3f mm  zff %.3f' % tuple(r))
