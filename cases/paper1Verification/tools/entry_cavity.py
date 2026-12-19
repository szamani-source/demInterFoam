#!/usr/bin/env python3
"""Water entry: air volume entrained below the undisturbed level and the depth of the
cavity bottom vs the sphere, from reconstructed ascii fields of an entry case.
Air below the level counts only outside the sphere (lambda < 0.5) and within 3 d of the axis.
usage: entry_cavity.py case [case ...]"""
import numpy as np, os, re, sys


def rd(f):
    s = open(f).read(); i = s.index('internalField'); s = s[i:]
    b = s.index('(') + 1; e = s.index('\n)', b)
    return np.array(s[b:e].split(), float)


def info(c):
    d = {}
    for l in open(os.path.join(c, 'case.info')):
        k, v = l.split(None, 1); d[k] = v.strip()
    return d


def grid(c):
    s = open(os.path.join(c, 'system/blockMeshDict')).read()
    v = np.array(re.search(r'vertices \((.*?)\);', s).group(1).replace('(', ' ').replace(')', ' ').split(), float).reshape(8, 3)
    n = [int(x) for x in re.search(r'\) \((\d+) (\d+) (\d+)\)', s).groups()]
    lo, hi = v.min(0), v.max(0)
    h = (hi - lo) / n
    xs = [lo[i] + (np.arange(n[i]) + 0.5) * h[i] for i in range(3)]
    Z, Y, X = np.meshgrid(xs[2], xs[1], xs[0], indexing='ij')
    return n, h, X.ravel(), Y.ravel(), Z.ravel()


def series(c, d=0.005):
    I = info(c); zi = float(I['zi'])
    n, h, X, Y, Z = grid(c)
    Vc = h.prod()
    P = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    out = []
    for t in sorted([t for t in os.listdir(c) if re.match(r'^[0-9.e-]+$', t) and float(t) > 0], key=float):
        fa = os.path.join(c, t, 'alpha.water'); fl = os.path.join(c, t, 'lambda')
        if not (os.path.exists(fa) and os.path.exists(fl)):
            continue
        a, lam = rd(fa), rd(fl)
        j = np.argmin(abs(P[:, 0] - float(t))); xp, yp, zp = P[j, 3:6]
        r = np.hypot(X - xp, Y - yp)
        m = (Z < zi - h[2]) & (lam < 0.5) & (r < 3 * d)
        Vair = ((1 - a[m]) * (1 - lam[m])).sum() * Vc
        # air in the column above the sphere: cavity if any cell between the sphere top and the level is air
        col = (r < 0.5 * d) & (Z > zp + 0.5 * d + h[2]) & (Z < zi - h[2]) & (lam < 0.5)
        airAbove = (1 - a[col]).mean() if col.any() else 0.0
        out.append((float(t), (zi - zp) * 1e3, -P[j, 8], Vair / (np.pi / 6 * d ** 3), airAbove))
    return np.array(out)


if __name__ == '__main__':
    for c in sys.argv[1:]:
        print(c, '  t(ms) depth(mm) U(m/s) Vair/Vp airAboveSphere')
        for r in series(c):
            print('  %6.2f %6.2f %6.3f %7.3f %6.3f' % (r[0] * 1e3, r[1], r[2], r[3], r[4]))
