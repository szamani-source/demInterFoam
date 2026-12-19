#!/usr/bin/env python3
"""Static drop: Laplace pressure and spurious velocity per write time.
dp = mean p inside (r < R - 1.5h, alpha > 0.99) - mean p outside (r > R + 1.5h, alpha < 0.01);
with the potential force the solver's p excludes alpha sigma kappa (field muCap), which is added back;
exact 2 sigma / R. Prints t, dp, dp/exact - 1, max|U|, rms|U| (all cells)."""
import numpy as np, os, re, sys


def rd(f):
    s = open(f).read(); i = s.index('internalField'); s = s[i:]
    if 'nonuniform' not in s[:40]:
        return None
    b = s.index('(') + 1
    if s[b] == '(' or s[b:b + 3].strip().startswith('('):
        pass
    e = s.index('\n)', b)
    body = s[b:e].replace('(', ' ').replace(')', ' ')
    return np.array(body.split(), float)


def info(case):
    d = {}
    for l in open(os.path.join(case, 'case.info')):
        k, v = l.split(None, 1); d[k] = v.strip()
    return d


def stats(case, pfield='p'):
    I = info(case); n = int(I['n']); L = float(I['L']); R = float(I['R']); sig = float(I['sigma'])
    h = L / n
    x = (np.arange(n) + 0.5) * h
    Z, Y, X = np.meshgrid(x, x, x, indexing='ij')
    r = np.sqrt(X ** 2 + Y ** 2 + Z ** 2).ravel()
    ts = sorted([t for t in os.listdir(case) if re.match(r'^[0-9.e-]+$', t) and float(t) > 0], key=float)
    out = []
    for t in ts:
        a = rd(os.path.join(case, t, 'alpha.water'))
        p = rd(os.path.join(case, t, pfield))
        if I.get('force') == 'potential':
            # the potential form solves for p - alpha sigma kappa: add it back
            mu = rd(os.path.join(case, t, 'muCap'))
            if mu is not None and p is not None:
                p = p + a * mu
        U = rd(os.path.join(case, t, 'U'))
        if a is None or p is None or U is None:
            continue
        U = U.reshape(-1, 3); m = np.linalg.norm(U, axis=1)
        inn = (r < R - 1.5 * h) & (a > 0.99); out_ = (r > R + 1.5 * h) & (a < 0.01)
        dp = p[inn].mean() - p[out_].mean() if inn.any() and out_.any() else np.nan
        out.append((float(t), dp, dp / (2 * sig / R) - 1, m.max(), np.sqrt((m ** 2).mean())))
    return I, np.array(out)


if __name__ == '__main__':
    for c in sys.argv[1:]:
        I, s = stats(c)
        print(c, 'exact dp %.2f Pa' % (2 * float(I['sigma']) / float(I['R'])))
        for row in s:
            print('  t %.4f dp %.2f err %+.3f max|U| %.2e rms|U| %.2e' % tuple(row))
