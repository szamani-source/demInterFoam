#!/usr/bin/env python3
"""Compare an uninterrupted run (A) with runs restarted at t_r (B: with the restart state, C: without).
Prints the particle z and Uz differences after the restart and the max field differences at the end time."""
import numpy as np, sys, os, re
A, B, C = sys.argv[1:4]
tr = float(sys.argv[4]) if len(sys.argv) > 4 else 0.05


def part(c):
    P = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    f = os.path.join(c, 'postProcessing/resolvedCoupling/particles_%g.dat' % tr)
    if os.path.exists(f):
        P = np.vstack([P[P[:, 0] <= tr + 1e-12], np.loadtxt(f, comments='#')])
    return P


def rd(f):
    s = open(f).read(); i = s.index('internalField'); s = s[i:]
    b = s.index('(') + 1; e = s.index('\n)', b)
    return np.array(s[b:e].replace('(', ' ').replace(')', ' ').split(), float)


pa = part(A)
for lab, c in (('with restart state', B), ('without (v0.5.1)', C)):
    p = part(c)
    k = p[:, 0] > tr
    za = np.interp(p[k, 0], pa[:, 0], pa[:, 5]); wa = np.interp(p[k, 0], pa[:, 0], pa[:, 8])
    tend = max(t for t in os.listdir(A) if re.match(r'^[0-9.]+$', t))
    dU = np.abs(rd(f'{A}/{tend}/U') - rd(f'{c}/{tend}/U')).max()
    da = np.abs(rd(f'{A}/{tend}/alpha.water') - rd(f'{c}/{tend}/alpha.water')).max()
    print('%-20s max|dz| %.3e m  max|dUz| %.3e m/s  first-step |dUz| %.3e  end: max|dU| %.2e  max|dalpha| %.2e'
          % (lab, abs(p[k, 5] - za).max(), abs(p[k, 8] - wa).max(), abs(p[k, 8][0] - wa[0]), dU, da))
