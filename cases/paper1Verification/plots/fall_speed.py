#!/usr/bin/env python3
"""5 mm glass sphere entering water at 0.3 m/s: fall speed vs depth of the centre below the
undisturbed surface (z = 20 mm). Body-fitted reference (axisymmetric interFoam + sixDoF moving mesh,
cases/bodyFittedFall; no contact-line force) as tabulated in waterEntryComparison/visualisation/plotfall.py.
usage: fall_speed.py <out> case:label [case:label ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps

bfz = np.array([3.5, 1.885, 0.153, -1.665, -3.530, -5.437, -7.381, -9.347, -11.325, -13.317, -15.326, -17.354, -19.401])
bfv = np.array([0.3, 0.339, 0.356, 0.3695, 0.377, 0.3857, 0.3914, 0.3945, 0.3969, 0.400, 0.4036, 0.4075, 0.4114])
out = sys.argv[1]; cases = [a.split(':', 1) for a in sys.argv[2:]]
f, ax = ps.fig(ps.SINGLE * 1.3, 0.66)
m = bfz > -12.5
ax.plot(-bfz[m], bfv[m], '--', color=ps.REF, lw=1.0, label='body-fitted reference')
for i, (c, lab) in enumerate(cases):
    P = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    P = P[np.argsort(P[:, 0])]; P = P[P[:, 0] <= 0.04]
    depth = 20.0 - P[:, 5] * 1e3; v = -P[:, 8]
    k = depth < 12.5
    ax.plot(depth[k], v[k], color=ps.C[i], label=lab)
    # speed relative to the body-fitted curve beyond 2 mm depth
    kk = k & (depth > 2) & (depth < 11)
    r = v[kk] / np.interp(-depth[kk], bfz[::-1], bfv[::-1]) - 1
    print('%-40s speed / body-fitted - 1 at 2-11 mm depth: %+.1f%% to %+.1f%%' % (lab, 100 * r.min(), 100 * r.max()))
ax.axvline(0, color='0.6', lw=0.6, ls=':'); ax.axvline(-2.5, color='0.8', lw=0.6, ls=':')
ax.text(0.15, 0.293, 'surface', fontsize=6, color='0.4'); ax.text(-2.35, 0.293, 'contact', fontsize=6, color='0.4')
ax.set_xlabel('depth of the sphere centre below the surface (mm)'); ax.set_ylabel('fall speed (m/s)')
ax.set_xlim(-3.6, 11.8); ax.set_ylim(0.29, 0.44)
ax.legend(loc='lower right')
ps.save(f, out)
