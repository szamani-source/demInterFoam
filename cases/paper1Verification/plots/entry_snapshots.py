#!/usr/bin/env python3
"""Water entry at 2 m/s: alpha in the plane y = 0 at given times for several cases (rows = cases).
usage: entry_snapshots.py <out> <t_ms,t_ms,...> case:label [case:label ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
from entry_cavity import rd, grid, info
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.patches as mp

out = sys.argv[1]; times = [float(x) * 1e-3 for x in sys.argv[2].split(',')]
cases = [a.split(':', 1) for a in sys.argv[3:]]
cm = LinearSegmentedColormap.from_list('w', ['#ffffff', '#9dc8f7'])
nr, nc = len(cases), len(times)
f, ax = ps.fig(ps.DOUBLE, 0.25 * nr * 4 / nc * 1.25, nrows=nr, ncols=nc, sharex=True, sharey=True, squeeze=False)
for i, (c, lab) in enumerate(cases):
    n, h, X, Y, Z = grid(c)
    zi = float(info(c)['zi'])
    P = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    ts = sorted([t for t in os.listdir(c) if t.replace('.', '').replace('e-', '').isdigit() and float(t) > 0], key=float)
    for j, tt in enumerate(times):
        t = min(ts, key=lambda s: abs(float(s) - tt))
        a = rd(os.path.join(c, t, 'alpha.water')).reshape(n[2], n[1], n[0])
        k = n[1] // 2
        sl = 0.5 * (a[:, k - 1, :] + a[:, k, :])
        x = X.reshape(n[2], n[1], n[0])[0, 0, :] * 1e3; z = (Z.reshape(n[2], n[1], n[0])[:, 0, 0] - zi) * 1e3
        A = ax[i, j]
        A.pcolormesh(x, z, sl, cmap=cm, vmin=0, vmax=1, shading='auto', rasterized=True)
        A.contour(x, z, sl, [0.5], colors=ps.REF, linewidths=0.6)
        r = np.argmin(abs(P[:, 0] - float(t)))
        A.add_patch(mp.Circle((P[r, 3] * 1e3, (P[r, 5] - zi) * 1e3), 2.5, color=ps.C[1], lw=0))
        A.set_aspect('equal'); A.grid(False)
        A.set_xlim(-10, 10); A.set_ylim(-32, 6)
        if i == 0:
            A.set_title('%.1f ms' % (float(t) * 1e3), fontsize=8)
        if j == 0:
            A.set_ylabel('%s\n$z$ (mm)' % lab)
        if i == nr - 1:
            A.set_xlabel('$x$ (mm)')
f.tight_layout(h_pad=0.3, w_pad=0.3)
ps.save(f, out)
