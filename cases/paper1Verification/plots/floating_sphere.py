#!/usr/bin/env python3
"""Floating sphere (d = 5 mm, g = 0): centre height above the far-field level vs time
for contact angles 60 and 120 deg, released from above and below the equilibrium,
d/h = 10 and 20. Theory -R cos(theta).
usage: floating_sphere.py <work dir with fl{10,20}_{60,120}_{above,below}> <out>"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
from floating_level import series

W, out = sys.argv[1], sys.argv[2]
f, ax = ps.fig(ps.DOUBLE * 0.75, 0.38, ncols=2, sharey=True)
tab = []
for i, dh in enumerate((10, 20)):
    a = ax[i]
    for j, th in enumerate((60, 120)):
        for s, ls in (('above', '-'), ('below', '--')):
            I, S = series(os.path.join(W, f'fl{dh}_{th}_{s}'))
            a.plot(S[:, 0], S[:, 1], ls, color=ps.C[j], lw=1.0,
                   label=(r'$\theta=%d^\circ$' % th) if s == 'above' else None)
            tab.append((dh, th, s, S[-1, 1], float(I['zeq']) * 1e3))
        zeq = -2.5 * np.cos(np.radians(th))
        a.axhline(zeq, color=ps.REF, lw=0.6, ls=':')
    a.set_xlabel('$t$ (s)'); a.set_xlim(0, 0.3)
    a.set_title('(%s) $d/h=%d$' % ('ab'[i], dh), loc='left', fontsize=8, pad=3)
ax[0].set_ylabel(r'$z_c - z_\infty$ (mm)')
ax[0].plot([], [], '-', color='0.4', lw=1.0, label='released above')
ax[0].plot([], [], '--', color='0.4', lw=1.0, label='released below')
ax[0].plot([], [], ':', color=ps.REF, lw=0.6, label=r'theory $-R\cos\theta$')
ax[0].legend(loc='lower right', ncol=1)
ax[0].set_ylim(-4, 2)
f.tight_layout(w_pad=1)
ps.save(f, out)
print('d/h theta start  final(mm) theory(mm) error(%)')
for r in tab:
    print('%3d %4d %-6s %8.3f %8.3f %+6.1f' % (r + (100 * (r[3] / r[4] - 1),)))
