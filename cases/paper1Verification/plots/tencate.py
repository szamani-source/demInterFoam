#!/usr/bin/env python3
"""ten Cate et al. (2002) case E4 (Re 31.9): 15 mm nylon sphere settling in silicone oil,
100 x 100 x 160 mm box. (a) gap to the bottom vs time, (b) settling speed vs time.
Experiment: u_inf = 0.128 m/s (unbounded), measured u_max / u_inf = 0.955 (their Table II) -> 0.1222 m/s.
usage: tencate.py <out> case:label [case:label ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps

out = sys.argv[1]; cases = [a.split(':', 1) for a in sys.argv[2:]]
uinf, umax_exp = 0.128, 0.955 * 0.128
f, ax = ps.fig(ps.DOUBLE * 0.75, 0.38, ncols=2)
print('case  u_max (m/s)  u_max/u_inf  vs experiment')
for i, (c, lab) in enumerate(cases):
    P = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    t, z, w = P[:, 0], P[:, 5], -P[:, 8]
    gap = (z - 0.0075) * 1e3
    k = gap > 0.05
    ax[0].plot(t[k], gap[k], color=ps.C[i], label=lab)
    ax[1].plot(t[k], w[k], color=ps.C[i], label=lab)
    um = w[k].max()
    print('%-28s %.4f  %.3f  %+.1f %%' % (lab, um, um / uinf, 100 * (um / umax_exp - 1)))
ax[1].axhline(umax_exp, color=ps.REF, lw=0.8, ls='--')
ax[1].text(0.02, umax_exp + 0.002, r'experiment $u_{max}$ = 0.122 m/s', fontsize=7)
ax[1].axhline(uinf, color=ps.REF, lw=0.6, ls=':')
ax[1].text(0.02, uinf + 0.002, r'$u_\infty$ (unbounded) = 0.128 m/s', fontsize=7)
ax[0].set_ylabel('gap to the bottom (mm)'); ax[1].set_ylabel('settling speed (m/s)')
for a in ax:
    a.set_xlabel('$t$ (s)'); a.set_xlim(0, None)
ax[0].set_ylim(0, None); ax[1].set_ylim(0, 0.14)
ax[0].legend(loc='upper right')
ps.panel(ax[0], 'a'); ps.panel(ax[1], 'b')
f.tight_layout(w_pad=1.5)
ps.save(f, out)
