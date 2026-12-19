#!/usr/bin/env python3
"""Static drop (R = 2.5 mm water drop in air, sigma 0.07, g = 0), CSF vs potential force,
D/h = 5-40: (a) Laplace pressure error at t = 0.05 s, (b) largest spurious velocity over 0-0.05 s.
usage: static_drop.py <work dir with dr_{csf,potential}_{5,10,20,40}> <out>"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'tools'))
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
from drop_stats import stats

W, out = sys.argv[1], sys.argv[2]
dhs = [5, 10, 20, 40]
f, ax = ps.fig(ps.DOUBLE * 0.75, 0.36, ncols=2)
rows = []
for j, (force, lab) in enumerate((('csf', 'CSF'), ('potential', 'potential force'))):
    e, um, ue = [], [], []
    for dh in dhs:
        I, s = stats(os.path.join(W, f'dr_{force}_{dh}'))
        e.append(100 * s[-1, 2]); um.append(s[:, 3].max()); ue.append(s[-1, 3])
        rows.append((force, dh, s[-1, 1], 100 * s[-1, 2], s[:, 3].max(), s[-1, 4]))
    mk = 'o' if j == 0 else 's'
    ax[0].plot(dhs, e, marker=mk, color=ps.C[j], label=lab)
    ax[1].plot(dhs, um, marker=mk, color=ps.C[j], label=lab)
ax[0].axhline(0, color=ps.REF, lw=0.6)
ax[0].set_xscale('log', base=2); ax[1].set_xscale('log', base=2); ax[1].set_yscale('log')
for a in ax:
    a.set_xticks(dhs); a.set_xticklabels([str(d) for d in dhs]); a.minorticks_off() if a is ax[0] else None
    a.set_xlabel('drop diameter / cell size, $D/h$')
ax[1].set_xticks(dhs); ax[1].set_xticklabels([str(d) for d in dhs])
ax[0].set_ylabel(r'Laplace pressure error (%)'); ax[1].set_ylabel(r'max spurious speed (m/s)')
ax[0].legend(loc='upper right'); ps.panel(ax[0], 'a'); ps.panel(ax[1], 'b')
f.tight_layout(w_pad=2)
ps.save(f, out)
print('force  D/h  dp(Pa)  err(%)  max|U|(m/s)  rms|U| end')
for r in rows:
    print('%-9s %3d %7.2f %+6.2f %9.2e %9.2e' % r)
