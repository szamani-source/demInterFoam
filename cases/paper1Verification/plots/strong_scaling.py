#!/usr/bin/env python3
"""Strong scaling: speed-up vs cores for the resolved and unresolved cases (from scaling_stats.py output).
usage: strong_scaling.py <summary.txt> <out>"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
rows = [l.split() for l in open(sys.argv[1]).read().splitlines()[1:]]
f, ax = ps.fig(ps.SINGLE, 0.8)
labels = {'res': 'resolved, 432k cells, 1 sphere', 'unr': 'unresolved, 10k cells, 30 558 particles'}
for i, k in enumerate(('res', 'unr')):
    r = [x for x in rows if x[0] == k]
    n = [int(x[1]) for x in r]; t = [float(x[2]) for x in r]
    ax.plot(n, [t[0] / v for v in t], 'o-', color=ps.C[i], label=labels[k])
ax.plot([1, 4], [1, 4], color=ps.REF, lw=0.8, ls='--', label='ideal')
ax.set_xlabel('cores'); ax.set_ylabel('speed-up'); ax.set_xticks([1, 2, 4]); ax.set_yticks([1, 2, 3, 4, 5])
ax.legend(loc='upper left')
f.tight_layout(); ps.save(f, sys.argv[2])
