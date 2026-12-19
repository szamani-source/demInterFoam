#!/usr/bin/env python3
"""Hindered settling of 3 um silica (Paper 1, sec. crowded particles): u/u0 vs solids fraction.
Values from the runs of 17 Dec 2026 (cases/hinderedSettling, see project notes):
explicit DEM 0.97, 0.61, 0.35, 0.19 at phi 0.01, 0.1, 0.2, 0.3; coarse-grained DEM (l = 2) 0.38, 0.21 at 0.2, 0.3.
Band: (1 - phi)^n, n = 4.48 (non-Brownian) to 5.6 (Brownian 1-3 um silica, Brzinski & Durian 2018).
usage: hindered_settling.py <out>"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps

out = sys.argv[1]
phi = np.linspace(0, 0.32, 200)
f, ax = ps.fig(ps.SINGLE, 0.75)
ax.fill_between(phi, (1 - phi) ** 5.6, (1 - phi) ** 4.48, color='#d9d9d9', lw=0,
                label='$(1-\\phi)^n$, $n$ = 4.48-5.6')
ax.plot(phi, (1 - phi) ** 4.65, color=ps.REF, lw=0.6, ls=':', label='Richardson-Zaki, $n$ = 4.65')
ax.plot([0.01, 0.1, 0.2, 0.3], [0.97, 0.61, 0.35, 0.19], 'o-', color=ps.C[0], ms=4, label='explicit DEM')
ax.plot([0.2, 0.3], [0.38, 0.21], 's--', color=ps.C[1], ms=4, label='coarse-grained DEM ($l=2$)')
ax.set_xlabel(r'solids volume fraction $\phi$'); ax.set_ylabel(r'$u/u_0$')
ax.set_xlim(0, 0.32); ax.set_ylim(0, 1.02)
ax.legend(loc='upper right')
ps.save(f, out)
