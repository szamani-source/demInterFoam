#!/usr/bin/env python3
"""Particle heights vs time for the bubble-column inversion.
usage: plot_heights.py tracks.npz out.png"""
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

d = np.load(sys.argv[1]); t, X = d['t'], d['x']        # X [nt, np, 3] in mm
z = X[:, :, 2]; nl = 20
L, D = z[:, :nl], z[:, nl:]
cL, cD = '#d9730d', '#3d4a5c'
fig, ax = plt.subplots(figsize=(7.5, 4.6), dpi=150)
for k in range(nl):
    ax.plot(t, L[:, k], color=cL, lw=0.6, alpha=0.35)
    ax.plot(t, D[:, k], color=cD, lw=0.6, alpha=0.35)
ax.plot(t, np.nanmean(L, 1), color=cL, lw=2.4, label='light (EPS, 100 kg/m$^3$), mean')
ax.plot(t, np.nanmean(D, 1), color=cD, lw=2.4, label='dense (steel, 7800 kg/m$^3$), mean')
ax.axhline(150, color='#4a90c2', lw=1, ls='--'); ax.text(t[-1], 151.5, 'initial water level', ha='right', va='bottom', fontsize=8, color='#4a90c2')
cross = np.argmax(np.nanmean(L, 1) > np.nanmean(D, 1))
if cross > 0:
    ax.axvline(t[cross], color='0.5', lw=0.8, ls=':')
    ax.text(t[cross], 75, '  means cross\n  t = %.2f s' % t[cross], fontsize=8, color='0.35')
ax.set_xlabel('time (s)'); ax.set_ylabel('particle height z (mm)')
ax.set_xlim(0, t[-1]); ax.set_ylim(0, 165)
ax.spines[['top', 'right']].set_visible(False)
ax.legend(frameon=False, loc='center right', fontsize=8)
ax.set_title('Bubble column, unresolved CFD-DEM-VOF: 20 light + 20 dense 2 mm spheres', fontsize=9)
fig.tight_layout(); fig.savefig(sys.argv[2])
