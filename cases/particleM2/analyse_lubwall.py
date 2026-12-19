#!/usr/bin/env python3
"""Point particle settling onto a wall: velocity vs gap, against the
overdamped model v = W/(beta + c(h)) (beta = 3 pi mu d, c = lubrication model)
and Brenner's (1961) exact wall correction for context.
Usage: analyse_lubwall.py <out.png> <case> ..."""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

def brenner(a, h):
    al = np.arccosh(1 + h/a); s = 0
    for n in range(1, 200):
        s += n*(n+1)/((2*n-1)*(2*n+3))*((2*np.sinh((2*n+1)*al) + (2*n+1)*np.sinh(2*al))
             /(4*np.sinh((n+0.5)*al)**2 - (2*n+1)**2*np.sinh(al)**2) - 1)
    return 4/3*np.sinh(al)*s

fig, ax = plt.subplots(figsize=(6, 4.2))
for c in sys.argv[2:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    d = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'))
    t, z, w = d[:, 0], d[:, 5], d[:, 8]
    R = P['d']/2; mu = P['muL']
    h = z - R
    W = (P['rhoP'] - P['rhoL'])*np.pi/6*P['d']**3*P['g']
    beta = 3*np.pi*mu*P['d']
    vS = W/beta
    m = h > 0
    ax.loglog(h[m]/R, -w[m]/vS, '.', ms=3, label=P.get('label', os.path.basename(c)))
hh = np.geomspace(1e-2, 3, 200)
lub = np.where(hh < 0.5, 6*np.pi*mu*R**2*(1/np.maximum(hh*R, 0.01*R) - 1/(0.5*R)), 0)
ax.loglog(hh, beta/(beta + lub), 'k-', lw=1, label='model: Stokes + lubrication')
ax.loglog(hh, [1/brenner(R, x*R) for x in hh], 'k--', lw=1, label='Brenner 1961 exact')
ax.set_xlabel('gap / R'); ax.set_ylabel('settling velocity / Stokes velocity')
ax.set_ylim(5e-3, 2); ax.legend(fontsize=8); ax.set_title('Point particle settling onto a wall')
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=130)
# print a few values
for c in sys.argv[2:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    d = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'))
    R = P['d']/2; h = (d[:, 5] - R)/R; w = d[:, 8]
    W = (P['rhoP'] - P['rhoL'])*np.pi/6*P['d']**3*P['g']; vS = W/(3*np.pi*P['muL']*P['d'])
    out = []
    for x in [1.0, 0.3, 0.1, 0.03, 0.012]:
        i = np.argmin(np.abs(h - x)); out.append('h/R %.3f: v/vS %.3f' % (h[i], -w[i]/vS))
    print(os.path.basename(c), '; '.join(out))
