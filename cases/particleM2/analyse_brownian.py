#!/usr/bin/env python3
"""Mean-square displacement of the Brownian case vs 6 D t, D = kB T/(3 pi mu d).
Usage: analyse_brownian.py <case> [out.png]"""
import json, os, sys
import numpy as np
c = sys.argv[1]
P = json.load(open(os.path.join(c, 'params.json')))
d = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'))
ids = np.unique(d[:, 2]).astype(int)
t = np.unique(d[:, 0])
X = np.full((len(t), ids.max() + 1, 3), np.nan)
ti = np.searchsorted(t, d[:, 0])
X[ti, d[:, 2].astype(int)] = d[:, 3:6]
dx = X - X[0]
msd = np.nanmean(np.sum(dx**2, axis=2), axis=1)
kB = 1.380649e-23; T = 293.15
D = kB*T/(3*np.pi*P['muL']*P['d'])
t0 = t - t[0]
fit = np.sum(msd[1:]*t0[1:])/np.sum(t0[1:]**2)/6
print('N %d steps %d  D_sim %.4g  D_Stokes-Einstein %.4g  ratio %.3f' % (len(ids), len(t), fit, D, fit/D))
# per-component check
for k, n in enumerate('xyz'):
    m = np.nanmean(dx[:, :, k]**2, axis=1)
    print('  %s: D %.4g' % (n, np.sum(m[1:]*t0[1:])/np.sum(t0[1:]**2)/2))
if len(sys.argv) > 2:
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(5, 4))
    ax.plot(t0*1e3, msd*1e12, 'o', ms=3, label='simulation (%d particles)' % len(ids))
    ax.plot(t0*1e3, 6*D*t0*1e12, 'k-', label='6 D t, Stokes-Einstein')
    ax.set_xlabel('t (ms)'); ax.set_ylabel('MSD (um^2)'); ax.legend()
    ax.set_title('Brownian motion, d = %.1f um in water' % (P['d']*1e6))
    fig.tight_layout(); fig.savefig(sys.argv[2], dpi=130)
json.dump(dict(D_sim=fit, D_SE=D, ratio=fit/D), open(os.path.join(c, 'brownian.json'), 'w'))
