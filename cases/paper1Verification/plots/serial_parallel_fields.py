#!/usr/bin/env python3
"""Serial vs 2-processor fields for the half-immersed resolved sphere on the periodic plane
(cases/parallelBoundaryTests surface_plane_S / _P, 9 steps after the restart). The processor
boundary is at x = 0 and the periodic plane at x = +-6 mm, split between the processors.
Panels: alpha (with the sphere), |U_P - U_S|, |alpha_P - alpha_S| in the plane y = 0.
usage: serial_parallel_fields.py <S case> <P case> <out>"""
import sys, os, re, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
from matplotlib.colors import LogNorm, LinearSegmentedColormap

S, P, out = sys.argv[1:4]
n = (24, 24, 32); L, H = 6e-3, 16e-3


def rd(f, vec=False):
    s = open(f).read(); i = s.index('internalField'); s = s[i:]
    b = s.index('(') + 1; e = s.index('\n)', b)
    a = np.array(s[b:e].replace('(', ' ').replace(')', ' ').split(), float)
    return a.reshape(n[2], n[1], n[0], 3) if vec else a.reshape(n[2], n[1], n[0])


def last(c):
    return max([t for t in os.listdir(c) if re.match(r'^[0-9.e-]+$', t)], key=float)


tS, tP = last(S), last(P)
aS, aP = rd(f'{S}/{tS}/alpha.water'), rd(f'{P}/{tP}/alpha.water')
US, UP = rd(f'{S}/{tS}/U', True), rd(f'{P}/{tP}/U', True)
pS, pP = rd(f'{S}/{tS}/p_rgh'), rd(f'{P}/{tP}/p_rgh')
lam = rd(f'{S}/{tS}/lambda')
dU = np.linalg.norm(UP - US, axis=-1); da = abs(aP - aS); dp = abs(pP - pS)
Umax = np.linalg.norm(US, axis=-1).max()
print('t S %s P %s; max |U| %.3g m/s' % (tS, tP, Umax))
print('max |dU| %.2e m/s, max |dalpha| %.2e, max |dp_rgh| %.2e Pa (p_rgh range %.3g Pa)'
      % (dU.max(), da.max(), dp.max(), pS.max() - pS.min()))
x = (np.arange(n[0]) + 0.5) * 2 * L / n[0] * 1e3 - L * 1e3
z = (np.arange(n[2]) + 0.5) * H / n[2] * 1e3
j = n[1] // 2   # cells either side of y = 0: average the two
sl = lambda f: 0.5 * (f[:, j - 1, :] + f[:, j, :])
f, ax = ps.fig(ps.DOUBLE, 0.34, ncols=3, sharey=True)
cm = LinearSegmentedColormap.from_list('w', ['#ffffff', '#9dc8f7'])
m0 = ax[0].pcolormesh(x, z, sl(aS), cmap=cm, vmin=0, vmax=1, shading='auto', rasterized=True)
f.colorbar(m0, ax=ax[0], fraction=0.05, pad=0.02, ticks=[0, 0.5, 1])
ax[0].contour(x, z, sl(lam), [0.5], colors=ps.C[1], linewidths=1.0)
ax[0].contour(x, z, sl(aS), [0.5], colors=ps.REF, linewidths=0.6)
ax[0].set_title(r'(a) $\alpha$, serial', loc='left', fontsize=8)
for k, (F, lab, lo, hi) in enumerate(((dU, r'(b) $|\mathbf{u}_P-\mathbf{u}_S|$ (m/s)', 1e-10, 1e-4),
                                      (da, r'(c) $|\alpha_P-\alpha_S|$', 1e-12, 1e-6))):
    A = ax[k + 1]
    m = A.pcolormesh(x, z, np.maximum(sl(F), lo), norm=LogNorm(lo, hi), cmap='Blues', shading='auto', rasterized=True)
    A.contour(x, z, sl(lam), [0.5], colors=ps.C[1], linewidths=1.0)
    A.contour(x, z, sl(aS), [0.5], colors=ps.REF, linewidths=0.6)
    f.colorbar(m, ax=A, fraction=0.05, pad=0.02)
    A.set_title(lab, loc='left', fontsize=8)
for A in ax:
    A.set_aspect('equal'); A.grid(False); A.set_xlabel('$x$ (mm)')
    A.axvline(0, color='0.5', lw=0.6, ls='--')
ax[0].set_ylabel('$z$ (mm)')
ax[0].text(0.3, 8, 'processor\nboundary', fontsize=6, color='0.35', va='top')
ax[0].text(-5.6, 8, 'periodic\nplane\n$x=\\pm 6$ mm', fontsize=6, color='0.35', va='top')
f.tight_layout(w_pad=0.5)
ps.save(f, out)
