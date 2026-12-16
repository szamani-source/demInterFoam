#!/usr/bin/env python3
"""Shape oscillation of a drop released as a prolate spheroid (octant case):
semi-axes from the second moments of alpha (a = sqrt(5<x^2>), b = sqrt(5<y^2>)),
damped-cosine fit of (a - b)/R, compared with Lamb's n = 2 frequency
omega^2 = n(n-1)(n+1)(n+2) sigma / (R^3 ((n+1) rhoL + n rhoG)) and the
viscous decay time tau = R^2 / ((n-1)(2n+1) nuL)."""
import sys, os, json, numpy as np
from scipy.optimize import curve_fit
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times, read_field
out = {}
for c in sys.argv[1:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    ts = [t for t in times(c) if float(t) > 0]
    C = None
    n = len(field(c, ts[0], 'alpha.water'))
    # cell centres: from the blockMesh layout is not stored; use 0/C if kept
    Cf = os.path.join(c, 'constant', 'C')
    C = read_field(Cf)
    V = read_field(os.path.join(c, 'constant', 'V'))
    T, D = [], []
    for t in ts:
        a = field(c, t, 'alpha.water', n); w = a*V
        x2 = (w*C[:, 0]**2).sum()/w.sum(); y2 = (w*C[:, 1]**2).sum()/w.sum(); z2 = (w*C[:, 2]**2).sum()/w.sum()
        T.append(float(t)); D.append((np.sqrt(5*x2) - np.sqrt(5*0.5*(y2 + z2)))/P['R'])
    T = np.array(T); D = np.array(D)
    R = P['R']; s = P['sigma']; rl = P['rhoL']; rg = P['p']*P['WG']*1e-3/(8.314462618*P['TG'])
    om = np.sqrt(24*s/(R**3*(3*rl + 2*rg))); tau = R**2/(5*P['muL']/rl)
    f = lambda t, A, w, k, ph, c0: A*np.exp(-t/k)*np.cos(w*t + ph) + c0
    p, _ = curve_fit(f, T, D, p0=[D[0], om, tau, 0, 0], maxfev=20000)
    out[c] = dict(t=T.tolist(), D=D.tolist(), omega=p[1], tau=p[2], omegaLamb=om, tauLamb=tau)
    print(f'{c}: period {2*np.pi/p[1]*1e6:.2f} us (Lamb {2*np.pi/om*1e6:.2f}, ratio {om/p[1]:.4f}); '
          f'decay time {p[2]*1e6:.1f} us (viscous theory {tau*1e6:.1f}, ratio {p[2]/tau:.3f})')
json.dump(out, open('lamb_results.json', 'w'))
