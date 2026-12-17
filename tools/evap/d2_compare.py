#!/usr/bin/env python3
"""Compare 3D isothermal drop evaporation with the 1D ALE reference
(ref1d.evap_sphere, includes the diffusion transient and Stefan flow)."""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from d2_analysis import analyse
from ref1d import evap_sphere
out = {}
for c in sys.argv[1:]:
    d = analyse(c)
    P = d['P']
    tq = np.linspace(d['t'][-1]/20, d['t'][-1], 20)
    ref = evap_sphere(d['R'][0], 1.2407*P['L'], P['rhoG'], P['evap']['D0'], P['rhoL'], d['Ys'], P['Yinf'],
                      list(tq), n=300, dt=5e-7)
    Rr = np.array([r[1] for r in ref]); mr = np.array([r[2] for r in ref])
    Rf = np.interp(tq, d['t'], d['R'])
    # foam rate averaged over a window to remove step-to-step noise
    mf = np.array([np.mean(d['m'][(d['t'] > t - tq[0]/2) & (d['t'] <= t + tq[0]/2)]) for t in tq])
    print(os.path.basename(c))
    for t, a, b, m1, m2 in zip(tq[::4], Rf[::4], Rr[::4], mf[::4], mr[::4]):
        print(f"  t={t*1e3:6.2f} ms  R foam {a*1e6:6.3f} um  ref {b*1e6:6.3f} um   mdot foam/ref {m1/m2:.4f}")
    out[c] = dict(t=tq.tolist(), Rf=Rf.tolist(), Rr=Rr.tolist(), mf=mf.tolist(), mr=mr.tolist())
json.dump(out, open('d2_compare.json', 'w'))
