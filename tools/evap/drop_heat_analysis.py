#!/usr/bin/env python3
"""Drop heating in quiescent hot ideal gas: mean liquid temperature vs time,
evapInterFoam (3D octant) vs 1D spherical Lagrangian reference."""
import sys, os, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ref1d import solve
from foamio import logfile

def foam_series(case):
    P = json.load(open(os.path.join(case, 'params.json')))
    log = open(logfile(case)).read()
    return P

def mean_T(case, t, P):
    from foamio import logfile, field
    import subprocess
    V = np.load(os.path.join(case, 'V.npy'))
    a = field(case, t, 'alpha.water', len(V)); T = field(case, t, 'T', len(V))
    w = a*V
    return np.sum(w*T)/np.sum(w), np.sum(w)

if __name__ == '__main__':
    out = {}
    for case in sys.argv[1:]:
        P = json.load(open(os.path.join(case, 'params.json')))
        from foamio import times
        ts = [t for t in times(case) if float(t) > 0]
        out[case] = [(float(t),) + mean_T(case, t, P) for t in ts]
    P = json.load(open(os.path.join(sys.argv[1], 'params.json')))
    tt = sorted({x[0] for v in out.values() for x in v})
    # equivalent radius of the discretised drop (octant volume x 8)
    Vl0 = out[sys.argv[1]][0][2]*8
    R = (3*Vl0/(4*np.pi))**(1/3); Rinf = 1.2407*P['L']
    print(f'equivalent R = {R*1e6:.3f} um (nominal {P["R"]*1e6:.1f})')
    ref = solve(P, 'spherical', R, Rinf - R, tt, nl=100, ng=1500, dt=2e-6, stretch=200)
    for (t, c, T, f) in ref:
        Vl = 4/3*np.pi*(f[1:101]**3 - f[:100]**3)
        Tm = np.sum(Vl*T[:100])/np.sum(Vl)
        line = f"t={t:.4f} ref Tl={Tm:.3f}"
        for case, v in out.items():
            for x in v:
                if abs(x[0] - t) < 1e-9:
                    line += f"  {os.path.basename(case)} {x[1]:.3f} (err {x[1]-Tm:+.3f})"
        print(line)
    json.dump({k: v for k, v in out.items()}, open('drop_heat_series.json', 'w'))
