#!/usr/bin/env python3
"""Stefan tube (isothermal, diffusion-limited evaporation with Stefan flow):
compare the evaporation rate with m'' = rho D / L ln((1-Yinf)/(1-Ys)), with L
the current gas-column length, and check the liquid mass balance."""
import sys, os, re, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import logfile

def series(case):
    P = json.load(open(os.path.join(case, 'params.json')))
    txt = open(logfile(case)).read()
    t = [float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)]
    ev = re.findall(r'^Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)  liquid mass = (\S+)  vapour mass = (\S+)', txt, re.M)
    ev = np.array(ev, float)[:len(t)]
    return P, np.array(t), ev

def theory(P, Vl):
    A = 1e-8
    Wv, Wg = 18.015, 28.96
    X = P['evap']['pSat']/101325; Ys = X*Wv/(X*Wv + (1 - X)*Wg)
    xi = P['x0'] + Vl/A
    L = P['x1'] - xi
    return P['rhoG']*P['evap']['D0']/L*np.log((1 - P['Yinf'])/(1 - Ys))*A, Ys

if __name__ == '__main__':
    for c in sys.argv[1:]:
        P, t, ev = series(c)
        mth, Ys = theory(P, ev[:, 1])
        # quasi-steady after a few diffusion times (L^2/D = 0.04 s)
        k = t > 0.15
        err = (ev[k, 0]/mth[k] - 1)
        dt = np.diff(np.concatenate([[0], t]))
        evap_int = np.sum(ev[:, 0]*dt)
        lost = ev[0, 2] - ev[-1, 2]
        print(f"{os.path.basename(c):26s} h={(P['x1']-P['x0'])/P['n']*1e6:.1f}um  rate err (t>0.15s) "
              f"mean {err.mean()*100:+.3f}%  max {np.abs(err).max()*100:.3f}%   "
              f"liquid lost / integrated mDot = {lost/evap_int:.4f}  "
              f"(lost - vapour in gas - outflow ok if ~1)")
