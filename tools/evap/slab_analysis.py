#!/usr/bin/env python3
"""Two-layer transient conduction: compare evapInterFoam with the exact
solution for two semi-infinite media brought into contact."""
import sys, json, os, numpy as np
from math import erf, sqrt
sys.path.insert(0, os.path.dirname(__file__))
from foamio import field, times

def analytic(x, t, P, xi):
    aL = P['kL']/(P['rhoL']*P['cpL']); aG = P['kG']/(P['rhoG']*P['cpG'])
    eL = sqrt(P['kL']*P['rhoL']*P['cpL']); eG = sqrt(P['kG']*P['rhoG']*P['cpG'])
    Ti = (eL*P['TL'] + eG*P['TG'])/(eL + eG)
    T = np.empty_like(x)
    for i, xx in enumerate(x - xi):
        if xx < 0:
            T[i] = Ti + (P['TL'] - Ti)*erf(-xx/(2*sqrt(aL*t)))
        else:
            T[i] = Ti + (P['TG'] - Ti)*erf(xx/(2*sqrt(aG*t)))
    return T, Ti

def run(case):
    P = json.load(open(os.path.join(case, 'params.json')))
    n = P['n']; h = (P['x1'] - P['x0'])/n
    x = P['x0'] + h*(np.arange(n) + 0.5)
    ts = times(case)
    a0 = field(case, ts[0], 'alpha.water', n)
    out = []
    for t in ts[1:]:
        T = field(case, t, 'T', n); a = field(case, t, 'alpha.water', n)
        Ta, Ti = analytic(x, float(t), P, P['xi'])
        # heat gained by the liquid (per unit area) vs exact
        QL = np.sum(a*P['rhoL']*P['cpL']*(T - P['TL']))*h
        aLd = P['kL']/(P['rhoL']*P['cpL'])
        eL = sqrt(P['kL']*P['rhoL']*P['cpL'])
        QLa = 2*eL*(Ti - P['TL'])*sqrt(float(t)/np.pi)   # exact, semi-infinite liquid
        out.append(dict(t=float(t), QL=QL, QLexact=QLa,
                        errLinf_gas=float(np.max(np.abs(T - Ta)[x > P['xi']])),
                        Tint_cell=float(T[np.argmin(np.abs(x - P['xi']))])))
    return x, T, Ta, Ti, out

if __name__ == '__main__':
    for c in sys.argv[1:]:
        x, T, Ta, Ti, out = run(c)
        o = out[-1]
        print(f"{os.path.basename(c):12s} t={o['t']:.3f}  Q_liquid={o['QL']:.4g} J/m2  exact={o['QLexact']:.4g}"
              f"  ratio={o['QL']/o['QLexact']:.4f}  max|T-Texact| gas={o['errLinf_gas']:.3g} K")
