#!/usr/bin/env python3
"""Isothermal diffusion-limited drop evaporation (d2-law) in a 3D octant:
evaporation rate vs quasi-steady theory
    mdot = 4 pi rho D ln(1+B) / (1/R - 1/Rinf),  B = (Ys - Yinf)/(1 - Ys)
and d2 slope K = 8 rho D ln(1+B)/rho_l (Rinf -> inf)."""
import sys, os, re, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import logfile

def load(case):
    P = json.load(open(os.path.join(case, 'params.json')))
    txt = open(logfile(case)).read()
    t = np.array([float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)])
    ev = np.array(re.findall(r'^Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)  liquid mass = (\S+)  vapour mass = (\S+)', txt, re.M), float)
    n = min(len(t), len(ev))
    return P, t[:n], ev[:n]

def analyse(case):
    P, t, ev = load(case)
    Wv, Wg = 18.015, 28.96
    X = P['evap']['pSat']/101325; Ys = X*Wv/(X*Wv + (1 - X)*Wg)
    B = (Ys - P['Yinf'])/(1 - Ys)
    rhoD = P['rhoG']*P['evap']['D0']
    Rinf = 1.2407*P['L']
    V = 8*ev[:, 1]
    R = (3*V/(4*np.pi))**(1/3)
    mth = 4*np.pi*rhoD*np.log(1 + B)/(1/R - 1/Rinf)
    m = 8*ev[:, 0]
    K = 8*rhoD*np.log(1 + B)/P['rhoL']
    return dict(P=P, t=t, R=R, m=m, mth=mth, K=K, B=B, Ys=Ys)

if __name__ == '__main__':
    for c in sys.argv[1:]:
        d = analyse(c)
        t, R, m, mth = d['t'], d['R'], d['m'], d['mth']
        k = t > 0.1*t[-1]
        # d2 slope from liquid volume (fit over the second half)
        h = t > 0.5*t[-1]
        Kfit = -np.polyfit(t[h], (2*R[h])**2, 1)[0]
        # slope corrected for the finite domain at mean radius
        Rm = R[h].mean(); Kth = d['K']/(1 - Rm/(1.2407*d['P']['L']))
        print(f"{os.path.basename(c):14s} R/h(0)={d['P']['cpr']}  t_end={t[-1]:.4f}  R_end/R0={R[-1]/R[0]:.3f}  "
              f"rate/theory mean {np.mean(m[k]/mth[k]):.4f} (min {np.min(m[k]/mth[k]):.3f}, max {np.max(m[k]/mth[k]):.3f})  "
              f"d2-slope {Kfit:.4e} vs {Kth:.4e} ({(Kfit/Kth-1)*100:+.2f}%)")
