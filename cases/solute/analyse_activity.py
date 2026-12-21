#!/usr/bin/env python3
"""T2: water activity. Evaporation rate of the receding film vs the
quasi-steady Stefan solution j = rho_g D/L ln[(1 - Y_out)/(1 - Y_s)],
Y_s from a_w pSat(T) (IAPWS), L the current gas column, a_w from the
solute model (constant, or Raoult with the surface-cell w of the run).

Usage: analyse_activity.py <case> ...
"""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
from analyse_film import solute_log


def psat(T):
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2,
         0.12020824702470e5, -0.32325550322333e7, 0.14915108613530e2,
         -0.48232657361591e4, 0.40511340542057e6, -0.23855557567849,
         0.65017534844798e3]
    th = T + n[8]/(T - n[9])
    A = th*th + n[0]*th + n[1]; B = n[2]*th*th + n[3]*th + n[4]
    C = n[5]*th*th + n[6]*th + n[7]
    x = 2*C/(-B + np.sqrt(B*B - 4*A*C))
    return 1e6*x**4


def aw_of(S, w):
    act = S.get("activity", "none")
    if act == "constant":
        return float(S.get("activityValue", 1))*np.ones_like(w)
    if act == "raoult":
        Mw = float(S.get("molWeightSolvent", 18.015)); Ms = float(S.get("molWeightSolute", 58.44))
        i = float(S.get("vantHoff", 1))
        nw = (1 - w)/Mw; ns = i*w/Ms
        return nw/(nw + ns)
    return np.ones_like(w)


def analyse(case):
    F = json.load(open(os.path.join(case, "film.json")))
    P = json.load(open(os.path.join(case, "params.json")))
    S = F["solute"]
    L = solute_log(case)
    t, Vl, ws = L[:, 0], L[:, 7], L[:, 5]
    h = Vl/F["A"]
    s = P["x0"] + h
    Lg = P["x1"] - s
    # rate from a smoothed derivative over windows of ~50 us
    tc, rate, rate_th = [], [], []
    X = lambda a: np.minimum(a*psat(F["T"])/P["p"], 0.999)
    for t0 in np.arange(2e-4, t[-1] - 5e-5, 1e-4):
        m = (t >= t0) & (t < t0 + 1e-4)
        if m.sum() < 5:
            continue
        v = -np.polyfit(t[m], h[m], 1)[0]
        a = aw_of(S, ws[m]).mean()
        Xs = X(a); Ys = Xs*18.015/(Xs*18.015 + (1 - Xs)*28.96)
        j = P["rhoG"]*P["evap"]["D0"]/Lg[m].mean()*np.log(1/(1 - Ys))
        tc.append(t0); rate.append(v); rate_th.append(j/P["rhoL"])
    r = np.array(rate)/np.array(rate_th)
    print("%s: activity %s, mean a_w %.4f..%.4f, rate/Stefan %.4f (min %.4f max %.4f)"
          % (os.path.basename(case), S.get("activity", "none"),
             aw_of(S, ws[t > 2e-4]).max(), aw_of(S, ws[t > 2e-4]).min(),
             r.mean(), r.min(), r.max()))
    return dict(case=os.path.basename(case), t=tc, v=rate, vth=rate_th, ratio=r.tolist())


if __name__ == "__main__":
    R = [analyse(c) for c in sys.argv[1:]]
