#!/usr/bin/env python3
"""Quasi-steady wet-bulb state of a pure-water drop in a stagnant gas
(same property model as evapInterFoam: constant k, cp, rho*D; vapour cp
taken equal to the gas cp; IAPWS saturation pressure, Watson latent heat).
Solves rhoD ln(1+B_M) = (k/cp) ln(1+B_T)."""
import numpy as np
from scipy.optimize import brentq

def pSat(T):
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
         -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
         -0.23855557567849, 0.65017534844798e3]
    th = T + n[8]/(T - n[9]); A = th*th + n[0]*th + n[1]; B = n[2]*th*th + n[3]*th + n[4]
    C = n[5]*th*th + n[6]*th + n[7]
    return 1e6*(2*C/(-B + np.sqrt(B*B - 4*A*C)))**4

def Ysat(T, p=101325, Wv=18.015, Wg=28.96):
    X = min(pSat(T)/p, 0.999); return X*Wv/(X*Wv + (1 - X)*Wg)

def Lh(T):
    return 2.257e6*(max(647.1 - T, 0)/(647.1 - 373.15))**0.38

def wetbulb(Tinf, Yinf, rhoD, k, cp):
    f = lambda Ts: rhoD*np.log(1 + (Ysat(Ts) - Yinf)/(1 - Ysat(Ts))) - k/cp*np.log(1 + cp*(Tinf - Ts)/Lh(Ts))
    Ts = brentq(f, 274, min(Tinf, 372.9))
    BM = (Ysat(Ts) - Yinf)/(1 - Ysat(Ts))
    return Ts, Ysat(Ts), BM

if __name__ == '__main__':
    rhoD = 101325*28.96/(8314.46*298.15)*2.6e-5
    for Tinf in [373.15, 423.15, 473.15]:
        Ts, Ys, BM = wetbulb(Tinf, 0.0, rhoD, 0.0263, 1007.0)
        K = 8*rhoD*np.log(1 + BM)/998
        print(f"Tinf={Tinf-273.15:.0f}C  Ts={Ts-273.15:.2f}C  Ys={Ys:.4f}  B_M={BM:.4f}  K={K:.3e} m2/s  life(50um)={2.5e-9/K:.3f}s")


def wetbulb_mix(Tinf, Yinf, P, R, Rinf, D0=2.6e-5, T0=298.15, p=101325.0):
    """Quasi-steady drop state with an air + vapour gas whose properties follow
    the OpenFOAM multiComponentMixture rules (mass-weighted cp, mu, Pr;
    W from 1/sum(Y/W)); rho*D = p W D0/(R T0) (nD = 1). Solves the radial
    species and energy ODEs from R to Rinf for (Ts, mdot)."""
    from scipy.integrate import solve_ivp
    from scipy.optimize import fsolve
    Ru = 8314.46
    Wv, Wa = P['WV'], P['WG']
    def props(Y):
        W = 1/(Y/Wv + (1 - Y)/Wa)
        cp = Y*P['cpV'] + (1 - Y)*P['cpG']
        mu = Y*P['muV'] + (1 - Y)*P['muG']
        Pr = Y*P['muV']*P['cpV']/P['kV'] + (1 - Y)*P['muG']*P['cpG']/P['kG']
        return p*W*D0/(Ru*T0), cp, cp*mu/Pr
    def rhs(r, s, m):
        Y, T, q = s
        rD, cp, k = props(min(max(Y, 0), 1))
        A = 4*np.pi*r*r
        return [m*(Y - 1)/(A*rD), q/(A*k), m*cp*q/(A*k)]
    def res(x):
        Ts, lm = x; m = np.exp(lm)
        Ys = Ysat(Ts, p, Wv, Wa)
        sol = solve_ivp(rhs, (R, Rinf), [Ys, Ts, m*Lh(Ts)], args=(m,), rtol=1e-10, atol=1e-14, method='LSODA')
        Y, T, q = sol.y[:, -1]
        return [Y - Yinf, (T - Tinf)/100]
    Ts0, _, BM = wetbulb(Tinf, Yinf, props(0)[0], P['kG'], P['cpG'])
    m0 = 4*np.pi*props(0)[0]*np.log(1 + BM)/(1/R - 1/Rinf)
    Ts, lm = fsolve(res, [Ts0, np.log(m0)], xtol=1e-12)
    return Ts, np.exp(lm)
