#!/usr/bin/env python3
"""Drop held in a uniform hot stream (quarter domain): drag from the holding
acceleration, evaporation rate and drop temperature, compared with the
standard spray correlations (Ranz-Marshall, Clift/Abramzon-Sirignano,
Schiller-Naumann)."""
import sys, os, re, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import logfile
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from wetbulb import Ysat, Lh

def load(case):
    txt = open(logfile(case)).read()
    t = np.array([float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)])
    ev = np.array(re.findall(r'^Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)', txt, re.M), float)
    hd = np.array(re.findall(r'^holdDrop: x = (\S+) u = (\S+) g = (\S+) liquidMass = (\S+)', txt, re.M), float)
    n = min(len(t), len(ev), len(hd))
    return t[:n], ev[:n], hd[:n]

def correlations(P, Ts, R):
    Ru = 8314.46; p = P['p']
    Tf = Ts + (P['TG'] - Ts)/3                      # 1/3 rule film temperature
    Ys = Ysat(Ts); Yf = Ys*2/3 + P['Yinf']/3
    W = 1/(Yf/P['WV'] + (1 - Yf)/P['WG'])
    rho_f = p*W/(Ru*Tf); rho_inf = p*P['WG']/(Ru*P['TG'])
    D_f = P['evap']['D0']*(Tf/P['evap'].get('TD0', 298.15))**P['evap'].get('nD', 1.75)
    mu = P['muG']; cp = P['cpG']; k = P['kG']
    d = 2*R; U = P['Uinf']
    Re = rho_inf*U*d/mu
    Sc = mu/(rho_f*D_f); Pr = mu*cp/k
    BM = (Ys - P['Yinf'])/(1 - Ys)
    F = lambda B: (1 + B)**0.7*np.log(1 + B)/B
    Sh_RM = 2 + 0.6*Re**0.5*Sc**(1/3)
    Sh0 = 1 + (1 + Re*Sc)**(1/3)*max(Re, 1)**0.077
    Sh_AS = 2 + (Sh0 - 2)/F(BM)
    base = np.pi*d*rho_f*D_f*np.log(1 + BM)
    CD_SN = 24/Re*(1 + 0.15*Re**0.687)
    return dict(Re=Re, Sc=Sc, Pr=Pr, BM=BM, m_RM=base*Sh_RM, m_AS=base*Sh_AS, m_still=base*2,
                Sh_RM=Sh_RM, Sh_AS=Sh_AS, CD_SN=CD_SN, rho_inf=rho_inf)

if __name__ == '__main__':
    from foamio import logfile, field, times, read_field
    res = {}
    for c in sys.argv[1:]:
        P = json.load(open(os.path.join(c, 'params.json')))
        t, ev, hd = load(c)
        k = t > 0.5*t[-1]
        g = -hd[k, 2].mean(); Mq = hd[k, 3].mean()
        Vq = ev[k, 1].mean(); R = (3*4*Vq/(4*np.pi))**(1/3)
        m = 4*ev[k, 0].mean()
        # drop temperature from the last written field
        V = read_field(os.path.join(c, '0', 'V'))
        tl = times(c)[-1]
        a = field(c, tl, 'alpha.water', len(V)); T = field(c, tl, 'T', len(V))
        liq = a > 0.5
        Tl = np.sum((a*V*T)[liq])/np.sum((a*V)[liq])
        cr = correlations(P, Tl, R)
        F = 4*Mq*g
        CD = F/(0.5*cr['rho_inf']*P['Uinf']**2*np.pi*R**2)
        Sh_sim = m/(cr['m_still']/2)
        out = dict(R=R, Tl=Tl - 273.15, CD=CD, m=m, Sh=Sh_sim, x_um=hd[k, 0].mean()*1e6, **cr)
        res[c] = out
        print(f"{os.path.basename(c)}: Re={cr['Re']:.2f} Sc={cr['Sc']:.2f} Pr={cr['Pr']:.2f} B_M={cr['BM']:.4f}  R={R*1e6:.2f} um  T_drop={Tl-273.15:.2f} C")
        print(f"   drag C_D = {CD:.3f}  (Schiller-Naumann {cr['CD_SN']:.3f}, ratio {CD/cr['CD_SN']:.3f}); mean drift x = {out['x_um']:.2f} um")
        print(f"   evaporation {m:.4e} kg/s -> Sh = {Sh_sim:.3f}; Ranz-Marshall {cr['Sh_RM']:.3f} ({m/cr['m_RM']:.3f}x), "
              f"Abramzon-Sirignano/Clift {cr['Sh_AS']:.3f} ({m/cr['m_AS']:.3f}x), still gas 2.0")
    json.dump(res, open('stream_results.json', 'w'), indent=1, default=float)
