#!/usr/bin/env python3
"""Drop in hot dry air with latent heat: liquid temperature vs quasi-steady
wet-bulb, evaporation rate vs rhoD ln(1+B_M)/(1/R - 1/Rinf) at the computed
liquid temperature."""
import sys, os, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times
from wetbulb import wetbulb, Ysat, wetbulb_mix
from d2_analysis import load

for c in sys.argv[1:]:
    P, t, ev = load(c)
    V = np.load(os.path.join(c, 'V.npy'))
    rhoD = P['p']*P['WG']/(8314.46*298.15)*P['evap']['D0']
    Ts, Ys, BM = wetbulb(P['TG'], P['Yinf'], rhoD, P['kG'], P['cpG'])
    Rinf = 1.2407*P['L']
    if P.get('gasMix'):
        Ts = wetbulb_mix(P['TG'], P['Yinf'], P, P['R'], Rinf)[0]
    print(f"{os.path.basename(c)}: wet-bulb theory Ts = {Ts-273.15:.2f} C")
    rows = []
    for tt in times(c)[1:]:
        a = field(c, tt, 'alpha.water', len(V)); T = field(c, tt, 'T', len(V))
        liq = a > 0.5
        TlV = np.sum((a*V*T)[liq])/np.sum((a*V)[liq])
        Rk = (3*8*np.sum(a*V)/(4*np.pi))**(1/3)
        k = np.argmin(abs(t - float(tt)))
        win = (t > float(tt) - 5e-4) & (t <= float(tt))
        m = 8*np.mean(ev[win, 0])
        Yl = Ysat(TlV); B = Yl/(1 - Yl)
        mth = 4*np.pi*rhoD*np.log(1 + B)/(1/Rk - 1/Rinf)
        mwb = 4*np.pi*rhoD*np.log(1 + BM)/(1/Rk - 1/Rinf)
        if P.get('gasMix'):
            Tsm, mm = wetbulb_mix(P['TG'], P['Yinf'], P, Rk, Rinf)
            Ts = Tsm; mwb = mm
        rows.append((float(tt), TlV - 273.15, Rk*1e6, m/mth, m/mwb))
        print(f"  t={float(tt)*1e3:5.1f} ms  T_liquid={TlV-273.15:6.2f} C  R={Rk*1e6:6.3f} um  "
              f"mdot / theory(T_liquid) = {m/mth:.4f}   mdot / theory(wet bulb) = {m/mwb:.4f}")
    json.dump(dict(Ts=Ts, rows=rows), open(os.path.join(c, 'wb.json'), 'w'))
