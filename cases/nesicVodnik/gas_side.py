#!/usr/bin/env python3
"""Gas-side Sherwood and Nusselt numbers of the held Nesic-Vodnik drop from a
short run (grid check). Sh from the evaporation rate and the surface vapour
fraction at the liquid-mean temperature; Nu from the energy balance
Q = mDot L + m_l cp dT/dt (liquid mean T from the last two written times).
Compared with Ranz-Marshall at the current diameter.
Usage: gas_side.py <case> [<case> ...]"""
import json, math, os, re, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "evap"))
from foamio import read_field
sys.path.insert(0, here)


def psat(T):
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
         -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
         -0.23855557567849, 0.65017534844798e3]
    th = T + n[8]/(T - n[9]); A = th*th + n[0]*th + n[1]; B = n[2]*th*th + n[3]*th + n[4]
    C = n[5]*th*th + n[6]*th + n[7]
    return (2*C/(-B + math.sqrt(B*B - 4*A*C)))**4*1e6


rows = []
for c in sys.argv[1:]:
    P = json.load(open(os.path.join(c, "params.json")))
    log = open(os.path.join(c, "log.demInterFoam")).read()
    md = [(float(a), float(b), float(v)) for a, b, v in re.findall(
        r"\nTime = (\S+).*?Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)", log, re.S)]
    md = np.array(md)
    C = read_field(os.path.join(c, "post", "C")); V = read_field(os.path.join(c, "post", "V"))
    ts = sorted([d for d in os.listdir(c) if re.match(r"^[0-9.e-]+$", d) and float(d) > 0], key=float)
    def Tm(d):
        T = read_field(os.path.join(c, d, "T")); a = read_field(os.path.join(c, d, "alpha.water"))
        return float((T*a*V).sum()/(a*V).sum())
    t1, t2 = ts[-3], ts[-1]
    T1, T2 = Tm(t1), Tm(t2)
    dTdt = (T2 - T1)/(float(t2) - float(t1))          # simulated time
    sel = md[:, 0] > float(t1)
    mdot = 4*md[sel, 1].mean(); Vl = 4*md[sel, 2].mean()
    R = (3*Vl/(4*math.pi))**(1/3); d = 2*R
    Ts = 0.5*(T1 + T2)
    rhoG, muG, kG, Dv, cpG = P["rhoG"], P["muG"], P["kG"], P["evap"]["D0"], P["cpG"]
    Ys = 18.015*psat(Ts)/(18.015*psat(Ts) + 28.96*(101325 - psat(Ts)))
    B = (Ys - P["Yinf"])/(1 - Ys)
    Sh = mdot/(math.pi*d*rhoG*Dv*math.log1p(B))
    Lh = 2.257e6*((647.1 - Ts)/(647.1 - 373.15))**0.38
    mL = P["rhoL"]*Vl                                 # scaled liquid mass
    Q = mdot*Lh + mL*P["cpL"]*dTdt                    # into the drop [W] (sim time)
    Nu = Q/(math.pi*d*kG*(P["TG"] - Ts))
    Re = rhoG*P["Uinf"]*d/muG; Sc = muG/(rhoG*Dv); Pr = muG*cpG/kG
    ShRM = 2 + 0.6*Re**0.5*Sc**(1/3); NuRM = 2 + 0.6*Re**0.5*Pr**(1/3)
    rows.append(dict(case=c, cpr=P["cpr"], t_real=float(t2)*P["F"], Ts_C=Ts - 273.15, Sh=Sh, Nu=Nu,
                     ShRM=ShRM, NuRM=NuRM, Re=Re, mdot=mdot))
    print("%-22s cpr %2d t %.2f s Ts %.2f C  Sh %.2f (RM %.2f, %+.0f%%)  Nu %.2f (RM %.2f, %+.0f%%)  Re %.0f"
          % (os.path.basename(c), P["cpr"], float(t2)*P["F"], Ts - 273.15, Sh, ShRM, 100*(Sh/ShRM - 1),
             Nu, NuRM, 100*(Nu/NuRM - 1), Re))
json.dump(rows, open("gas_side.json", "w"), indent=1)
