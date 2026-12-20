#!/usr/bin/env python3
"""Drop (wet-bulb) temperature of the Nesic-Vodnik drop, first drying stage:
quasi-steady surface balance with the gas-side Nu and Sh MEASURED in the
demInterFoam runs (gas_side.py), used to split the gap to the measured
temperature into its causes:
    h A (Tg - Ts) + eps sigma A (Tw^4 - Ts^4) + Q_extra = mdot L(Ts)
    mdot = Sh rhoG D pi d ln(1 + B),  B = (Ys - Yinf)/(1 - Ys)
Usage: temperature_gap.py [--json out.json]"""
import json, math, sys

def psat(T):  # IAPWS-IF97 saturation pressure [Pa]
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
         -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
         -0.23855557567849, 0.65017534844798e3]
    th = T + n[8]/(T - n[9]); A = th*th + n[0]*th + n[1]; B = n[2]*th*th + n[3]*th + n[4]
    C = n[5]*th*th + n[6]*th + n[7]
    return (2*C/(-B + math.sqrt(B*B - 4*A*C)))**4*1e6

def Ysat(T, p=101325.0):
    x = min(psat(T)/p, 0.999); return x*18.015/(x*18.015 + (1 - x)*28.96)

def L(T): return 2.501e6 - 2.37e3*(T - 273.15)

def Ts(c, Nu, Sh, eps=0.0, Q=0.0, Yinf=None):
    Yi = c["Yinf"] if Yinf is None else Yinf
    d = 2*c["R"]; A = math.pi*d*d; h = Nu*c["kG"]/d
    def f(T):
        Ys = Ysat(T); B = (Ys - Yi)/(1 - Ys)
        md = Sh*c["rhoG"]*c["D"]*math.pi*d*math.log(1 + B)
        return h*A*(c["TG"] - T) + eps*5.670374e-8*A*(c["TG"]**4 - T**4) + Q - md*L(T)
    a, b = 273.2, 372.0
    for _ in range(100):
        m = 0.5*(a + b)
        if f(a)*f(m) <= 0: b = m
        else: a = m
    return 0.5*(a + b) - 273.15

cases = {
 "101": dict(R=0.98e-3, TG=374.15, kG=0.028023, rhoG=1.0726, D=3.0897e-5, Yinf=0.002492,
             NuRM=9.252, ShRM=8.842, run=28.9, meas=(32.0, 35.0)),
 "178": dict(R=0.96e-3, TG=451.15, kG=0.030437, rhoG=0.96855, D=3.6935e-5, Yinf=0.0,
             NuRM=None, ShRM=None, run=37.2, meas=(44.0, 49.0)),
}
# Ranz-Marshall at 178 C (Re 217.7, Pr 0.71, Sc from D)
c = cases["178"]; Re = 217.66; Pr = 1007*2.1359e-5/c["kG"]; Sc = 2.1359e-5/(c["rhoG"]*c["D"])
c["NuRM"] = 2 + 0.6*Re**0.5*Pr**(1/3); c["ShRM"] = 2 + 0.6*Re**0.5*Sc**(1/3)

# gas-side grid study at 101 C (gas_side.json): ratio to Ranz-Marshall
grid = {6: (7.44, 8.25), 8: (7.53, 8.21), 12: (7.70, 7.94), 16: (8.05, 8.25)}
out = {}
for k, c in cases.items():
    rN8, rS8 = 7.53/9.252, 8.21/8.842
    rN16, rS16 = 8.05/9.252, 8.25/8.842
    N8, S8 = rN8*c["NuRM"], rS8*c["ShRM"]
    N16, S16 = rN16*c["NuRM"], rS16*c["ShRM"]
    NuC, ShC = 1.0*c["NuRM"], 1.0*c["ShRM"]   # converged: Nu still rising at cpr 16, Sh converged at ~0.93 RM
    ShC = rS16*c["ShRM"]
    Ylab = 0.0025  # same absolute humidity as the 101 C test (lab air)
    rows = [
        ("run's own Nu, Sh (cpr 8)", Ts(c, N8, S8)),
        ("Nu, Sh at cpr 16", Ts(c, N16, S16)),
        ("Nu at Ranz-Marshall (converged), Sh cpr 16", Ts(c, NuC, ShC)),
        ("+ radiation, eps 0.95", Ts(c, NuC, ShC, 0.95)),
    ]
    if k == "178":
        rows.append(("+ lab-air humidity Y 0.0025 (not stated)", Ts(c, NuC, ShC, 0.95, Yinf=Ylab)))
    base = rows[-1][1]
    for Q in (5e-3, 10e-3, 20e-3, 40e-3):
        rows.append(("+ sensor conduction %.0f mW" % (Q*1e3),
                     Ts(c, NuC, ShC, 0.95, Q, Yinf=(Ylab if k == "178" else None))))
    out[k] = dict(run=c["run"], measured=c["meas"], rows=rows)
    print("== %s C  (run %.1f C, measured %.0f-%.0f C)" % (k, c["run"], *c["meas"]))
    for r in rows: print("  %-48s %6.2f C" % r)

# thermocouple / filament conduction (fin into the drop): Q = sqrt(h P k A) (Tg - Td)
def fin(d, k, U, c, Td):
    nu = 2.3e-5 if c is cases["101"] else 3.2e-5
    Re = U*d/nu; Nu = 0.911*Re**0.385*0.89 if Re < 4 else 0.683*Re**0.466*0.89
    h = Nu*c["kG"]/d
    return math.sqrt(h*math.pi*d*k*math.pi*d*d/4)*(c["TG"] - 273.15 - Td)
fins = []
for name, d, k in [("glass filament 0.2 mm", 0.2e-3, 1.1), ("glass filament 0.5 mm", 0.5e-3, 1.1),
                   ("constantan wire 50 um", 50e-6, 22.0), ("chromel/alumel wire 50 um", 50e-6, 25.0),
                   ("copper wire 50 um", 50e-6, 400.0), ("copper wire 100 um", 100e-6, 400.0)]:
    q1 = fin(d, k, 1.73, cases["101"], 31.0); q2 = fin(d, k, 2.5, cases["178"], 42.0)
    fins.append((name, q1*1e3, q2*1e3))
print("== conduction into the drop along one sensor element [mW] (101 C, 178 C)")
for f in fins: print("  %-28s %6.1f %6.1f" % f)
out["fins_mW"] = fins
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)

# Signature test: the measured first-stage temperature RISES (101 C: 29.8 ->
# 35.6 C over 0-42 s) while a free drop stays at its wet bulb. A fixed sensor
# heat input Q makes Ts climb as the drop shrinks (Q/A grows as 1/R^2).
data = json.load(open(__file__.replace("temperature_gap.py", "nesic_vodnik_data.json")))
print("== 101 C first stage: Ts vs drop size (R from the measured mass, rho change neglected)")
c = dict(cases["101"]); m0 = 4.578
NuC0, ShC0 = c["NuRM"], (8.25/8.842)*c["ShRM"]
sig = []
for t, m in data["silica_mass"]:
    if t > 50: break
    R = c["R"]*(m/m0)**(1/3); cc = dict(c, R=R)
    Re = 183.29*R/c["R"]
    Nu = 2 + (NuC0 - 2)*(Re/183.29)**0.5; Sh = 2 + (ShC0 - 2)*(Re/183.29)**0.5
    row = [t, R*1e3, Ts(cc, Nu, Sh, 0.95)] + [Ts(cc, Nu, Sh, 0.95, Q) for Q in (10e-3, 20e-3, 30e-3)]
    sig.append(row)
    print("  t %5.1f s R %.3f mm  Ts: no sensor %.2f, 10 mW %.2f, 20 mW %.2f, 30 mW %.2f" % tuple(row))
print("  measured:", [(round(a), round(b, 1)) for a, b in data["silica_temp"] if a < 50])
out["signature_101"] = sig
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)

# What surface temperature does the MEASURED mass-loss rate imply?
# mdot = Sh rhoG D pi d ln(1 + B) -> B -> Ys -> Ts, for Sh = Ranz-Marshall
# and for the run value at 16 cells/R (0.93 RM)
imp = []
for key, mkey, ReR in (("101", "silica_mass", 183.29), ("178", "178_mass", 217.66)):
    cc0 = cases[key]; pts = data[mkey]; m0k = pts[0][1]
    print("== %s C: surface temperature implied by the measured drying rate" % key)
    j = max(i for i, p_ in enumerate(pts) if p_[0] <= (50 if key == "101" else 22))
    for (t1, m1), (t2, m2) in [(pts[0], pts[j]), (pts[1], pts[j])]:
        md = (m1 - m2)/(t2 - t1)*1e-6   # kg/s
        R = cc0["R"]*(0.5*(m1 + m2)/m0k)**(1/3); d = 2*R
        Re = ReR*R/cc0["R"]
        for lab, fr in (("Ranz-Marshall Sh", 1.0), ("run Sh (0.93 RM)", 8.25/8.842)):
            Sh = fr*(2 + (cc0["ShRM"] - 2)*(Re/ReR)**0.5)
            B = math.exp(md/(Sh*cc0["rhoG"]*cc0["D"]*math.pi*d)) - 1
            Ys = (B + cc0["Yinf"])/(1 + B)
            a, b = 273.2, 372.0
            for _ in range(100):
                mm = 0.5*(a + b)
                if Ysat(mm) > Ys: b = mm
                else: a = mm
            imp.append((key, t1, t2, md*1e6, lab, mm - 273.15))
            print("  %4.0f-%4.0f s: rate %.4f mg/s, %-18s -> Ts %.1f C" % imp[-1][1:])
out["implied_Ts"] = imp
if "--json" in sys.argv:
    json.dump(out, open(sys.argv[sys.argv.index("--json") + 1], "w"), indent=1)
