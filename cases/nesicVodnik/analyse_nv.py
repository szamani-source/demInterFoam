#!/usr/bin/env python3
"""Nesic-Vodnik drop: drop mass and temperature against real time
(t_real = F t_sim) vs the experimental points (nesic_vodnik_data.json).

Usage: analyse_nv.py <case> [<case> ...] [--png out.png] [--json out.json]
Each case must be reconstructed (or the analysis reads processor0..N via
reconstructPar first) and have post/C, post/V from the Allrun.
Mass: m(t) = m0 - F * 4 * integral(mDot dt) (quarter domain; mDot is the
real gas-side evaporation rate, the scaled liquid only shrinks F times
faster), m0 = slurry mass of the R0 drop. Temperature: cell at the drop
centre (thermocouple) and the liquid-mean temperature."""
import json, os, re, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "evap"))
from foamio import read_field
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

args = sys.argv[1:]
png = args[args.index("--png") + 1] if "--png" in args else None
js = args[args.index("--json") + 1] if "--json" in args else None
cases = [a for i, a in enumerate(args) if not a.startswith("--") and (i == 0 or not args[i-1].startswith("--"))]
data = json.load(open(os.path.join(here, "nesic_vodnik_data.json")))


def analyse(c):
    P = json.load(open(os.path.join(c, "params.json")))
    F, R0 = P["F"], P["R"]
    rhoSl = 1/(P["wSolids"]/P["rhoS"] + (1 - P["wSolids"])/P["rhoWreal"])
    m0 = rhoSl*4/3*np.pi*R0**3
    mS = P["wSolids"]*m0
    log = open(os.path.join(c, "log.demInterFoam")).read()
    blocks = log.split("\nTime = ")[1:]
    t, md, lock = [], [], []
    for b in blocks:
        tt = float(b.split("\n", 1)[0])
        m = re.search(r"Evaporation: mDot = (\S+) kg/s", b)
        if m:
            # bulk boiling (v0.7.0 option): the boiled mass of the step
            # leaves the drop too
            mb = re.search(r"Boiling: mDot = (\S+) kg/s", b)
            t.append(tt); md.append(float(m.group(1)) + (float(mb.group(1)) if mb else 0.0))
        k = re.search(r"suspension: crust solids (\S+), (\d+) cells locked", b)
        if k:
            lock.append((tt, float(k.group(1))))
    t = np.array(t); md = np.array(md)
    dt = np.diff(np.concatenate([[0.0], t]))
    evap = F*4*np.cumsum(md*dt)          # real water mass lost [kg]
    m = m0 - evap
    out = dict(case=c, F=F, m0_mg=m0*1e6, mSolids_mg=mS*1e6, t_real=list(t*F), m_mg=list(m*1e6),
               mDot_real_kgps=list(4*md))
    lk = np.array(lock) if lock else np.zeros((0, 2))
    if len(lk):
        sv = lk[:, 1]
        tot = 4*sv  # quarter
        sol = P["phi0"]*4/3*np.pi*R0**3
        i = np.argmax(tot > 0.01*sol) if np.any(tot > 0.01*sol) else None
        out["t_crust1pct_real"] = float(lk[i, 0]*F) if i is not None else None
        out["crust_frac_t"] = list(lk[::max(1, len(lk)//200), 0]*F)
        out["crust_frac"] = list(tot[::max(1, len(lk)//200)]/sol)
    # fields
    C = read_field(os.path.join(c, "post", "C")); V = read_field(os.path.join(c, "post", "V"))
    ic = np.argmin(np.linalg.norm(C, axis=1))
    near = np.linalg.norm(C, axis=1) < 0.25*R0
    Tt, Tc, Tm, Tn = [], [], [], []
    for d in sorted([d for d in os.listdir(c) if re.match(r"^[0-9.e-]+$", d) and float(d) > 0], key=float):
        f = os.path.join(c, d, "T")
        if not os.path.exists(f):
            continue
        T = read_field(f); a = read_field(os.path.join(c, d, "alpha.water"))
        Tt.append(float(d)*F); Tc.append(T[ic] - 273.15)
        Tn.append(float((T[near]*V[near]).sum()/V[near].sum()) - 273.15)
        w = a*V
        Tm.append(float((T*w).sum()/w.sum()) - 273.15 if w.sum() > 0 else np.nan)
    out.update(T_t=Tt, T_centre=Tc, T_core=Tn, T_liquidMean=Tm)
    return out, P


res = []
for c in cases:
    o, P = analyse(c)
    res.append(o)
    print("%s: m0 %.3f mg, solids %.3f mg, end t %.1f s m %.3f mg" %
          (c, o["m0_mg"], o["mSolids_mg"], o["t_real"][-1], o["m_mg"][-1]))
if js:
    json.dump(res, open(js, "w"))
if png:
    key = "silica" if res and json.load(open(os.path.join(res[0]["case"], "params.json")))["case"] == "101" else "178"
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    em = np.array(data[key + "_mass"]); eT = np.array(data[key + "_temp"])
    ax[0].plot(em[:, 0], em[:, 1], "kD", mfc="none", label="Nesic & Vodnik (exp.)")
    ax[1].plot(eT[:, 0], eT[:, 1], "kD", mfc="none", label="Nesic & Vodnik (exp.)")
    for o in res:
        lab = os.path.basename(os.path.normpath(o["case"]))
        ax[0].plot(o["t_real"], o["m_mg"], "-", label="demInterFoam " + lab)
        ax[0].axhline(o["mSolids_mg"], color="0.6", ls=":", lw=1)
        ax[1].plot(o["T_t"], o["T_centre"], "-", label="centre " + lab)
        ax[1].plot(o["T_t"], o["T_liquidMean"], "--", label="liquid mean " + lab)
        if o.get("t_crust1pct_real"):
            for a_ in ax:
                a_.axvline(o["t_crust1pct_real"], color="C3", ls=":", lw=1)
    ax[0].set_xlabel("time [s]"); ax[0].set_ylabel("drop mass [mg]"); ax[0].legend(fontsize=8)
    ax[1].set_xlabel("time [s]"); ax[1].set_ylabel("temperature [C]"); ax[1].legend(fontsize=8)
    fig.tight_layout(); fig.savefig(png, dpi=150)
    print("wrote", png)
