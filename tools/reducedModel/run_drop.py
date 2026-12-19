#!/usr/bin/env python3
"""Run the reduced model for one drop.

  run_drop.py [key=value ...] [--calibration data/calibration.json | --no-calibration]
              [--profiles profiles.png]
Example: run_drop.py R0=25e-6 phi0=0.1 dp=3e-6 T_gas=423.15 F=50 brownian=0
"""
import argparse, json, os, sys
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from dryingmodel import run
from dryingmodel.calibrate import load_calibration

ap = argparse.ArgumentParser()
ap.add_argument("kv", nargs="*")
ap.add_argument("--calibration", default=os.path.join(here, "data", "calibration.json"))
ap.add_argument("--no-calibration", action="store_true")
ap.add_argument("--profiles", help="write a plot of phi(r) during stage 1")
a = ap.parse_args()
P = {} if a.no_calibration else load_calibration(a.calibration)
for kv in a.kv:
    k, v = kv.split("=", 1)
    P[k] = (v.lower() in ("1", "true", "yes")) if k == "brownian" else float(v)
rec = [] if a.profiles else None
o = run(P, record=rec)
print(json.dumps({k: v for k, v in o.items()}, indent=1, default=float))
if a.profiles:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from dryingmodel.shell import Grid
    from dryingmodel.model import merged
    M = merged(P)
    g = Grid(M["N"], M["power"])
    fig, ax = plt.subplots(figsize=(6, 4))
    sel = rec[::max(1, len(rec)//6)] + rec[-1:]
    for i, (t, R, phi) in enumerate(sel):
        c = plt.cm.Blues(0.35 + 0.65*i/max(len(sel) - 1, 1))
        ax.plot(g.xc*R/M["R0"], phi, color=c, lw=2, label="t = %.3g ms, R/R0 = %.2f" % (t*1e3, R/M["R0"]))
    ax.axhline(M["phi_c"], color="0.5", lw=1, ls="--")
    ax.text(0.02, M["phi_c"] + 0.01, "lock fraction phi_c", color="0.3", fontsize=8)
    ax.set_xlabel("r / R0"); ax.set_ylabel("solids volume fraction")
    ax.legend(fontsize=7, frameon=False); ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(a.profiles, dpi=150)
