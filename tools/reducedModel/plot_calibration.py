#!/usr/bin/env python3
"""Figure: reduced model (calibrated) vs 3D demInterFoam test 2, plus the
Peclet sweep between the two analytic limits.  Writes results/calibration_fit.png."""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from dryingmodel import run
from dryingmodel.calibrate import load_calibration
from dryingmodel.shell import sweep_limit_lock

cal = load_calibration(os.path.join(here, "data", "calibration.json"))
T = json.load(open(os.path.join(here, "data", "targets_test2_3d.json")))
inp = dict(T["runs"][0]["inputs"]); inp.pop("phi0")
B, O, A = "#257de0", "#f47230", "0.35"
phis = np.linspace(0.04, 0.3, 14)
M = [run(dict(cal, **inp, phi0=p)) for p in phis]
fig, ax = plt.subplots(1, 2, figsize=(10.5, 4))
ax[0].plot(phis, [m["rLockOverR0"] for m in M], color=B, lw=2, label="1D model: outer radius")
ax[0].plot(phis, [m["rInOverR0"] for m in M], color=O, lw=2, label="1D model: inner radius")
x = [r["inputs"]["phi0"] for r in T["runs"]]
ax[0].plot(x, [r["targets"]["rLockOverR0"] for r in T["runs"]], "o", color=B, ms=8, mec="white", mew=2, label="3D CFD-DEM: outer")
ax[0].plot(x, [r["targets"]["rInOverR0"] for r in T["runs"]], "s", color=O, ms=8, mec="white", mew=2, label="3D CFD-DEM: inner")
ax[0].plot(phis, (phis/cal["phi_c"])**(1/3), color=A, lw=1, ls=":", label="uniform shrinkage to phi_c")
ax[0].set_xlabel("initial solids fraction phi0"); ax[0].set_ylabel("radius / initial drop radius")
ax[0].set_title("Shell radii after drying (fit: Pe_mix %.0f, phi_c %.3f)" % (cal["Pe_mix"], cal["phi_c"]), fontsize=10)
ax[0].legend(frameon=False, fontsize=8); ax[0].set_ylim(0, 1)
pes = np.logspace(-2, 5, 22)
base = dict(cal, **inp, phi0=0.1)
r = [run(dict(base, Pe_mix=p))["rLockOverR0"] for p in pes]
h = [run(dict(base, Pe_mix=p))["hOverR_lock"] for p in pes]
ax[1].semilogx(pes, r, color=B, lw=2, label="lock radius / R0")
ax[1].semilogx(pes, h, color=O, lw=2, label="skin thickness at lock / R_lock")
ax[1].axhline((0.1/cal["phi_c"])**(1/3), color=A, lw=1, ls=":")
ax[1].text(0.012, (0.1/cal["phi_c"])**(1/3) - 0.05, "low-Pe limit", fontsize=8, color=A)
sw = sweep_limit_lock(inp["R0"], 0.1, cal["phi_c"], cal.get("phi_max", 0.64), inp["dp"])/inp["R0"]
ax[1].axhline(sw, color=A, lw=1, ls="--")
ax[1].text(0.012, sw + 0.015, "sweep limit (Pe -> inf)", fontsize=8, color=A)
ax[1].axvline(cal["Pe_mix"], color="0.6", lw=1)
ax[1].text(cal["Pe_mix"]*1.15, 0.05, "calibrated", fontsize=8, color="0.4")
ax[1].set_xlabel("effective Peclet number kappa/(8 D)"); ax[1].set_ylim(0, 1)
ax[1].set_title("phi0 = 0.1: lock between the two limits", fontsize=10); ax[1].legend(frameon=False, fontsize=8, loc="center right")
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout()
os.makedirs(os.path.join(here, "results"), exist_ok=True)
fig.savefig(os.path.join(here, "results", "calibration_fit.png"), dpi=150)
