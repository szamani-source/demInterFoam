#!/usr/bin/env python3
"""Monte Carlo morphology prediction.

  monte_carlo.py spec.json [--calibration data/calibration.json] [--out results/name]
Writes <out>.json (summary), <out>_samples.csv and <out>.png.
"""
import argparse, csv, json, os, sys, time
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, here)
from dryingmodel.montecarlo import sample, summarise, OUTPUTS
from dryingmodel.calibrate import load_calibration
from dryingmodel.morphology import LABELS

ap = argparse.ArgumentParser()
ap.add_argument("spec")
ap.add_argument("--calibration", default=os.path.join(here, "data", "calibration.json"))
ap.add_argument("--out")
ap.add_argument("--n", type=int)
ap.add_argument("--processes", type=int)
a = ap.parse_args()
spec = json.load(open(a.spec))
if a.n:
    spec["n"] = a.n
cal = json.load(open(a.calibration))
out = a.out or os.path.join(here, "results", os.path.splitext(os.path.basename(a.spec))[0])
os.makedirs(os.path.dirname(out), exist_ok=True)
t0 = time.time()
inputs, outs, varied = sample(spec, load_calibration(a.calibration), cal.get("uncertainty"), a.processes)
S = summarise(inputs, outs, varied)
S.update(spec=os.path.relpath(a.spec, here), calibration=os.path.relpath(a.calibration, here),
         calibrated_params=cal["params"], wall_time_s=time.time() - t0)
json.dump(S, open(out + ".json", "w"), indent=1)
with open(out + "_samples.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(varied + list(OUTPUTS) + ["morphology"])
    for p, o in zip(inputs, outs):
        w.writerow([p[k] for k in varied] + [o.get(k, "") for k in OUTPUTS] + [o["morphology"]])
print(json.dumps({k: S[k] for k in ("n", "most_likely", "probability", "probability_ci95")}, indent=1))
print("wall time %.0f s" % S["wall_time_s"])

# figure
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
COL = dict(dense="#257de0", hollow="#f47230", buckled="#00b894", blown="#f2a600")
ok = [i for i, o in enumerate(outs) if o["morphology"] in COL]
lab = np.array([outs[i]["morphology"] for i in ok])
fig, ax = plt.subplots(1, 3, figsize=(13, 3.9))
p = [S["probability"][L] for L in LABELS]
ci = np.array([S["probability_ci95"][L] for L in LABELS])
b = ax[0].bar(LABELS, p, color=[COL[L] for L in LABELS], width=0.6)
ax[0].errorbar(range(len(LABELS)), p, yerr=[np.array(p) - ci[:, 0], ci[:, 1] - np.array(p)],
               fmt="none", ecolor="0.25", lw=1, capsize=3)
for i, v in enumerate(p):
    ax[0].text(i, v + 0.03, "%.0f%%" % (100*v), ha="center", fontsize=9, color="0.15")
ax[0].set_ylim(0, 1.08); ax[0].set_ylabel("probability")
ax[0].set_title("Morphology (n = %d)" % S["n"], fontsize=10)
# the two varied inputs with the strongest rank correlation to the hollow fraction
top = sorted(varied, key=lambda k: -abs(S["rank_correlation"][k]["hollow_fraction"]))[:2]
x = np.array([inputs[i][top[0]] for i in ok])
y = np.array([inputs[i][top[1]] for i in ok])
for L in LABELS:
    m = lab == L
    if m.any():
        ax[1].scatter(x[m], y[m], s=9, color=COL[L], label=L, alpha=0.75, edgecolors="none")
UNIT = dict(R0=1e6, dp=1e6, T_gas=1.0)
NAME = dict(R0="initial drop radius (um)", dp="particle diameter (um)", T_gas="gas temperature (K)",
            phi0="initial solids fraction", phi_c="lock fraction phi_c", Pe_mix="Pe_mix",
            phi_shell="shell packing", chi_buckle="buckling-onset h/R", RH="relative humidity", U="slip velocity (m/s)")
for c in ax[1].collections:
    off = c.get_offsets()
    off[:, 0] *= UNIT.get(top[0], 1.0); off[:, 1] *= UNIT.get(top[1], 1.0)
    c.set_offsets(off)
ax[1].relim(); ax[1].autoscale_view()
ax[1].set_xlabel(NAME.get(top[0], top[0])); ax[1].set_ylabel(NAME.get(top[1], top[1])); ax[1].legend(frameon=False, fontsize=8, markerscale=2)
ax[1].set_title("Samples by outcome: two most influential inputs", fontsize=10)
hb = np.array([outs[i]["rLockOverR0"] for i in ok])
for L in LABELS:
    m = lab == L
    if m.any():
        ax[2].hist(hb[m], bins=np.linspace(0.3, 1.0, 36), color=COL[L], alpha=0.8, label=L, histtype="stepfilled")
ax[2].set_xlabel("grain outer radius / initial drop radius"); ax[2].set_ylabel("samples")
ax[2].set_title("Final grain size", fontsize=10); ax[2].legend(frameon=False, fontsize=8)
for A in ax:
    A.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(out + ".png", dpi=150)
