#!/usr/bin/env python3
"""Plot dd_results.json: drop radius vs time, and fraction of particles in the
surface shell vs drop radius with the continuum shell model. -> dd_compare.png"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
r = json.load(open("dd_results.json"))
cols = {"dem": "#2a6fdb", "cg2": "#e07b39", "mppic2": "#3a9e6f"}
names = {"dem": "Explicit DEM (58 particles)", "cg2": "Coarse-grained DEM (7 parcels)",
         "mppic2": "MP-PIC (7 parcels)"}
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for c, d in r.items():
    m = d["method"]
    R0 = d["R0"]
    ax[0].plot([t*1e3 for t in d["t"]], [R/R0 for R in d["R"]], color=cols.get(m), lw=2, label=names.get(m, m))
    ax[1].plot([R/R0 for R in d["R"]], d["fShell"], color=cols.get(m), lw=2, label=names.get(m, m))
d = next(iter(r.values()))
ax[1].plot([R/d["R0"] for R in d["R"]], d["fShellModel"], color="#555555", lw=2, ls="--", label="Continuum shell model")
ax[1].axvline(d["Rlock"]/d["R0"], color="#999999", lw=1, ls=":")
ax[1].text(d["Rlock"]/d["R0"], 0.05, " shell closes", color="#666666", fontsize=8)
ax[0].set_xlabel("time (ms, accelerated drying)"); ax[0].set_ylabel("drop radius R/R0")
ax[1].set_xlabel("drop radius R/R0"); ax[1].set_ylabel("fraction of particles in the surface shell")
ax[1].invert_xaxis(); ax[1].set_ylim(0, 1.02)
for a in ax:
    a.grid(alpha=0.25); a.spines[["top", "right"]].set_visible(False)
ax[1].legend(frameon=False, fontsize=8)
fig.suptitle("Test 2: 50 µm water drop with 3 µm silica at 10%, drying in 150 °C air")
fig.tight_layout(); fig.savefig("dd_compare.png", dpi=150)
