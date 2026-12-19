#!/usr/bin/env python3
"""Paper-3 figure: Nesic-Vodnik colloidal silica drop at 101 C, demInterFoam
(continuum + crust, 8 cells/R, F 100) vs experiment.
(a) drop mass, (b) centre temperature, (c) mass against time rescaled by the
first-stage evaporation rate ratio (removes the gas-side heat-transfer
deficit of the 8 cells/R grid, see README).
Usage: make_figure.py <analyse_nv json> <out.png>"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
o = json.load(open(sys.argv[1]))[0]
d = json.load(open(os.path.join(here, "nesic_vodnik_data.json")))
em, eT = np.array(d["silica_mass"]), np.array(d["silica_temp"])
t, m = np.array(o["t_real"]), np.array(o["m_mg"])
# first-stage rates: linear fits over t <= 48 s
ke = -np.polyfit(em[em[:, 0] <= 48.5, 0], em[em[:, 0] <= 48.5, 1], 1)[0]
sel = t <= 48.5
ks = -np.polyfit(t[sel], m[sel], 1)[0]
k = ks/ke
tl = o.get("t_crust1pct_real")
plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(1, 3, figsize=(12, 3.8))
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
ax[0].plot(em[:, 0], em[:, 1], "kD", mfc="none", ms=5, label="Nesic & Vodnik (1991)")
ax[0].plot(t, m, "C0-", lw=2, label="demInterFoam, 8 cells/R")
ax[0].axhline(o["mSolids_mg"], color="0.6", ls=":", lw=1); ax[0].text(2, o["mSolids_mg"] + 0.04, "solids only", color="0.4", fontsize=8)
ax[1].plot(eT[:, 0], eT[:, 1], "kD", mfc="none", ms=5, label="Nesic & Vodnik (centre)")
ax[1].plot(o["T_t"], o["T_centre"], "C0-", lw=2, label="demInterFoam centre")
ax[1].plot(o["T_t"], o["T_liquidMean"], "C1--", lw=1.5, label="demInterFoam liquid mean")
ax[2].plot(em[:, 0], em[:, 1], "kD", mfc="none", ms=5, label="experiment")
ax[2].plot(t*k, m - (o["m0_mg"] - em[0, 1]), "C0-", lw=2, label="demInterFoam, t x %.2f, m0 matched" % k)
if tl:
    for a, s in ((ax[0], 1), (ax[1], 1), (ax[2], k)):
        a.axvline(tl*s, color="C3", ls=":", lw=1)
    ax[0].text(tl + 1, 4.3, "crust\nlocks", color="C3", fontsize=8)
ax[0].set_xlabel("time [s]"); ax[0].set_ylabel("drop mass [mg]")
ax[1].set_xlabel("time [s]"); ax[1].set_ylabel("temperature [C]")
ax[2].set_xlabel("time x (first-stage rate ratio) [s]"); ax[2].set_ylabel("drop mass [mg]")
for a, l in zip(ax, "abc"):
    a.legend(fontsize=7, frameon=False); a.set_title("(%s)" % l, loc="left")
fig.tight_layout(); fig.savefig(sys.argv[2], dpi=200)
print("first-stage rate exp %.4f mg/s, sim %.4f mg/s, ratio %.3f; lock %.1f s (rescaled %.1f s)"
      % (ke, ks, k, tl or -1, (tl or 0)*k))
