#!/usr/bin/env python3
"""Nesic-Vodnik drop, second stage: v0.6.5 crust physics against v0.7.x
capillary suction + bulk boiling (demInterFoam, 8 cells/R, F 100).
Usage: compare_nv.py <101|178> <v0.6.5 json (analyse_nv output, first entry)>
                     <out.png> <run_dir>:<label> [<run_dir>:<label> ...]
Each run dir holds mass.json (from the run logs: t_real, m_mg, mDot, mBoil)
and postProcessing/dropProbes/*/T (probe 0 = drop centre); a run dir may
name its pre-restart directory in a file 'previous' (probes before the
restart are read from there)."""
import json, os, sys, glob
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
here = os.path.dirname(os.path.abspath(__file__))
case, refj, outp = sys.argv[1], sys.argv[2], sys.argv[3]
runs = [a.split(":", 1) for a in sys.argv[4:]]
d = json.load(open(os.path.join(here, "..", "nesicVodnik", "nesic_vodnik_data.json")))
em = np.array(d["silica_mass" if case == "101" else "178_mass"])
eT = np.array(d["silica_temp" if case == "101" else "178_temp"])
ref = json.load(open(refj))[0]


def probes(run, F):
    dirs = [run]
    while os.path.exists(os.path.join(dirs[-1], "previous")):
        dirs.append(open(os.path.join(dirs[-1], "previous")).read().strip())
    rows = []
    tStart = np.inf   # a run's own probes replace those of its previous run
    for dd in dirs:
        own = []
        for f in glob.glob(os.path.join(dd, "postProcessing", "dropProbes", "*", "T")):
            a = np.loadtxt(f, comments="#")
            a = a.reshape(-1, a.shape[-1])[:, :2]
            own.append(a[a[:, 0] < tStart])
        if own:
            own = np.concatenate(own)
            if len(own):
                rows.append(own)
                tStart = min(tStart, own[:, 0].min())
    a = np.concatenate(rows)
    a = a[np.argsort(a[:, 0])]
    return a[:, 0]*F, a[:, 1] - 273.15


plt.rcParams.update({"font.size": 9})
fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.8))
for a in ax:
    a.spines[["top", "right"]].set_visible(False)
ax[0].plot(em[:, 0], em[:, 1], "kD", mfc="none", ms=5, label="Nesic & Vodnik (1991)")
ax[1].plot(eT[:, 0], eT[:, 1], "kD", mfc="none", ms=5, label="Nesic & Vodnik (centre)")
ax[0].plot(ref["t_real"], ref["m_mg"], "C7-", lw=1.5, label="v0.6.5 crust physics")
ax[1].plot(ref["T_t"], ref["T_centre"], "C7-", lw=1.5, label="v0.6.5 centre")
ax[2].plot(ref["t_real"], np.array(ref["mDot_real_kgps"])*1e9, "C7-", lw=1, label="v0.6.5")
for i, (run, lab) in enumerate(runs):
    P = json.load(open(os.path.join(run, "params.json")))
    m = json.load(open(os.path.join(run, "mass.json")))
    t = np.array(m["t_real"])
    c = "C%d" % i
    ax[0].plot(t, m["m_mg"], c + "-", lw=2, label=lab)
    tp, Tp = probes(run, P["F"])
    ax[1].plot(tp, Tp, c + "-", lw=2, label=lab + " centre")
    ax[2].plot(t, np.array(m["mDot"])*1e9, c + "-", lw=1, label=lab + " evaporation")
    if np.any(np.array(m["mBoil"]) > 0):
        ax[2].plot(t, np.array(m["mBoil"])*1e9, c + ":", lw=1.5, label=lab + " boiling")
if ref.get("t_crust1pct_real"):
    for a in ax:
        a.axvline(ref["t_crust1pct_real"], color="C3", ls=":", lw=1)
ax[0].axhline(ref["mSolids_mg"], color="0.6", ls=":", lw=1)
ax[0].set_ylabel("drop mass [mg]"); ax[1].set_ylabel("centre temperature [C]")
ax[2].set_ylabel("mass loss rate [ug/s]")
for a, l in zip(ax, "abc"):
    a.set_xlabel("time [s]"); a.legend(fontsize=7, frameon=False); a.set_title("(%s)" % l, loc="left")
ax[2].set_ylim(bottom=0)
fig.tight_layout(); fig.savefig(outp, dpi=200)
print("wrote", outp)
