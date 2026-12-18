#!/usr/bin/env python3
"""Plot shell_packing.py results: crust-measure packing of each run next to a
random packing (reference file tag, default rcp_0.62) carved to the same
shell, and the mid-shell (peak) packing.

Usage: plot_shell_packing.py <shell_packing.json> <out.png> [refTag]"""
import json, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

res = json.load(open(sys.argv[1]))
tag = "ref_" + (sys.argv[3] if len(sys.argv) > 3 else "rcp_0.62")
labs = [r["label"] for r in res][::-1]
sim = [r["crustPacking"] for r in res][::-1]
ref = [r[tag]["crustPacking"] for r in res][::-1]
peak = [r["peakPacking"] for r in res][::-1]
thick = [r["thicknessOverD"] for r in res][::-1]

BLUE, ORANGE, INK, INK2 = "#257de0", "#f47230", "#191919", "#666666"
plt.rcParams.update({"font.size": 10, "axes.edgecolor": "#cccccc", "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK})
fig, ax = plt.subplots(1, 2, figsize=(11, 0.55*len(res) + 1.8), sharey=True,
                       gridspec_kw=dict(width_ratios=[1.4, 1]))
y = range(len(res)); h = 0.36
a = ax[0]
a.barh([i + h/2 + 0.02 for i in y], sim, h, color=BLUE, label="simulation")
a.barh([i - h/2 - 0.02 for i in y], ref, h, color=ORANGE, label="random packing (0.62) cut to the same shell")
for i, (s, t) in enumerate(zip(sim, thick)):
    a.text(s + 0.01, i + h/2 + 0.02, "%.2f  (%.1f d thick)" % (s, t), va="center", fontsize=8.5, color=INK,
           bbox=dict(facecolor="white", edgecolor="none", pad=1))
a.axvline(0.58, color=INK2, lw=0.8, ls="--", zorder=0)
a.text(0.585, len(res) - 0.45, "literature 0.58", fontsize=8.5, color=INK2)
a.set_yticks(list(y)); a.set_yticklabels(labs)
a.set_xlim(0, 0.8); a.set_xlabel("packing, crust measure (solids / shell volume)")
a.legend(loc="upper left", bbox_to_anchor=(0, -0.13), ncol=2, fontsize=8.5, frameon=False)
a.set_title("Crust measure depends on shell thickness", fontsize=11, loc="left", color=INK)
b = ax[1]
b.barh(list(y), peak, 0.5, color=BLUE)
for i, p in enumerate(peak):
    b.text(p + 0.01, i, "%.2f" % p, va="center", fontsize=8.5, color=INK)
b.axvspan(0.58, 0.64, color="#eeeeee", zorder=0)
b.text(0.585, len(res) - 0.45, "random loose to close", fontsize=8.5, color=INK2)
b.set_xlim(0, 1.0); b.set_xlabel("mid-shell packing (peak of radial profile)")
b.set_title("Inside the shell", fontsize=11, loc="left", color=INK)
for s in (a, b):
    s.spines[["top", "right"]].set_visible(False)
    s.grid(axis="x", color="#eeeeee"); s.set_axisbelow(True)
fig.tight_layout()
fig.savefig(sys.argv[2], dpi=150)
