#!/usr/bin/env python3
"""Figures for the four-method comparison (Part 1, sec. hindered settling
and bed formation).
 1a: u/u0 against phi for explicit DEM, CG-DEM (l = 2, 4), MP-PIC
     (Harris-Crighton and Srivastava-Sundaresan stress) and the continuum
     model, with the Richardson-Zaki band (n 4.48-5.6, Brzinski & Durian 2018).
 1b: top-interface height against time for each method.
Usage: plot_methods.py <runs/hs dir> <out prefix>
Explicit-DEM 1a values are the v0.3.0 runs (u/u0 0.97/0.61/0.35/0.19).
Cases with several seeds (suffix _s<seed>) are averaged; the error bar is half
the range over the seeds."""
import json, os, subprocess, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R, pre = sys.argv[1], sys.argv[2]
here = os.path.dirname(os.path.abspath(__file__))
os.chdir(R)
phis = (0.01, 0.1, 0.2, 0.3)
def have(c): return os.path.exists(os.path.join(c, "postProcessing/resolvedCoupling/particles.dat"))
def done(c):
    try: return "\nEnd" in open(os.path.join(c, "log.demInterFoam")).read()
    except OSError: return False
part = [c for c in sorted(os.listdir(".")) if c.startswith("a_") and not c.startswith("a_cont") and done(c)]
subprocess.run([sys.executable, os.path.join(here, "analyse.py")] + part, check=True, stdout=subprocess.DEVNULL)
hs = json.load(open("hs_results.json"))
subprocess.run([sys.executable, os.path.join(here, "analyse_cont.py"), "bed_cont"], check=True, stdout=subprocess.DEVNULL)
cr = json.load(open("cont_results.json"))

def pts(prefix):
    # cases <prefix><phi>[_s<seed>]: mean over seeds, spread (max - min)/2 as error bar
    g = {}
    for k, v in hs.items():
        if k.startswith(prefix) and k[len(prefix):][:1].isdigit():
            g.setdefault(k[len(prefix):].split("_")[0], []).append((v["phi"], v["u_over_u0"]))
    out = []
    for vals in g.values():
        u = [x[1] for x in vals]
        out.append((np.mean([x[0] for x in vals]), np.mean(u), (max(u) - min(u))/2 if len(u) > 1 else 0.0, len(u)))
    return out
# kernel width: 3 parcel diameters (solver default) unless marked k6
series = [
    ("Explicit DEM", "k", "o", True, [(0.01, 0.97, 0, 1), (0.1, 0.61, 0, 1), (0.2, 0.35, 0, 1), (0.3, 0.19, 0, 1)]),
    ("CG-DEM l=2", "#1f77b4", "s", True, pts("a_cg2_")),
    ("CG-DEM l=2, kernel 6 d", "#1f77b4", "s", False, pts("a_cg2k6_")),
    ("CG-DEM l=4", "#17becf", "D", False, pts("a_cg4_")),
    ("MP-PIC, Harris-Crighton", "#d62728", "^", True, pts("a_mppic2_")),
    ("MP-PIC, Srivastava-Sundaresan", "#ff7f0e", "v", True, pts("a_mppic2ss_")),
    ("MP-PIC, Srivastava-Sundaresan, kernel 6 d", "#ff7f0e", "v", False, pts("a_mppic2ssk6_")),
    # the continuum settling flux is the Richardson-Zaki input (n 4.48); the
    # 1b run checks it (top speed 0.366 u0 against 0.368)
    ("Continuum (RZ n 4.48 is its input)", "#2ca02c", "P", True, [(p, (1 - p)**4.48, 0, 1) for p in phis]),
]
fig, ax = plt.subplots(figsize=(6.2, 4.4))
pp = np.linspace(0, 0.35, 100)
ax.fill_between(pp, (1 - pp)**5.6, (1 - pp)**4.48, color="0.85", label="Experiment band, n 4.48-5.6")
ax.plot(pp, (1 - pp)**4.48, color="0.5", lw=0.8)
off = dict(zip([s[0] for s in series], np.linspace(-0.007, 0.007, len(series))))
for lab, col, mk, filled, pp_ in series:
    if not pp_: continue
    pp_ = sorted(pp_)
    ax.errorbar([q[0] + off[lab] for q in pp_], [q[1] for q in pp_], yerr=[q[2] for q in pp_], fmt=mk, color=col,
                mfc=col if filled else "none", ms=5.5, capsize=2, lw=0.8, label=lab)
ax.set_xlabel(r"solids fraction $\phi$"); ax.set_ylabel(r"$u/u_0$")
ax.set_xlim(-0.005, 0.33); ax.set_ylim(0, 1.25); ax.legend(fontsize=7, frameon=False)
ax.set_title(r"Hindered settling, 3 $\mu$m silica in water", fontsize=9)
fig.tight_layout(); fig.savefig(pre + "hindered_settling.png", dpi=200)

# 1b
beds = [("bed_dem", "Explicit DEM", "k"), ("bed_cg2", "CG-DEM l=2", "#1f77b4"),
        ("bed_mppic2", "MP-PIC, Harris-Crighton", "#d62728"), ("bed_mppic2ss", "MP-PIC, Srivastava-Sundaresan", "#ff7f0e")]
bp = [b for b in beds if have(b[0])]
subprocess.run([sys.executable, os.path.join(here, "analyse_bed.py")] + [b[0] for b in bp], check=True, stdout=subprocess.DEVNULL)
br = json.load(open("bed_results.json"))
fig, ax = plt.subplots(figsize=(5.6, 4.2))
for c, lab, col in bp:
    r = br[c]
    ax.plot(1e3*np.array(r["t"]), 1e6*np.array(r["hTop"]), color=col,
            label="%s: bed %.2f, %.0f ms" % (lab, r["phiBed"], 1e3*r["tSettle"]))
r = cr["bed_cont"]
ax.plot(1e3*np.array(r["t"]), 1e6*np.array(r["hTop"]), color="#2ca02c", ls="--",
        label="Continuum: bed %.2f, %.0f ms" % (r["phiBed"], 1e3*r["tSettle"]))
ax.axhline(54, color="0.6", lw=0.6)
ax.set_xlabel("t [ms]"); ax.set_ylabel(r"top of the suspension [$\mu$m]")
ax.legend(fontsize=7, frameon=False); ax.set_title(r"Bed formation, $\phi_0$ 0.2, 1000 g", fontsize=9)
fig.tight_layout(); fig.savefig(pre + "bed_formation.png", dpi=200)
print(json.dumps({"1a": {s[0]: [[round(float(x), 4) for x in q] for q in sorted(s[4])] for s in series},
                  "1b": {c: dict(phiBed=br[c]["phiBed"], tSettle=br[c]["tSettle"], vTop=br[c]["vTop_over_u0"]) for c, _, _ in bp}
                  | {"bed_cont": dict(phiBed=cr["bed_cont"]["phiBed"], tSettle=cr["bed_cont"]["tSettle"])}}, indent=1))
