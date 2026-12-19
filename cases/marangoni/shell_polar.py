#!/usr/bin/env python3
"""Shell thickness and packing against polar angle, drop held in a hot stream.

Usage: shell_polar.py <out-prefix> <case>[@t][:label] ...

For each case (quarter domain, symmetry planes y=0 and z=0, gas flows +x)
takes the particle positions at time t (default: the last complete frame of
postProcessing/resolvedCoupling/particles.dat), mirrors them into the full
drop and measures, about the particle centroid, with the polar angle theta
measured from the upstream stagnation point (theta = 0 faces the gas):

  per theta bin (30 deg):
    density    particles per solid angle / mean (1 = uniform coverage)
    rIn, rOut  10th-percentile inner and 90th-percentile outer particle
               edge (/R0)
    thickness  (rOut - rIn)/d
    packing    solids volume in the cone between rIn and rOut / cone volume
  whole shell (shell_packing.py measures): crust packing, mid-shell
  (peak) packing, thickness, neighbour number z.
Also reads the lock time from postProcessing/crust (first tLock > 0).

Writes <out-prefix>.png/.pdf (paper figure) and <out-prefix>.json.
"""
import glob, json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../dryingDrop"))
sys.argv, _argv = sys.argv[:1] + ["/dev/null"], sys.argv  # shell_packing parses argv at import
from shell_packing import measures  # noqa: E402
sys.argv = _argv

prefix = sys.argv[1]
EDGES = np.arange(0, 181, 30)


def frames(case):
    d = {}
    for f in sorted(glob.glob(os.path.join(case, "postProcessing/resolvedCoupling/particles*.dat"))):
        for line in open(f):
            if line[0] == "#":
                continue
            v = line.split()
            d.setdefault(float(v[0]), {})[(v[1], v[2])] = [float(v[3]), float(v[4]), float(v[5])]
    n = max(len(v) for v in d.values())
    return {t: np.array(list(v.values())) for t, v in d.items() if len(v) == n}


def lockTime(case):
    for f in sorted(glob.glob(os.path.join(case, "postProcessing/crust/*.dat"))):
        for line in open(f):
            if line[0] != "#":
                v = line.split()
                if float(v[11]) > 0:
                    return float(v[11])
    return None


def polar(x, d, R0):
    xc = x[:, 0].mean()
    q = x - [xc, 0, 0]
    full = np.vstack([q*[1, sy, sz] for sy in (1, -1) for sz in (1, -1)])
    r = np.linalg.norm(full, axis=1)
    th = np.degrees(np.arccos(np.clip(-full[:, 0]/r, -1, 1)))
    out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = (th >= lo) & (th < hi)
        sa = 2*math.pi*(math.cos(math.radians(lo)) - math.cos(math.radians(hi)))
        rm = r[m]
        if len(rm) < 3:
            out.append(dict(theta=(lo + hi)/2, n=int(m.sum()), expected=float(sa/(4*math.pi)*len(full)))); continue
        ri = np.percentile(rm - d/2, 10); ro = np.percentile(rm + d/2, 90)
        Vc = sa/3*(ro**3 - max(ri, 0)**3)
        out.append(dict(theta=(lo + hi)/2, n=int(m.sum()), expected=float(sa/(4*math.pi)*len(full)),
                        density=float(m.sum()/sa/(len(full)/(4*math.pi))),
                        rIn=float(ri/R0), rOut=float(ro/R0), thickness=float((ro - ri)/d),
                        packing=float(m.sum()*math.pi/6*d**3/Vc)))
    return out, full, xc


cases = []
for arg in sys.argv[2:]:
    c, _, lab = arg.partition(":")
    c, _, tt = c.partition("@")
    P = json.load(open(os.path.join(c, "params.json")))
    R0, d = P["R"], P["dP"]
    F = frames(c)
    ts = np.array(sorted(F))
    t = ts[-1] if not tt else ts[np.argmin(np.abs(ts - float(tt)))]
    bins, full, xc = polar(F[t], d, R0)
    # particles left near the centre (not in the shell) would blow up the
    # sphere-slice profile (1/r^2 weight); measure the shell without them
    rr = np.linalg.norm(full, axis=1)
    core = rr < 0.5*np.median(rr)
    whole = measures(full[~core], d)
    whole["nCore"] = int(core.sum())
    hist = []
    for tk in ts[::max(1, len(ts)//150)]:
        b0, _, _ = polar(F[tk], d, R0)
        # 60-degree caps (two bins each): fewer particles-in/out jumps
        cap = lambda bs: sum(x["n"] for x in bs)/sum(x["expected"] for x in bs)
        hist.append([float(tk), cap(b0[:2]), cap(b0[-2:])])
    cases.append(dict(hist=hist, case=c, label=lab or os.path.basename(c), t=float(t), tLock=lockTime(c),
                      xCentroid=float(xc/R0), bins=bins,
                      whole=dict(crustPacking=whole["crustPacking"], midShellPacking=whole["peakPacking"],
                                 thicknessOverD=whole["thicknessOverD"], z=whole["z"],
                                 rMean=whole["rMean"]/R0, nCore=whole["nCore"]),
                      xy=(full[(full[:, 2] >= -1.5*d) & (full[:, 2] <= 1.5*d)][:, :2]/R0).tolist()))

plt.rcParams.update({"font.family": "serif", "font.size": 9, "axes.linewidth": 0.6,
                     "xtick.direction": "in", "ytick.direction": "in"})
fig = plt.figure(figsize=(7.2, 5.4))
gs = fig.add_gridspec(2, 3)
ax = [fig.add_subplot(gs[0, i]) for i in range(3)]
cols = ["#1f4e79", "#c0504d", "#4f8a3a", "#7f6000"]
mk = ["o", "s", "^", "D"]
for i, cs in enumerate(cases):
    b = [x for x in cs["bins"] if "density" in x]
    th = [x["theta"] for x in b]
    kw = dict(color=cols[i], marker=mk[i], ms=4, lw=1, label=cs["label"])
    ax[0].plot(th, [x["thickness"] for x in b], **kw)
    ax[1].errorbar(th, [x["density"] for x in b],
                   yerr=[x["density"]/math.sqrt(x["n"]) for x in b], capsize=2, **kw)
    ax[2].plot(th, [x["packing"] for x in b], **kw)
for a, yl, tl in zip(ax, ["shell thickness / d", "coverage (1 = uniform)", "local packing fraction"],
                     ["(a)", "(b)", "(c)"]):
    a.set_xlabel(r"$\theta$ [deg] from upstream pole")
    a.set_ylabel(yl); a.set_xticks(EDGES); a.grid(alpha=0.25, lw=0.4)
    a.text(0.03, 0.94, tl, transform=a.transAxes, fontweight="bold")
ax[1].axhline(1, color="k", lw=0.5)
ax[0].legend(frameon=False, fontsize=8)
for i, cs in enumerate(cases[:3]):
    a = fig.add_subplot(gs[1, i])
    p = np.array(cs["xy"])
    a.scatter(p[:, 0], p[:, 1], s=6, c=cols[i], lw=0)
    for b in cs["bins"]:
        if "rIn" in b:
            for rr in (b["rIn"], b["rOut"]):
                tt = np.radians(np.linspace(b["theta"] - 15, b["theta"] + 15, 12))
                for sgn in (1, -1):
                    a.plot(-rr*np.cos(tt), sgn*rr*np.sin(tt), color="0.5", lw=0.6)
    a.annotate("", xy=(-0.55, 0.85), xytext=(-0.95, 0.85), arrowprops=dict(arrowstyle="->", lw=0.8))
    a.text(-0.95, 0.9, "gas", fontsize=8)
    lt = f", lock {cs['tLock']*1e3:.2f} ms" if cs["tLock"] else ""
    a.set(xlim=(-1, 1), ylim=(-1, 1), aspect="equal", xlabel="x / R$_0$", ylabel="y / R$_0$",
          title=f"({'def'[i]}) {cs['label']}\nt = {cs['t']*1e3:.2f} ms{lt}")
    a.title.set_fontsize(8)
a = fig.add_subplot(gs[1, 2])
for i, cs in enumerate(cases):
    h = np.array(cs["hist"])
    a.plot(h[:, 0]*1e3, h[:, 1], color=cols[i], lw=1, label=cs["label"])
    a.plot(h[:, 0]*1e3, h[:, 2], color=cols[i], lw=1, ls="--")
    if cs["tLock"]:
        a.axvline(cs["tLock"]*1e3, color=cols[i], lw=0.5, ls=":")
a.axhline(1, color="k", lw=0.5)
a.set(xlabel="t [ms]", ylabel="cap coverage (1 = uniform)", title="(f) front 0-60 deg (solid),\nrear 120-180 deg (dashed)")
a.title.set_fontsize(8)
a.grid(alpha=0.25, lw=0.4)
fig.tight_layout()
fig.savefig(prefix + ".png", dpi=300)
fig.savefig(prefix + ".pdf")
for cs in cases:
    cs.pop("xy"); cs["hist"] = cs["hist"][::5]
json.dump(cases, open(prefix + ".json", "w"), indent=1)
for cs in cases:
    print(cs["label"], f"t={cs['t']*1e3:.3f} ms lock={cs['tLock']}", json.dumps(cs["whole"]))
    for b in cs["bins"]:
        print("  ", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in b.items()})
