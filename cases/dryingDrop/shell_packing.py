#!/usr/bin/env python3
"""How dense is the dried particle shell, independent of its thickness?

Usage: shell_packing.py <out.json> <case>[@tMax][:label] ... [--ref rcp.npy ...]

For each particle run (octant, symmetry planes x=y=z=0), takes the particle
positions of the last step from log.demInterFoam ("resolvedCoupling:
particle k x = ..."), mirrors them into the full drop and reports
  crustPorosity : the crust module's measure (all solids over the shell
                  between the 10th-percentile inner and 90th-percentile
                  outer particle edge), packing = 1 - porosity
  peakPacking   : maximum of the radial solids-fraction profile phi(r)
                  (exact sphere-slice volumes, bins of d/4, averaged over d)
  z             : mean number of neighbours within 1.05 d (mirrored set),
                  particles in the shell middle (radius between the 25th
                  and 75th percentile)
Reference (--ref): random packings from a periodic box (x y z L columns,
d = 1) carved into spherical shells with the same particle diameter, mean
radius and centre spread as each run, measured the same way. The ratio
run / reference tells how far the run is from a random packing of a shell
of the same thickness.
"""
import json, math, os, re, sys
import numpy as np
from scipy.spatial import cKDTree

args = sys.argv[2:]
refs = []
if "--ref" in args:
    i = args.index("--ref"); refs = args[i + 1:]; args = args[:i]


def lastPositions(c, tMax=1e30):
    """Positions of the latest step at or before tMax over all
    log.demInterFoam* files (restarts write log.demInterFoam.r<n>)."""
    import glob
    best = None
    for f in glob.glob(c + "/log.demInterFoam*"):
        for b in open(f).read().split("\nTime = ")[1:]:
            try:
                t = float(b.split("\n")[0])
            except ValueError:
                continue
            if t > tMax or (best and t <= best[0]):
                continue
            xs = re.findall(r"resolvedCoupling: particle (\d+) x = \(([-0-9.e]+) ([-0-9.e]+) ([-0-9.e]+)\)", b)
            if xs:
                best = (t, np.array([[float(v) for v in m[1:]] for m in xs]))
    if best is None:
        raise SystemExit("no particle positions in " + c)
    return best


def mirror(x):
    out = []
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                out.append(x*np.array([sx, sy, sz]))
    return np.vstack(out)


def crustPoro(r, d):
    rIn = np.sort(r - d/2); rOut = np.sort(r + d/2); n = len(r)
    ri = rIn[int(0.1*(n - 1) + 0.5)]; ro = rOut[int(0.9*(n - 1) + 0.5)]
    Vs = n*math.pi/6*d**3
    return 1 - Vs/(4/3*math.pi*(ro**3 - max(ri, 0)**3)), ri, ro


def profile(r, d):
    """Solids fraction in thin spherical bins (sphere-slab volumes; slab
    curvature neglected, fine for r >> d)."""
    a = d/2
    edges = np.arange(max(r.min() - a, 0), r.max() + a + d/4, d/4)
    phi = np.zeros(len(edges) - 1)
    for ri in r:
        lo = np.clip(edges[:-1] - ri, -a, a); hi = np.clip(edges[1:] - ri, -a, a)
        V = math.pi*(a*a*(hi - lo) - (hi**3 - lo**3)/3)
        phi += V*(ri/np.maximum(0.5*(edges[:-1] + edges[1:]), 1e-30))**2
    rc = 0.5*(edges[:-1] + edges[1:])
    shellV = 4*math.pi*rc**2*(edges[1:] - edges[:-1])
    return rc, phi/shellV


def measures(x, d):
    r = np.linalg.norm(x, axis=1)
    poro, ri, ro = crustPoro(r, d)
    rc, phi = profile(r, d)
    k = 4  # average over one diameter (4 bins)
    sm = np.convolve(phi, np.ones(k)/k, mode="same")
    t = cKDTree(x)
    nb = np.array([len(v) - 1 for v in t.query_ball_point(x, 1.05*d)])
    q1, q3 = np.percentile(r, [25, 75])
    mid = (r >= q1) & (r <= q3)
    return dict(N=len(x), crustPorosity=poro, crustPacking=1 - poro, rIn=ri, rOut=ro,
                thicknessOverD=(ro - ri)/d, peakPacking=float(sm.max()),
                z=float(nb[mid].mean()), rMean=float(r.mean()), rStd=float(r.std()))


def carve(ref, rMean, rStd, N, d, seed=0):
    """Shell from a random packing: particles whose radius from a random
    centre lies within the band that holds N particles around rMean (same
    count and mean radius as the run; band width follows)."""
    a = np.load(ref); X, L = a[:, :3]*d, a[0, 3]*d
    # tile 3x3x3 so a shell of radius ~ L fits
    sh = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)])*L
    X = (X[None, :, :] + sh[:, None, :]).reshape(-1, 3)
    c = np.random.default_rng(seed).uniform(0, L, 3)
    r = np.linalg.norm(X - c, axis=1)
    k = np.argsort(np.abs(r - rMean))[:N]
    return X[k] - c


res = []
for arg in args:
    c, _, lab = arg.partition(":")
    c, _, tm = c.partition("@")  # optional case@tMax: last step at or before tMax
    P = json.load(open(c + "/params.json"))
    d = P["dP"]
    t, x = lastPositions(c, float(tm) if tm else 1e30)
    X = mirror(x)
    m = measures(X, d)
    m.update(case=os.path.basename(c), label=lab or os.path.basename(c), t=t, R0=P["R"], phi0=P["phi0"])
    for ref in refs:
        Y = carve(ref, m["rMean"], m["rStd"], len(X), d)
        mr = measures(Y, d)
        tag = os.path.splitext(os.path.basename(ref))[0]
        m["ref_" + tag] = {k: mr[k] for k in ("crustPacking", "peakPacking", "z", "thicknessOverD")}
    res.append(m)

json.dump(res, open(sys.argv[1], "w"), indent=1)
print("%-22s %5s %7s %8s %8s %6s" % ("run", "N", "t/d", "crustPk", "peakPk", "z"))
for m in res:
    print("%-22s %5d %7.2f %8.3f %8.3f %6.2f" % (m["label"], m["N"], m["thicknessOverD"], m["crustPacking"],
                                               m["peakPacking"], m["z"]))
    for k, v in m.items():
        if k.startswith("ref_"):
            print("  %-20s %5s %7.2f %8.3f %8.3f %6.2f" % (k[4:], "", v["thicknessOverD"], v["crustPacking"],
                                                       v["peakPacking"], v["z"]))
