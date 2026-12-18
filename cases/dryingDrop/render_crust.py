#!/usr/bin/env python3
"""Images of crust formation in test 2 (octant run, mirrored to the full
drop): ray-traced 3D view (liquid surface translucent blue, free particles
blue-grey, locked particles orange) and the equatorial cross-section (liquid
fraction, particles cut by the plane).

Usage: render_crust.py <out.png> <cellCentres C> <case>:<time> ...
The core of the mesh must be uniform (cells of size h = R0/cpr up to 1.6 R0,
as made by tools/evap/mkcase.py drop3D)."""
import json, math, os, re, sys
import numpy as np
from scipy.ndimage import map_coordinates
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Circle
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tools/evap"))
from foamio import read_field

LOCK = np.array([0.95, 0.45, 0.12])
FREE = np.array([0.55, 0.62, 0.75])
LIQ = np.array([0.20, 0.45, 0.85])
BG = np.array([1.0, 1.0, 1.0])


def readList(path, kind=float):
    s = open(path).read()
    s = re.sub(r"/\*.*?\*/", "", s, flags=re.S)
    s = re.sub(r"//[^\n]*", "", s)
    if "FoamFile" in s:
        s = s[s.index("}") + 1:]
    m = re.match(r"\s*(\d+)\s*([({])", s)
    if m.group(2) == "{":
        v = s[m.end():s.index("}", m.end())]
        return np.full(int(m.group(1)), kind(v))
    body = s[m.end():s.rindex(")")]
    return np.array([kind(v) for v in body.split()])


def positions(path):
    s = open(path).read()
    return np.array([[float(v) for v in m.split()] for m in re.findall(r"\(([^()]*)\)\s*-?\d+", s)])


def load(case, t, C, h, n):
    a = read_field(os.path.join(case, t, "alpha.water"))
    grid = np.zeros((n, n, n))
    idx = np.floor(C/h).astype(int)
    m = np.all(idx < n, axis=1)
    grid[idx[m, 0], idx[m, 1], idx[m, 2]] = a[m]
    # pad: index 0 mirrors cell 0 (symmetry plane), outside = 0
    g = np.zeros((n + 2, n + 2, n + 2))
    g[1:n + 1, 1:n + 1, 1:n + 1] = grid
    g[0, :, :] = g[1, :, :]; g[:, 0, :] = g[:, 1, :]; g[:, :, 0] = g[:, :, 1]
    lp = os.path.join(case, t, "lagrangian", "kinematicCloud")
    X = positions(os.path.join(lp, "positions"))
    d = readList(os.path.join(lp, "d"))
    act = readList(os.path.join(lp, "active"), kind=lambda v: int(float(v)))
    if np.ndim(d) == 0 or len(d) != len(X): d = np.full(len(X), float(np.atleast_1d(d)[0]))
    if len(act) != len(X): act = np.full(len(X), int(act[0]))
    locked = act == 0
    # mirror to the full drop
    Xs, ds, ls = [], [], []
    for sx in (1, -1):
        for sy in (1, -1):
            for sz in (1, -1):
                Xs.append(X*np.array([sx, sy, sz])); ds.append(d); ls.append(locked)
    return g, np.vstack(Xs), np.concatenate(ds), np.concatenate(ls)


def alphaAt(g, P, h):
    u = np.abs(P)/h + 0.5
    return map_coordinates(g, u.T, order=1, mode="constant", cval=0.0)


def render(g, X, d, lk, h, L, npx=420):
    # orthographic camera looking along -v (from an elevated oblique angle)
    az, el = math.radians(35), math.radians(25)
    v = np.array([math.cos(el)*math.cos(az), math.cos(el)*math.sin(az), math.sin(el)])
    up0 = np.array([0, 0, 1.0])
    right = np.cross(up0, v); right /= np.linalg.norm(right)
    up = np.cross(v, right)
    s = np.linspace(-L, L, npx)
    U, W = np.meshgrid(s, -s)
    O = (U[..., None]*right + W[..., None]*up + 2*L*v).reshape(-1, 3)
    D = -v
    N = len(O)
    # spheres
    tS = np.full(N, np.inf); nS = np.zeros((N, 3)); cS = np.zeros((N, 3))
    for x, dd, l in zip(X, d, lk):
        oc = O - x
        b = oc @ D
        c = np.sum(oc*oc, axis=1) - (dd/2)**2
        disc = b*b - c
        hit = disc > 0
        t = np.where(hit, -b - np.sqrt(np.maximum(disc, 0)), np.inf)
        better = t < tS
        tS[better] = t[better]
        nS[better] = (O[better] + t[better, None]*D - x)/(dd/2)
        cS[better] = LOCK if l else FREE
    # liquid surface: march the trilinear alpha to the first 0.5 crossing
    tL = np.full(N, np.inf); nL = np.zeros((N, 3))
    ts = np.linspace(0, 4*L, 480)
    prev = np.zeros(N)
    done = np.zeros(N, bool)
    for k, t in enumerate(ts):
        P = O + t*D
        a = alphaAt(g, P, h)
        cross = (~done) & (a >= 0.5) & (k > 0)
        if cross.any():
            f = (0.5 - prev[cross])/np.maximum(a[cross] - prev[cross], 1e-9)
            tL[cross] = ts[k - 1] + f*(ts[k] - ts[k - 1])
            done |= cross
        prev = a
    hitL = np.isfinite(tL)
    if hitL.any():
        P = O[hitL] + tL[hitL, None]*D
        e = 0.25*h
        gr = np.stack([alphaAt(g, P + e*np.eye(3)[i], h) - alphaAt(g, P - e*np.eye(3)[i], h)
                       for i in range(3)], 1)
        nL[hitL] = -gr/np.maximum(np.linalg.norm(gr, axis=1, keepdims=True), 1e-12)
    light = np.array([0.4, -0.3, 0.85]); light /= np.linalg.norm(light)
    hv = (light - D); hv /= np.linalg.norm(hv)

    def shade(n, col, spec=0.35, shin=40):
        lam = np.clip(n @ light, 0, 1)
        sp = np.clip(n @ hv, 0, 1)**shin
        return np.clip(col*(0.30 + 0.70*lam[:, None]) + spec*sp[:, None], 0, 1)

    img = np.tile(BG, (N, 1))
    hs = np.isfinite(tS)
    img[hs] = shade(nS[hs], cS[hs])
    liq = hitL & (tL < tS)
    lc = shade(nL[liq], np.tile(LIQ, (liq.sum(), 1)), spec=0.6, shin=60)
    behind = img[liq]
    img[liq] = 0.55*lc + 0.45*behind*np.array([0.75, 0.85, 1.0])
    return img.reshape(npx, npx, 3)


def section(ax, g, X, d, lk, h, L, R0):
    s = np.linspace(-L, L, 400)
    XX, YY = np.meshgrid(s, s)
    P = np.stack([XX.ravel(), YY.ravel(), np.full(XX.size, 0.5*h*0.02)], 1)
    a = alphaAt(g, P, h).reshape(XX.shape)
    ax.imshow(a, extent=[-L/R0, L/R0, -L/R0, L/R0], origin="lower", cmap="Blues", vmin=0, vmax=1.3)
    ax.contour(XX/R0, YY/R0, a, levels=[0.5], colors=[LIQ*0.7], linewidths=1.2)
    for x, dd, l in zip(X, d, lk):
        if abs(x[2]) < dd/2:
            r = math.sqrt((dd/2)**2 - x[2]**2)
            ax.add_patch(Circle((x[0]/R0, x[1]/R0), r/R0, fc=LOCK if l else FREE, ec="k", lw=0.3))
    th = np.linspace(0, 2*np.pi, 200)
    ax.plot(np.cos(th), np.sin(th), color="0.6", lw=0.6, ls=":")
    ax.set_xlim(-L/R0, L/R0); ax.set_ylim(-L/R0, L/R0); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])


def main():
    out, Cpath = sys.argv[1], sys.argv[2]
    items = [a.rsplit(":", 1) for a in sys.argv[3:]]
    C = read_field(Cpath)
    P = json.load(open(os.path.join(items[0][0], "params.json")))
    R0 = P["R"]; h = R0/P["cpr"]; n = int(round(1.5*R0/h))
    L = 1.05*R0
    ncol = len(items)
    fig, ax = plt.subplots(2, ncol, figsize=(2.6*ncol, 5.6))
    for j, (case, t) in enumerate(items):
        g, X, d, lk = load(case, t, C, h, n)
        img = render(g, X, d, lk, h, L)
        ax[0, j].imshow(img); ax[0, j].axis("off")
        nl = int(lk.sum()//8); nt = int(len(lk)//8)
        ax[0, j].set_title("t = %.1f ms\n%d of %d locked" % (float(t)*1e3, nl, nt), fontsize=9)
        section(ax[1, j], g, X, d, lk, h, L, R0)
    ax[1, 0].set_ylabel("equatorial cut", fontsize=9)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(color=LIQ, label="liquid"), Patch(color=FREE, label="free particle"),
                        Patch(color=LOCK, label="locked (crust)")],
               loc="lower center", ncol=3, fontsize=9, frameon=False)
    fig.suptitle("Test 2: crust formation on a drying 50 um drop (explicit DEM, 3 um particles; "
                 "dotted circle = initial drop)", fontsize=10)
    fig.tight_layout(rect=(0, 0.04, 1, 0.97))
    fig.savefig(out, dpi=150)


main()
