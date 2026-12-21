#!/usr/bin/env python3
"""T1: receding-film solute enrichment, VoF vs the 1D moving-boundary
reference driven by the film thickness the VoF run produced.

Usage: analyse_film.py <case> [<case> ...] [--fig out.png] [--json out.json]
Prints, per case: solute conservation, film Peclet number, surface-cell w
error over time, profile error at each write time.
"""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "evap"))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "paper"))
import foamio
import soluteRef1d as ref1d


def solute_log(case):
    d = os.path.join(case, "postProcessing", "solute")
    rows = []
    for f in sorted(os.listdir(d)):
        rows += [l.split() for l in open(os.path.join(d, f)) if not l.startswith("#")]
    a = np.array(rows, float)
    _, i = np.unique(a[:, 0], return_index=True)
    return a[i]


def ref_cell_avg(xf, s, xr, wr):
    """Average of the reference profile over the liquid part of each cell."""
    out = np.full(len(xf) - 1, np.nan)
    for i in range(len(xf) - 1):
        lo, hi = xf[i], min(xf[i + 1], s)
        if hi <= lo:
            continue
        m = (xr >= lo) & (xr < hi)
        out[i] = wr[m].mean() if m.any() else np.interp(0.5*(lo + hi), xr, wr)
    return out


def analyse(case):
    F = json.load(open(os.path.join(case, "film.json")))
    P = json.load(open(os.path.join(case, "params.json")))
    S = {k: float(v) for k, v in F["solute"].items() if k in ("D", "w0")}
    D, w0 = S["D"], S.get("w0", 0.05)
    h, nyz, n = F["h"], F["nyz"], P["n"]
    x0, A = P["x0"], F["A"]
    xf = x0 + h*np.arange(n + 1)
    L = solute_log(case)
    t, Vl = L[:, 0], L[:, 7]
    t = np.concatenate([[0.0], t]); Vl = np.concatenate([[F["H"]*F["A"]], Vl])
    hfilm = Vl/A
    H = lambda tt: np.interp(tt, t, hfilm)
    tw = [float(d) for d in foamio.times(case) if float(d) > 0]
    tend = t[-1]
    xr_, wr_, outs = ref1d.planar(H, D, w0, tend, N=600, nt=6000, t_out=tw)
    v = (hfilm[0] - hfilm[-1])/tend
    res = dict(case=os.path.basename(case), D=D, h=h, v=v, Pe=v*hfilm[0]/D,
               cellPe=v*h/D,
               massDrift=float(abs(L[-1, 3] - L[0, 3])/L[0, 3]))
    prof = []
    for tt in tw:
        tdir = [d for d in foamio.times(case) if abs(float(d) - tt) < 1e-12][0]
        w = foamio.field(case, tdir, "wSolute", n*nyz*nyz).reshape(nyz, nyz, n).mean((0, 1))
        a = foamio.field(case, tdir, "alpha.water", n*nyz*nyz).reshape(nyz, nyz, n).mean((0, 1))
        s = x0 + H(tt)
        xr, wr = outs[tt]
        wref = ref_cell_avg(xf, s, xr + x0, wr)
        m = a > 0.5
        wsurf_ref = wr[-1]
        err = np.nanmax(np.abs(w[m] - wref[m]))/(wsurf_ref - w0)
        prof.append(dict(t=tt, xc=list(0.5*(xf[1:] + xf[:-1])[m]), w=list(w[m]),
                         wref=list(wref[m]), xr=list(xr + x0), wr=list(wr), s=s,
                         maxErrRel=float(err), wsTrue=float(wsurf_ref)))
    res["profiles"] = prof
    res["noCorr"] = str(F["solute"].get("hardtWondraCorrection", "true")) == "false"
    # surface-cell w over time vs the same cell average of the reference
    res["maxProfileErr"] = max(p["maxErrRel"] for p in prof)
    return res


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    R = [analyse(c) for c in args]
    for r in R:
        print("%s: D %.2g h %.2g um, v %.2f mm/s, Pe %.1f, cell Pe %.2f, solute drift %.1e,"
              " max profile error %.1f%% of the enrichment" %
              (r["case"], r["D"], r["h"]*1e6, r["v"]*1e3, r["Pe"], r["cellPe"],
               r["massDrift"], 100*r["maxProfileErr"]))
        for p in r["profiles"]:
            print("   t %.2e  surface (true) w %.4f  VoF surface cell %.4f  ref cell %.4f  err %.1f%%"
                  % (p["t"], p["wsTrue"], p["w"][-1], p["wref"][-1], 100*p["maxErrRel"]))
    if "json" in opts:
        json.dump(R, open(opts["json"], "w"))
    if "fig" in opts:
        import pubstyle as ps
        if len(R) == 4:
            fig, axs = ps.fig(ps.DOUBLE*0.8, 0.75, ncols=2, nrows=2)
            fig.subplots_adjust(wspace=0.28, hspace=0.45)
        else:
            fig, axs = ps.fig(ps.DOUBLE, 0.36, ncols=len(R))
        axs = np.atleast_1d(axs).ravel()
        for ax, r, L in zip(axs, R, "abcdef"):
            for k, p in enumerate(r["profiles"]):
                c = ps.C[k % len(ps.C)]
                ax.plot(np.array(p["xr"])*1e6, p["wr"], color=c, lw=0.9)
                ax.plot(np.array(p["xc"])*1e6, p["w"], "o", color=c, ms=2.8, mfc="none",
                        label="%.1f ms" % (p["t"]*1e3))
            ax.set_xlabel(r"$x$ [$\mu$m] (wall at %.0f)" % (r["profiles"][0]["xr"][0]*1e6 - 0))
            ax.set_ylabel("solute mass fraction $w$")
            ps.panel(ax, L)
            ax.set_title("Pe = %.0f, %.2g cells/$\\mu$m%s" % (r["Pe"], 1e-6/r["h"],
                         ", no drift corr." if r.get("noCorr") else ""), loc="right", fontsize=7)
        axs[0].legend(loc="upper left", ncol=2)
        fig.savefig(opts["fig"])
        print("wrote", opts["fig"])
