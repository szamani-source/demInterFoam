#!/usr/bin/env python3
"""T4: drying drop. Surface enrichment E = w_surface/w_mean vs the 1D
spherical reference driven by the run's R(t) (liquid at rest, same solute
D) and the steady d2-law estimate of Vehring et al. (2007),
E = 1 + Pe/5 + Pe^2/525, Pe = kappa/(8 D). With precipitation: crust onset
vs the reference and the estimate t/t_d = 1 - (E w0/wSat)^(2/3).

The run's surface value is the mean w of the liquid cells (alpha > 0.5) next
to the surface (log column wSurf); the reference is sampled the same way:
mean over the shell of one cell size h under the surface.

Radial profiles at the write times (cells with alpha > 0.5, binned by the
cell-centre radius) against the reference profile need the cell centres:
--centres=<dir with 0/C> (postProcess -func writeCellCentres -time 0).

Usage: analyse_drop.py <case> ... [--fig=out.png] [--json=out.json]
       [--centres=<case>] [--profiles=out.png]
"""
import json, os, sys
import numpy as np
here = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(here, "..", "..", "tools", "paper"))
from analyse_film import solute_log
import soluteRef1d as ref1d


def analyse(case):
    Dj = json.load(open(os.path.join(case, "drop.json")))
    S = Dj["solute"]
    D, w0 = float(S["D"]), float(S.get("w0", 0.05))
    R0, cpr = Dj["R0"], Dj["cpr"]
    h = R0/cpr
    L = solute_log(case)
    t, Vl = L[:, 0], L[:, 7]
    R = (Vl*8*3/(4*np.pi))**(1/3)              # octant
    tt = np.concatenate([[0.0], t]); RR = np.concatenate([[R0], R])
    # d2 law fit: R^2 = R0^2 - kappa t/4 over the run
    m = t > 0.1*t[-1]
    kap = -4*np.polyfit(t[m], R[m]**2, 1)[0]
    Pe = kap/(8*D)
    td = 4*R0**2/kap
    Rf = lambda x: np.interp(x, tt, RR)
    tg = np.linspace(0, t[-1], 41)[1:]
    xi, w, outs = ref1d.spherical(Rf, D, w0, t[-1], N=500, nt=8000, t_out=list(tg))
    Eref, Esim, Erefs = [], [], []
    for x in tg:
        r, wr = outs[x]
        Rx = Rf(x)
        vol = r**2
        wm = (wr*vol).sum()/vol.sum()
        sh = r > Rx - h
        Erefs.append(((wr*vol)[sh].sum()/vol[sh].sum())/wm)
        Eref.append((wr[-1] + 0.5*(wr[-1] - wr[-2]))/wm)
        k = np.argmin(abs(t - x))
        Esim.append(L[k, 5]/L[k, 4])
    res = dict(case=os.path.basename(case), D=D, kappa=kap, Pe=Pe, td=td, cpr=cpr,
               t=list(tg), Esim=Esim, Eref_cell=Erefs, Eref_surface=Eref,
               Evehring=1 + Pe/5 + Pe**2/525,
               drift=float(abs(L[-1, 3] - L[0, 3])/L[0, 3]),
               cellPe=(kap/(8*R0))*h/D)
    if str(S.get("precipitation", "false")) == "true":
        wsat = float(S["wSat"])
        on = t[np.argmax(L[:, 9] > 0)] if (L[:, 9] > 0).any() else np.nan
        # reference onset: shell-of-one-cell mean and true surface reach wSat
        t_cell = t_surf = np.nan
        tg2 = np.linspace(0, t[-1], 401)[1:]
        _, _, outs2 = ref1d.spherical(Rf, D, w0, t[-1], N=500, nt=8000, t_out=list(tg2))
        for x in tg2:
            r, wr = outs2[x]
            sh = r > Rf(x) - h
            ws_cell = (wr*r**2)[sh].sum()/(r**2)[sh].sum()
            if np.isnan(t_cell) and ws_cell >= wsat: t_cell = x
            if np.isnan(t_surf) and wr[-1] >= wsat: t_surf = x
        Ess = 1 + Pe/5 + Pe**2/525
        res.update(onset=on, onsetRefCell=t_cell, onsetRefSurface=t_surf,
                   onsetVehring=td*(1 - (Ess*w0/wsat)**(2/3)),
                   crystalFraction=float(L[-1, 2]/L[-1, 3]))
    return res


def profiles(case, centres):
    sys.path.insert(0, os.path.join(here, "..", "..", "tools", "evap"))
    import foamio
    C = foamio.field(centres, "0", "C")
    r = np.linalg.norm(C, axis=1)
    Dj = json.load(open(os.path.join(case, "drop.json")))
    S = Dj["solute"]; D, w0 = float(S["D"]), float(S.get("w0", 0.05))
    L = solute_log(case)
    t, Vl = L[:, 0], L[:, 7]
    R = (Vl*8*3/(4*np.pi))**(1/3)
    tt = np.concatenate([[0.0], t]); RR = np.concatenate([[Dj["R0"]], R])
    Rf = lambda x: np.interp(x, tt, RR)
    tw = [d for d in foamio.times(case) if float(d) > 0]
    _, _, outs = ref1d.spherical(Rf, D, w0, float(tw[-1]), N=500, nt=8000,
                                 t_out=[float(d) for d in tw])
    res = []
    for d in tw:
        a = foamio.field(case, d, "alpha.water", len(r))
        w = foamio.field(case, d, "wSolute", len(r))
        m = a > 0.5
        h = Dj["R0"]/Dj["cpr"]
        edges = np.arange(0, Rf(float(d)) + h, h/2)
        idx = np.digitize(r[m], edges)
        rb = [r[m][idx == k].mean() for k in range(1, len(edges)) if (idx == k).any()]
        wb = [w[m][idx == k].mean() for k in range(1, len(edges)) if (idx == k).any()]
        rr, wr = outs[float(d)]
        res.append(dict(t=float(d), rb=rb, wb=wb, rr=list(rr), wr=list(wr), R=Rf(float(d))))
    return res


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=", 1) for a in sys.argv[1:] if a.startswith("--"))
    R = [analyse(c) for c in args]
    for r in R:
        n = len(r["t"])
        print("%s: kappa %.3g m2/s, t_d %.2f ms, Pe %.2f, cell Pe %.2f, solute drift %.1e"
              % (r["case"], r["kappa"], r["td"]*1e3, r["Pe"], r["cellPe"], r["drift"]))
        for i in range(4, n, max(n//5, 1)):
            print("   t/t_d %.3f  E sim %.4f  ref (cell shell) %.4f  ref (surface) %.4f"
                  % (r["t"][i]/r["td"], r["Esim"][i], r["Eref_cell"][i], r["Eref_surface"][i]))
        print("   final: E sim %.4f, ref cell %.4f (%+.1f%%), Vehring steady %.4f"
              % (r["Esim"][-1], r["Eref_cell"][-1],
                 100*(r["Esim"][-1]/r["Eref_cell"][-1] - 1), r["Evehring"]))
        if "onset" in r:
            print("   crust onset %.3f ms; reference cell shell %.3f ms, surface %.3f ms;"
                  " Vehring estimate %.3f ms; crystals %.1f%% of solute"
                  % (r["onset"]*1e3, r["onsetRefCell"]*1e3, r["onsetRefSurface"]*1e3,
                     r["onsetVehring"]*1e3, 100*r["crystalFraction"]))
    if "centres" in opts:
        for r, c in zip(R, args):
            r["profiles"] = profiles(c, opts["centres"])
    if "json" in opts:
        json.dump(R, open(opts["json"], "w"))
    if "profiles" in opts and "centres" in opts:
        import pubstyle as ps
        fig, axs = ps.fig(ps.DOUBLE, 0.36, ncols=len(R))
        axs = np.atleast_1d(axs)
        for ax, r, Lt in zip(axs, R, "abcdef"):
            for k, p in enumerate(r["profiles"]):
                c = ps.C[k % len(ps.C)]
                ax.plot(np.array(p["rr"])*1e6, p["wr"], color=c, lw=0.9)
                ax.plot(np.array(p["rb"])*1e6, p["wb"], "o", color=c, ms=2.5, mfc="none",
                        label="%.1f ms" % (p["t"]*1e3))
            ax.set_xlabel(r"$r$ [$\mu$m]")
            ax.set_ylabel("solute mass fraction $w$")
            ps.panel(ax, Lt)
            ax.set_title("Pe = %.1f" % r["Pe"], loc="right", fontsize=7)
        axs[0].legend(loc="upper left", ncol=2)
        fig.savefig(opts["profiles"])
        print("wrote", opts["profiles"])
    if "fig" in opts:
        import pubstyle as ps
        fig, ax = ps.fig(ps.SINGLE, 0.8)
        for k, r in enumerate(R):
            c = ps.C[k]
            x = np.array(r["t"])/r["td"]
            ax.plot(x, r["Eref_cell"], color=c, lw=1.0)
            ax.plot(x, r["Eref_surface"], color=c, lw=0.6, ls=":")
            ax.plot(x[::2], np.array(r["Esim"])[::2], "o", color=c, mfc="none", ms=3,
                    label="Pe = %.1f" % r["Pe"])
            ax.axhline(r["Evehring"], color=c, lw=0.6, ls="--")
        ax.set_xlabel("$t/t_d$")
        ax.set_ylabel("surface enrichment $E = w_s/\\bar w$")
        ax.legend(loc="upper left")
        for k, r in enumerate(R):
            if "onset" in r and np.isfinite(r["onset"]):
                ax.axvline(r["onset"]/r["td"], color=ps.C[k], lw=0.6, ls="-.")
        ax.text(0.03, 0.72, "symbols: VoF, surface cells\nsolid: 1D reference, same cell shell\n"
                "dotted: 1D reference, surface value\ndashed: Vehring steady state\n"
                "dash-dot: crust onset (VoF)",
                transform=ax.transAxes, ha="left", va="top", fontsize=6)
        fig.savefig(opts["fig"])
        print("wrote", opts["fig"])
