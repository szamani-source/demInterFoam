#!/usr/bin/env python3
"""T3: precipitation onset in the receding film. The model nucleates when
the surface cell reaches wSat (supersaturation 1); the reference gives the
time the true surface value and the surface-cell average (cell of the run's
size) reach wSat. Also: solute conservation (dissolved + crystals).

Usage: analyse_precip.py <case>
"""
import json, os, sys
import numpy as np
from analyse_film import solute_log, ref_cell_avg
import soluteRef1d as ref1d


def analyse(case, quiet=False):
    F = json.load(open(os.path.join(case, "film.json")))
    P = json.load(open(os.path.join(case, "params.json")))
    S = F["solute"]
    D, w0, wsat = float(S["D"]), float(S.get("w0", 0.05)), float(S["wSat"])
    L = solute_log(case)
    t, Vl = L[:, 0], L[:, 7]
    tt = np.concatenate([[0.0], t]); hh = np.concatenate([[F["H"]*F["A"]], Vl])/F["A"]
    Hf = lambda x: np.interp(x, tt, hh)
    # first step with precipitation (not the dry residue of emptied cells)
    on = t[np.argmax(L[:, 9] > 0)] if (L[:, 9] > 0).any() else np.nan
    # reference until onset: surface value and surface-cell average
    tg = np.linspace(0, min(on*3, t[-1]), 601)[1:]
    xi, w, outs = ref1d.planar(Hf, D, w0, tg[-1], N=600, nt=6000, t_out=list(tg))
    h = F["h"]; x0 = P["x0"]; xf = x0 + h*np.arange(P["n"] + 1)
    tsurf = tcell = np.nan
    for x in tg:
        xr, wr = outs[x]
        s = x0 + Hf(x)
        if np.isnan(tsurf) and wr[-1] >= wsat:
            tsurf = x
        wc = ref_cell_avg(xf, s, xr + x0, wr)
        frac = np.clip((s - xf[:-1])/h, 0, 1)
        # cells the model can nucleate in: liquid (alpha > 1e-3) and next to
        # a cell below alpha 0.5
        nb = np.zeros_like(frac, bool)
        lowa = frac < 0.5
        nb[:-1] |= lowa[1:]; nb[1:] |= lowa[:-1]
        cand = (frac > 1e-3) & nb
        if np.isnan(tcell) and np.nanmax(np.where(cand, wc, -1)) >= wsat:
            tcell = x
    drift = abs(L[-1, 3] - L[0, 3])/L[0, 3]
    if not quiet:
        print("%s: onset %.3e s; reference: true surface %.3e s, surface cells (model criterion) %.3e s;"
              " crystals %.1f%% of solute at end; solute drift %.1e"
              % (os.path.basename(case), on, tsurf, tcell, 100*L[-1, 2]/L[-1, 3], drift))
    return dict(onset=on, tsurf=tsurf, tcell=tcell, drift=drift)


if __name__ == "__main__":
    for c in sys.argv[1:]:
        analyse(c)
