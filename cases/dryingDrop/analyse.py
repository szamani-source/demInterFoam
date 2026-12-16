#!/usr/bin/env python3
"""Test 2 analysis: drop radius R(t) from the liquid volume (octant:
V = pi R^3/6), particle radial positions, and the 1D continuum shell model.

Shell model (non-Brownian particles, Pe -> infinity, no internal flow):
particles stay where they are until the receding surface reaches them, then
pack against it at phi_c. Shell inner radius r_i from
    phi_c (R^3 - r_i^3) = phi_0 (R0^3 - R^3),
so the shell closes (r_i = 0, locking point) at R_lock = R0 (phi0/phi_c)^(1/3).

Metrics per method, at each written step:
  R/R0, fraction of particles in the shell (r > r_i - d/2), mean r/R,
  shell thickness from the particles (R - 5th percentile radius of shell
  members), and the cost (s CPU per ms simulated).
Usage: analyse.py <case> ... -> dd_results.json"""
import json, math, re, sys
import numpy as np

def parse(c):
    p = json.load(open(c + "/params.json"))
    log = open(c + "/log.demInterFoam").read().split("\nTime = ")[1:]
    rows = []
    for b in log[::10]:
        t = float(b.split("\n")[0])
        m = re.search(r"liquid volume = ([-0-9.e]+)", b)
        xs = re.findall(r"particle \d+ x = \(([^)]*)\)", b)
        ex = re.findall(r"ExecutionTime = ([0-9.e]+)", b)
        if not (m and xs):
            continue
        X = np.array([[float(v) for v in x.split()] for x in xs])
        rows.append((t, float(m.group(1)), np.linalg.norm(X, axis=1), float(ex[-1]) if ex else np.nan))
    return p, rows

res = {}
for c in sys.argv[1:]:
    p, rows = parse(c)
    phi0, phic, dP = p["phi0"], 0.6, p["dP"]
    R0 = (6*rows[0][1]/math.pi)**(1/3)
    out = dict(t=[], R=[], ri=[], fShell=[], fShellModel=[], rMeanOverR=[], cpu=[])
    for t, V, r, cpu in rows:
        R = (6*V/math.pi)**(1/3)
        ri3 = R**3 - phi0*(R0**3 - R**3)/phic
        ri = max(ri3, 0)**(1/3)
        inShell = r > ri - 0.5*dP
        # model shell fraction: particles initially in R..R0 shell over all
        fm = 1 - (min(R, R0)**3 - 0)/R0**3 if ri > 0 else 1.0
        out["t"].append(t); out["R"].append(R); out["ri"].append(ri)
        out["fShell"].append(float(np.mean(inShell))); out["fShellModel"].append(fm)
        out["rMeanOverR"].append(float(np.mean(r)/R)); out["cpu"].append(cpu)
    out.update(method=p["method"], N=p["N"], R0=R0,
               Rlock=R0*(phi0/phic)**(1/3),
               cpuPerMs=(rows[-1][3] - rows[0][3])/((rows[-1][0] - rows[0][0])*1e3))
    res[c] = out
    print("%-10s N %3d  t %.3g ms  R/R0 %.3f  in shell %.2f (model %.2f)  <r>/R %.3f  cpu %.0f s/ms"
          % (p["method"], p["N"], out["t"][-1]*1e3, out["R"][-1]/R0, out["fShell"][-1],
             out["fShellModel"][-1], out["rMeanOverR"][-1], out["cpuPerMs"]))
json.dump(res, open("dd_results.json", "w"))
