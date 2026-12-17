#!/usr/bin/env python3
"""Test 2 analysis for the continuum (suspension module) drying drop, with
the same metrics as analyse.py: fraction of the solids volume in the shell
(r > r_i - d/2, r_i from the shell model), solids-weighted <r>/R, and the
solids volume conservation. Needs ascii fields and 0/C, 0/V
(postProcess -func 'writeCellCentres' / 'writeCellVolumes' -time 0).
Usage: analyse_cont.py <case> ... -> merged into dd_results.json"""
import json, math, os, re, sys
import numpy as np

def rd(path):
    s = open(path).read()
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\(", s)
    if not m:
        return None
    n = int(m.group(2)); body = s[m.end():]
    if m.group(1) == "vector":
        v = re.findall(r"\(([^()]*)\)", body)[:n]
        return np.array([[float(x) for x in a.split()] for a in v])
    return np.array(body.split(")")[0].split()[:n], dtype=float)

res = json.load(open("dd_results.json")) if os.path.exists("dd_results.json") else {}
for c in sys.argv[1:]:
    p = json.load(open(c + "/params.json"))
    C = rd(c + "/0/C"); V = rd(c + "/0/V")
    r = np.linalg.norm(C, axis=1)
    log = open(c + "/log.demInterFoam").read().split("\nTime = ")[1:]
    Vliq = {}
    for b in log:
        t = float(b.split("\n")[0]); m = re.search(r"liquid volume = ([-0-9.e]+)", b)
        if m:
            Vliq[t] = float(m.group(1))
    tl = np.array(sorted(Vliq))
    ex = re.findall(r"ExecutionTime = ([0-9.e]+)", log[-1])
    phi0, phic, dP = p["phi0"], 0.6, p["dP"]
    R0 = (6*Vliq[tl[0]]/math.pi)**(1/3)
    out = dict(t=[], R=[], ri=[], fShell=[], fShellModel=[], rMeanOverR=[], solids=[], cmax=[])
    times = sorted([d for d in os.listdir(c) if re.match(r"^[0-9.e-]+$", d) and float(d) > 0], key=float)
    for d in times:
        a = rd(f"{c}/{d}/alpha.water"); cs = rd(f"{c}/{d}/cS")
        if a is None or cs is None:
            continue
        t = float(d); Vl = Vliq[tl[np.argmin(abs(tl - t))]]
        R = (6*Vl/math.pi)**(1/3)
        ri = max(R**3 - phi0*(R0**3 - R**3)/phic, 0)**(1/3)
        w = a*cs*V
        out["t"].append(t); out["R"].append(R); out["ri"].append(ri)
        out["fShell"].append(float(w[r > ri - 0.5*dP].sum()/w.sum()))
        out["fShellModel"].append(1 - min(R, R0)**3/R0**3 if ri > 0 else 1.0)
        out["rMeanOverR"].append(float((w*r).sum()/w.sum()/R))
        out["solids"].append(float(w.sum())); out["cmax"].append(float(cs.max()))
    out.update(method="cont" + ("" if p.get("viscosity", "true") == "true" else "-noVisc"),
               N=0, R0=R0, Rlock=R0*(phi0/phic)**(1/3),
               cpuPerMs=float(ex[0])/(tl[-1]*1e3) if ex else float("nan"))
    res[c] = out
    for i in range(len(out["t"])):
        print("%-14s t %.3f ms R/R0 %.3f shell %.2f (model %.2f) <r>/R %.3f cmax %.3f solids %.4g"
              % (out["method"], out["t"][i]*1e3, out["R"][i]/R0, out["fShell"][i],
                 out["fShellModel"][i], out["rMeanOverR"][i], out["cmax"][i], out["solids"][i]))
    print("cpu %.0f s/ms" % out["cpuPerMs"])
json.dump(res, open("dd_results.json", "w"))
