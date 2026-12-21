#!/usr/bin/env python3
"""Verification cases for the capillary-suction (suspension crust) and
bulk-boiling options, built on the Nesic-Vodnik drop (cases/nesicVodnik/
mknv.py: validated demInterFoam defaults, stream3D quarter domain, held
drop, continuum suspension with crust, Knudsen + crust-limited evaporation).

Usage: mktest.py <out> [case=178] [cpr=4] [nProcs=1] [F=100]
                 [shell=0.75] [cCore=0.3] [sShell=0.4]
                 [suction=0|1] [scale=F] [coverage=0.9]
                 [boiling=0|1] [Tliquid=<K>] [radiation=0] [waterLimit=0|1]

shell : inner radius / R0 of a crust laid down at t = 0 (0 = no crust):
        cells with alpha >= 0.5 and centre radius >= shell R0 get
        sCrust = alpha sShell, c = 0; the core gets c = cCore.
        cMax is 0.42 (gel point, as the v0.6.5 runs after 30 s).
Tliquid: initial temperature of the liquid (default: mknv's) inside
        radius Tradius R0 (default 1), e.g. 388.15 and 0.6 for a boiling
        test (superheated core, surface below the boiling point).
Then:  ./Allprep (mesh + fields), python3 init.py (shell), ./Allsolve
"""
import json, os, re, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
out = sys.argv[1]
opt = dict(a.split("=", 1) for a in sys.argv[2:])
case = opt.get("case", "178"); cpr = opt.get("cpr", "4"); nP = opt.get("nProcs", "1")
F = opt.get("F", "100")
subprocess.check_call([sys.executable, os.path.join(here, "..", "nesicVodnik", "mknv.py"), out,
                       "case=" + case, "F=" + F, "cpr=" + cpr, "nProcs=" + nP, "endReal=1",
                       "knudsen=1", "crustEvap=1", "radiation=" + opt.get("radiation", "0"),
                       "cMax=0.42"])
with open(os.path.join(out, "constant/suspensionProperties"), "a") as f:
    if opt.get("suction", "0") == "1":
        f.write("capillarySuction true;\nsuctionSigma 0.0705;\nsuctionScale %s;\nsuctionCoverage %s;\n"
                % (opt.get("scale", F), opt.get("coverage", "0.9")))
    if opt.get("waterLimit", "0") == "1":
        f.write("waterLimit true;\n")
with open(os.path.join(out, "constant/evaporationProperties"), "a") as f:
    if opt.get("boiling", "0") == "1":
        f.write("boiling { active true; }\n")
lines = open(os.path.join(out, "Allrun")).read().rstrip("\n").split("\n")
open(os.path.join(out, "Allprep"), "w").write("\n".join(lines[:-1]) + "\n")
open(os.path.join(out, "Allsolve"), "w").write("#!/bin/sh\ncd ${0%/*} || exit 1\n" + lines[-1] + "\n")
for f in ("Allprep", "Allsolve"):
    os.chmod(os.path.join(out, f), 0o755)
json.dump(dict(shell=float(opt.get("shell", "0.75")), cCore=float(opt.get("cCore", "0.3")),
               sShell=float(opt.get("sShell", "0.4")),
               Tliquid=float(opt["Tliquid"]) if "Tliquid" in opt else None,
               Tradius=float(opt.get("Tradius", "1"))),
          open(os.path.join(out, "init.json"), "w"))
open(os.path.join(out, "init.py"), "w").write(open(os.path.join(here, "init_shell.py")).read())
print("made", out)
