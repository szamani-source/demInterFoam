#!/usr/bin/env python3
"""Fit reduced-model parameters to 3D demInterFoam results.

  calibrate.py [targets.json] [--fit Pe_mix phi_c phi_shell c_edge] [--out data/calibration.json]
"""
import argparse, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dryingmodel.calibrate import calibrate

here = os.path.dirname(os.path.abspath(__file__))
ap = argparse.ArgumentParser()
ap.add_argument("targets", nargs="?", default=os.path.join(here, "data", "targets_test2_3d.json"))
ap.add_argument("--fit", nargs="+", default=["Pe_mix", "phi_c", "phi_shell", "c_edge"])
ap.add_argument("--exclude", nargs="*", default=[], help="target names to ignore")
ap.add_argument("--out", default=os.path.join(here, "data", "calibration.json"))
a = ap.parse_args()
T = json.load(open(a.targets))
res = calibrate(T, a.fit, exclude_targets=a.exclude)
res["targets_file"] = os.path.relpath(a.targets, here)
json.dump(res, open(a.out, "w"), indent=1)
print(json.dumps({k: res[k] for k in ("params", "uncertainty", "rms_scaled_residual")}, indent=1))
for d in res["fit"]:
    print("%-40s %-18s target %.4g model %.4g" % (d["run"], d["output"], d["target"], d["model"]))
