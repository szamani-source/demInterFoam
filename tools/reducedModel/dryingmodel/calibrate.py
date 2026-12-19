"""Calibrate reduced-model parameters against 3D demInterFoam results.

Targets file (JSON): {"runs": [{"label", "inputs": {...model inputs...},
"targets": {output_name: value, ...}, "weights": {output_name: w}}]}.
Any model output can be a target (rLockOverR0, rInOverR0, crust_packing,
mid_shell_packing, t_lock, t_dry, hOverR_lock, ...).  Times are compared in
log space, everything else as absolute differences (scaled by `scale`).

Fitted parameters are bounded; Pe_mix is fitted in log10.  The result file
(data/calibration.json) is what run_drop.py / monte_carlo.py load by default,
so a new set of 3D runs (M3 sweep) only needs a new targets file and a rerun
of calibrate.py.
"""
import json
import math
import numpy as np
from scipy.optimize import least_squares
from .model import run

BOUNDS = dict(Pe_mix=(-1.0, 4.0), phi_c=(0.30, 0.63), phi_shell=(0.45, 0.68),
              c_edge=(0.0, 1.5), phi_max=(0.58, 0.70), n_diff=(1.0, 3.0))
LOG = {"Pe_mix"}
SCALE = dict(rLockOverR0=0.02, rInOverR0=0.03, crust_packing=0.02,
             mid_shell_packing=0.03, hOverR_lock=0.03)
TIME = {"t_lock", "t_dry"}


def _to_model(names, x):
    return {n: (10.0**v if n in LOG else float(v)) for n, v in zip(names, x)}


def residuals(x, names, runs, fixed, detail=None):
    pars = _to_model(names, x)
    res = []
    for r in runs:
        inp = dict(fixed)
        inp.update(r["inputs"])
        inp.update(pars)
        out = run(inp)
        w = r.get("weights", {})
        for k, v in r["targets"].items():
            if k in TIME:
                e = math.log(out[k]/v)/0.05
            else:
                e = (out[k] - v)/SCALE.get(k, 0.02)
            res.append(w.get(k, 1.0)*e)
            if detail is not None:
                detail.append(dict(run=r["label"], output=k, target=v, model=float(out[k])))
    return np.array(res)


def calibrate(targets, names, x0=None, fixed=None, exclude_targets=()):
    runs = []
    for r in targets["runs"]:
        r = dict(r)
        r["targets"] = {k: v for k, v in r["targets"].items() if k not in exclude_targets}
        runs.append(r)
    fixed = fixed or {}
    lo = [BOUNDS[n][0] for n in names]
    hi = [BOUNDS[n][1] for n in names]
    start = {"Pe_mix": 1.0, "phi_c": 0.55, "phi_shell": 0.6, "c_edge": 0.6,
             "phi_max": 0.64, "n_diff": 1.5}
    x0 = x0 or [start[n] for n in names]
    sol = least_squares(residuals, x0, bounds=(lo, hi), args=(names, runs, fixed),
                        diff_step=1e-2, x_scale="jac")
    detail = []
    r = residuals(sol.x, names, runs, fixed, detail)
    # linearised 1-sigma uncertainty (residuals are already in units of their scale)
    try:
        J = sol.jac
        dof = max(len(r) - len(names), 1)
        s2 = float(r @ r)/dof
        cov = np.linalg.pinv(J.T @ J)*max(s2, 1.0)
        sd = np.sqrt(np.diag(cov))
    except Exception:
        sd = np.full(len(names), np.nan)
    params = _to_model(names, sol.x)
    unc = {}
    for n, v, s in zip(names, sol.x, sd):
        unc[n] = dict(log10=float(v), log10_sd=float(s)) if n in LOG else dict(sd=float(s))
    return dict(params=params, uncertainty=unc, fixed=fixed, cost=float(sol.cost),
                rms_scaled_residual=float(math.sqrt(np.mean(r**2))), fit=detail,
                fitted=names, n_targets=len(r))


def load_calibration(path):
    with open(path) as f:
        c = json.load(f)
    p = dict(c.get("fixed", {}))
    p.update(c["params"])
    return p
