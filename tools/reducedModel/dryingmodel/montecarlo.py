"""Monte Carlo over uncertain inputs -> morphology probabilities.

Spec (JSON):
  {"n": 2000, "seed": 1,
   "fixed": {param: value, ...},
   "vary":  {param: {"dist": "uniform", "min": a, "max": b}
                   | {"dist": "normal", "mean": m, "sd": s, "min": a, "max": b}
                   | {"dist": "lognormal", "median": m, "gsd": g, "min": a, "max": b}
                   | {"dist": "loguniform", "min": a, "max": b}
                   | {"dist": "calibrated"}   # mean and sd from the calibration file
            }}
Calibrated parameters are always the base values; "vary" draws around them.
"""
import math
import multiprocessing as mp
import numpy as np
from .model import run, merged
from .morphology import LABELS

OUTPUTS = ("rLockOverR0", "rInOverR0", "hOverR_lock", "hollow_fraction", "crust_packing",
           "t_lock", "t_dry", "T_front_max", "T_wet_bulb", "Pe_eff", "thicknessOverD")


def _draw(rng, spec, n, cal):
    """n draws, truncated to [min, max] by rejection (no pile-up at the bounds)."""
    lo, hi = spec.get("min", -math.inf), spec.get("max", math.inf)
    out = np.empty(0)
    for _ in range(200):
        x = _draw_raw(rng, spec, 2*n, cal)
        out = np.concatenate([out, x[(x >= lo) & (x <= hi)]])
        if len(out) >= n:
            return out[:n]
    raise ValueError("bounds [%g, %g] reject almost all draws of %s" % (lo, hi, spec))


def _draw_raw(rng, spec, n, cal):
    d = spec["dist"]
    if d == "uniform":
        x = rng.uniform(spec["min"], spec["max"], n)
    elif d == "loguniform":
        x = np.exp(rng.uniform(math.log(spec["min"]), math.log(spec["max"]), n))
    elif d == "normal":
        x = rng.normal(spec["mean"], spec["sd"], n)
    elif d == "lognormal":
        x = spec["median"]*np.exp(rng.normal(0.0, math.log(spec["gsd"]), n))
    elif d == "calibrated":
        c = cal
        if "log10" in c:
            x = 10.0**rng.normal(c["log10"], max(c["log10_sd"], spec.get("min_log10_sd", 0.0)), n)
        else:
            x = rng.normal(c["mean"], max(c["sd"], spec.get("min_sd", 0.0)), n)
    else:
        raise ValueError("unknown dist %s" % d)
    return x


def _one(p):
    try:
        o = run(p)
        return {k: (float(o[k]) if o[k] is not None else math.nan) for k in OUTPUTS} | \
            dict(morphology=o["morphology"], boiling=bool(o["boiling"]))
    except Exception as e:     # a failed sample is reported, not hidden
        return dict(morphology="failed", error=repr(e))


def sample(spec, calibration=None, cal_unc=None, processes=None):
    rng = np.random.default_rng(spec.get("seed", 1))
    n = int(spec.get("n", 1000))
    base = dict(calibration or {})
    base.update(spec.get("fixed", {}))
    draws = {}
    for k, s in spec.get("vary", {}).items():
        c = None
        if s["dist"] == "calibrated":
            u = (cal_unc or {}).get(k, {})
            c = dict(u) if "log10" in u else dict(mean=base[k], sd=u.get("sd", 0.0))
        draws[k] = _draw(rng, s, n, c)
    inputs = []
    for i in range(n):
        p = dict(base)
        for k, v in draws.items():
            p[k] = float(v[i])
        inputs.append(merged(p))
    with mp.Pool(processes or mp.cpu_count()) as pool:
        outs = pool.map(_one, [{k: v for k, v in p.items()} for p in inputs], chunksize=8)
    return inputs, outs, list(draws)


def summarise(inputs, outs, varied):
    n = len(outs)
    labels = [o["morphology"] for o in outs]
    prob = {L: labels.count(L)/n for L in LABELS}
    if "failed" in labels:
        prob["failed"] = labels.count("failed")/n
    ok = [i for i, o in enumerate(outs) if o["morphology"] != "failed"]
    stats = {}
    for k in OUTPUTS:
        v = np.array([outs[i][k] for i in ok], float)
        v = v[np.isfinite(v)]
        if len(v):
            stats[k] = dict(p10=float(np.percentile(v, 10)), median=float(np.median(v)),
                            p90=float(np.percentile(v, 90)))
    # Spearman rank correlation of each varied input with key outputs
    def rank(a):
        r = np.empty(len(a))
        r[np.argsort(a)] = np.arange(len(a))
        return r
    sens = {}
    for k in varied:
        x = rank(np.array([inputs[i][k] for i in ok]))
        sens[k] = {}
        for y in ("rLockOverR0", "hollow_fraction", "hOverR_lock", "t_dry"):
            yy = rank(np.array([outs[i][y] for i in ok]))
            sens[k][y] = float(np.corrcoef(x, yy)[0, 1])
    # per-label probability with a binomial 95% interval (Wilson)
    ci = {}
    for L, p in prob.items():
        z = 1.96
        den = 1 + z*z/n
        c = (p + z*z/(2*n))/den
        h = z*math.sqrt(p*(1 - p)/n + z*z/(4*n*n))/den
        ci[L] = [max(c - h, 0.0), min(c + h, 1.0)]
    most = max(prob, key=prob.get)
    return dict(n=n, most_likely=most, probability=prob, probability_ci95=ci,
                outputs=stats, rank_correlation=sens)
