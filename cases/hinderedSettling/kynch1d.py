#!/usr/bin/env python3
"""Method 4 (continuum) for test 1b: 1D batch sedimentation, solids
fraction phi(z,t) with the Richardson-Zaki/Kynch flux
f(phi) = u0 phi (1-phi)^n for phi < phiMax, 0 at phiMax (Godunov upwind,
monotone; the bed forms where phi reaches phiMax). Same column as the
particle cases (params.json of a case). Usage: kynch1d.py <case> [n] [phiMax]"""
import json, math, os, sys, time
import numpy as np
c = sys.argv[1]
n = float(sys.argv[2]) if len(sys.argv) > 2 else 4.48
phiMax = float(sys.argv[3]) if len(sys.argv) > 3 else 0.6
p = json.load(open(os.path.join(c, "params.json")))
H, u0, phi0 = p["H"], p["u0"], p["phiActual"]
N = 200
dz = H/N
f = lambda ph: np.where(ph < phiMax, u0*ph*(1 - ph)**n*np.clip((phiMax - ph)/phiMax*20, 0, 1), 0.0)
def godunov(a, b):
    # downward flux from cell a (above) to cell b (below); f is unimodal
    lo, hi = np.minimum(a, b), np.maximum(a, b)
    s = np.linspace(0, 1, 41)[:, None]
    fs = f(lo + s*(hi - lo))
    return np.where(a <= b, fs.min(0), fs.max(0))
phi = np.full(N, phi0)
fmax = f(np.linspace(0, phiMax, 400)).max()
dfdphi = u0*4
dt = 0.4*dz/max(dfdphi, 1e-30)
tEnd = 1.5*H*(1 - phi0/phiMax)/(u0*(1 - phi0)**n)
t, rec = 0.0, []
t0 = time.time()
while t < tEnd:
    F = np.zeros(N + 1)      # F[i]: downward flux through face below cell i (face i)
    F[1:N] = godunov(phi[1:], phi[:-1])
    phi += dt/dz*(F[1:] - F[:-1])
    t += dt
    if len(rec) == 0 or t - rec[-1][0] > tEnd/200:
        top = (np.nonzero(phi > 0.5*phi0)[0].max() + 1)*dz
        bed = (np.nonzero(phi > 0.5*(phi0 + phiMax))[0].max() + 1)*dz if (phi > 0.5*(phi0 + phiMax)).any() else 0
        rec.append((t, top, bed))
cpu = time.time() - t0
rec = np.array(rec)
m = (rec[:, 1] > 0.6*H) & (rec[:, 1] < 0.95*H)
vTop = -np.polyfit(rec[m, 0], rec[m, 1], 1)[0]
print("kynch1d n %.2f phiMax %.2f: top speed/u0 %.3f, final bed height/H %.3f (phi0/phiMax %.3f), cpu %.2f s" % (
    n, phiMax, vTop/u0, rec[-1, 2]/H, phi0/phiMax, cpu))
json.dump(dict(t=rec[:, 0].tolist(), hTop=rec[:, 1].tolist(), hBed=rec[:, 2].tolist(), n=n, phiMax=phiMax, cpu=cpu),
          open("kynch_n%.2f.json" % n, "w"))
