#!/usr/bin/env python3
"""1D radial reference for a sphere (radius R, kP, rhoCpP) at T0 in a fluid
shell (kF, rhoCpF) at Tf, insulated at Rout (equal volume to the box).
Implicit finite volume, fine grid. Usage: ref1d_sphere(params) -> (t, Tp_mean)."""
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import spsolve

def solve(R, kP, rcP, kF, rcF, T0, Tf, Rout, tEnd, nP=60, nF=600, nt=2000):
    # grid: uniform in the particle, geometric growth in the fluid
    rp = np.linspace(0, R, nP + 1)
    q = 1.01
    dr0 = R/nP
    rf = [R]
    while rf[-1] < Rout:
        rf.append(rf[-1] + dr0*q**(len(rf) - 1))
    rf = np.array(rf); rf[-1] = Rout
    rFace = np.concatenate([rp, rf[1:]])
    rC = 0.5*(rFace[1:] + rFace[:-1])
    V = 4/3*np.pi*(rFace[1:]**3 - rFace[:-1]**3)
    A = 4*np.pi*rFace**2
    inP = rC < R
    k = np.where(inP, kP, kF); rc = np.where(inP, rcP, rcF)
    n = len(rC)
    # face conductances (harmonic)
    G = np.zeros(n + 1)
    for f in range(1, n):
        d1 = rFace[f] - rC[f-1]; d2 = rC[f] - rFace[f]
        G[f] = A[f]/(d1/k[f-1] + d2/k[f])
    T = np.where(inP, T0, Tf).astype(float)
    # log-spaced output, small steps first
    ts = np.concatenate([[0], np.geomspace(tEnd*1e-5, tEnd, nt)])
    out = [np.sum((rc*V*T)[inP])/np.sum((rc*V)[inP])]
    for i in range(1, len(ts)):
        dt = ts[i] - ts[i-1]
        C = rc*V/dt
        main = C + G[:-1] + G[1:]
        M = diags([main, -G[1:-1], -G[1:-1]], [0, 1, -1], format='csc')
        T = spsolve(M, C*T)
        out.append(np.sum((rc*V*T)[inP])/np.sum((rc*V)[inP]))
    return ts, np.array(out)

if __name__ == '__main__':
    import sys
    t, Tp = solve(20e-6, 1.4, 2200*700, 0.6, 1000*4180, 300, 350, 124e-6, 5e-4)
    for i in range(0, len(t), 200): print(t[i], Tp[i])
