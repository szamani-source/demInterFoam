#!/usr/bin/env python3
"""Plots for the thermocapillary two-layer benchmark.
Usage: plot_layers.py <out.png> <case:time> ...   (first cases = resolution
series of props 1; any case with props 2 is drawn in panel c)"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools", "evap"))
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import layers_exact as LE
from foamio import read_field

out = sys.argv[1]
fig, ax = plt.subplots(1, 4, figsize=(18, 4.2))
conv = []
for arg in sys.argv[2:]:
    c, t = arg.split(":")
    P = json.load(open(os.path.join(c, "params.json")))
    N, h, L, a = P["N"], P["h"], P["L"], P["a"]; Nx = 2*N
    S = LE.solve(P)
    U = read_field(os.path.join(c, t, "U")).reshape(2, N, Nx, 3)[0]
    xc = -L + (np.arange(Nx) + 0.5)*h; yc = -a + (np.arange(N) + 0.5)*h
    lab = f"N={N}" + (" unequal fluids" if P["props"] == "2" else "") + (f" {P['np']} procs" if P["np"] > 1 else "")
    j0 = N//2
    xx = np.linspace(-L, L, 400)
    if P["props"] == "1":
        ax[0].plot(xc*1e3, U[j0, :, 0]*1e3, "o-", ms=3, label=lab)
        i = Nx//4 + Nx//2   # x ~ L/2
        ax[1].plot(U[:, i, 0]*1e3, yc*1e3, "o-", ms=3, label=f"{lab}, x={xc[i]*1e3:.2f} mm")
        _, ue, _ = LE.fields(S, xc[j0*0 + np.arange(Nx)], 0*xc)
        conv.append((N, abs(np.abs(U[j0, :, 0]).max()/np.abs(ue).max() - 1)))
        ref = (S, xc[i])
    else:
        ax[2].plot(xc*1e3, U[j0, :, 0]*1e3, "o-", ms=3, label=lab)
        _, ue, _ = LE.fields(S, xx, 0*xx)
        ax[2].plot(xx*1e3, ue*1e3, "k-", lw=1, label="exact")
S, xi = ref
_, ue, _ = LE.fields(S, xx, 0*xx)
ax[0].plot(xx*1e3, ue*1e3, "k-", lw=1, label="exact (Stokes)")
yy = np.linspace(-P["a"], P["b"], 400) if False else np.linspace(-0.5e-3, 0.5e-3, 400)
_, uy, _ = LE.fields(S, 0*yy + xi, yy)
ax[1].plot(uy*1e3, yy*1e3, "k-", lw=1, label="exact")
conv = sorted(conv)
n = np.array([c[0] for c in conv]); e = np.array([c[1] for c in conv])
ax[3].loglog(n, e*100, "o-", label="interface speed error")
ax[3].loglog(n, e[0]*100*(n[0]/n), "k:", label="1st order")
ax[0].set(xlabel="x [mm]", ylabel="u at interface [mm/s]", title="(a) interface velocity")
ax[1].set(xlabel="u [mm/s]", ylabel="y [mm]", title="(b) u profile")
ax[2].set(xlabel="x [mm]", ylabel="u at interface [mm/s]", title="(c) unequal fluids (rho, mu, k x 0.5)")
ax[3].set(xlabel="cells across channel", ylabel="% error", title="(d) convergence")
for x in ax:
    x.legend(fontsize=7)
fig.tight_layout(); fig.savefig(out, dpi=110)
print(conv)
