#!/usr/bin/env python3
"""Unresolved settling of a 5 mm glass sphere in water vs the single-particle ODE
(m + Cm rho_f Vp) dv/dt = (rho_p - rho_f) Vp g - 1/2 Cd rho_f A |v| v,
Cd Clift-Gauvin (the solver default), Cm 0.5, eps = 1.
usage: settling_ode.py <out name> case:label [case:label ...]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', '..', '..', 'tools', 'paper'))
import pubstyle as ps
from scipy.integrate import solve_ivp

out = sys.argv[1]
cases = [a.split(':', 1) for a in sys.argv[2:]]
d, rp, rf, nu, g, Cm = 0.005, 2500.0, 998.2, 1.004e-6, 9.81, 0.5
mu = rf * nu; Vp = np.pi / 6 * d ** 3; A = np.pi / 4 * d ** 2; m = rp * Vp


def Cd(Re):
    Re = max(Re, 1e-9)
    return 24 / Re * (1 + 0.15 * Re ** 0.687) + 0.42 / (1 + 42500 * Re ** -1.16)


def rhs(t, y):
    z, v = y
    Re = rf * abs(v) * d / mu
    F = (rp - rf) * Vp * (-g) - 0.5 * Cd(Re) * rf * A * abs(v) * v
    return [v, F / (m + Cm * rf * Vp)]


f, ax = ps.fig(ps.SINGLE, 0.72)
tmax = 0
for ic, (case, lab) in enumerate(cases):
    P = np.loadtxt(os.path.join(case, 'postProcessing/resolvedCoupling/particles.dat'), comments='#')
    t, z, w = P[:, 0], P[:, 5], P[:, 8]
    z0 = z[0]
    mask = np.arange(len(z)) < np.argmax(z < 1.5 * d)    # until 1.5 d above the bottom
    tend = t[mask][-1]
    sol = solve_ivp(rhs, (0, tend), [z0, 0.0], max_step=1e-4, rtol=1e-9, atol=1e-12, dense_output=True)
    vo = sol.sol(t[mask])[1]
    err = np.abs(w[mask] - vo)
    print('%s: terminal ODE %.4f, solver %.4f m/s (%.2f %%); max |dv| %.4f m/s (%.2f %% of terminal); max |dz| %.2f mm'
          % (lab, -vo[-1], -w[mask][-1], 100 * abs(w[mask][-1] / vo[-1] - 1), err.max(), 100 * err.max() / abs(vo[-1]),
             1e3 * np.abs(z[mask] - sol.sol(t[mask])[0]).max()))
    ax.plot(t[mask], -w[mask], color=ps.C[ic], label=lab)
    if tend > tmax:
        tmax = tend; tt = np.linspace(0, tend, 400); vv = -sol.sol(tt)[1]
ax.plot(tt, vv, '--', color=ps.REF, lw=0.9, label='single-particle ODE')
ax.set_xlabel('$t$ (s)'); ax.set_ylabel('settling speed (m/s)')
ax.set_xlim(0, tmax); ax.set_ylim(0, None)
ax.legend(loc='lower right')
ps.save(f, out)
