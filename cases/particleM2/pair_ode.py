#!/usr/bin/env python3
"""Overdamped reference for the approach of two equal point particles under
van der Waals attraction (and optional double-layer repulsion) with the
lubrication model and Stokes drag, fluid at rest:
    dh/dt = -(F_vdw - F_edl)/(cn(h) + beta/2),  beta = 3 pi mu d
Usage: pair_ode.py <case> ... (prints the time to contact, and the simulated one)"""
import json, os, sys
import numpy as np
from scipy.integrate import solve_ivp
for c in sys.argv[1:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    d = P['d']; mu = P['muL']; Rs = d/4
    A = 0.8e-20; hv = 4e-10; lmin = 0.01*Rs; lcut = 0.5*Rs
    beta = 3*np.pi*mu*d
    def rhs(t, y):
        h = y[0]
        F = A*Rs/(6*max(h, hv)**2)
        if P['edl']:
            k = 1/1e-8; e = np.exp(-k*max(h, 0))
            F -= 2*np.pi*8.8541878128e-12*78.5*k*Rs*0.05**2*e/(1 + e)
        cn = 6*np.pi*mu*Rs**2*(1/max(h, lmin) - 1/lcut) if (P['lub'] and h < lcut) else 0
        return [-F/(cn + beta/2)]
    ev = lambda t, y: y[0]; ev.terminal = True
    s = solve_ivp(rhs, [0, 0.1], [P['positions'][1][0] - P['positions'][0][0] - d], events=ev, max_step=1e-6, rtol=1e-8)
    dd = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'))
    a = dd[dd[:, 2] == 0]; b = dd[dd[:, 2] == 1]
    g = b[:, 3] - a[:, 3] - d
    tc = a[np.argmax(g < 0), 0] if (g < 0).any() else np.nan
    print('%s: contact at %.3f ms (overdamped reference %.3f ms)' % (os.path.basename(c), tc*1e3,
          s.t_events[0][0]*1e3 if len(s.t_events[0]) else np.nan))
