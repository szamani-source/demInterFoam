#!/usr/bin/env python3
"""Particle temperature vs references. Usage: analyse_heat.py <outpng> <case> ...
Point cases: lumped analytic Tp = Tf + (T0 - Tf) exp(-t/tau), tau = rho cp d^2/(6 Nu k)
(backward Euler value per step also given). All cases: 1D radial conduction reference
(sphere + fluid shell of the box volume, ref1d_sphere.py)."""
import json, os, sys
import numpy as np
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ref1d_sphere
out = sys.argv[1]
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
res = {}
for c in sys.argv[2:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    name = os.path.basename(c.rstrip('/'))
    d = np.loadtxt(os.path.join(c, 'postProcessing/particleHeat/Tp.dat'))
    t, Tp = d[:, 0], d[:, 3]
    R = 0.5*P['d']; Rout = (3/(4*np.pi))**(1/3)*P['L']
    tr, Tr = ref1d_sphere.solve(R, P['kP'], P['rhoP']*P['cpP'], P['kL'], P['rhoL']*P['cpL'],
                                P['T0'], P['Tf'], Rout, t.max())
    th = (P['Tf'] - Tp)/(P['Tf'] - P['T0'])
    l, = ax[0].plot(t*1e3, Tp, 'o', ms=3, label=name)
    ax[0].plot(tr*1e3, Tr, '-', color=l.get_color(), lw=1, label=name + ' 1D conduction ref')
    e = {}
    Tri = np.interp(t, tr, Tr)
    e['max|Tp-T1D|/dT'] = float(np.max(np.abs(Tp - Tri))/(P['Tf'] - P['T0']))
    if P['type'] == 'heatPoint':
        Nu = 2.0
        tau = P['rhoP']*P['cpP']*P['d']**2/(6*Nu*P['kL'])
        dt = t[1] - t[0]
        Tbe = P['Tf'] - (P['Tf'] - P['T0'])*(1/(1 + dt/tau))**np.round(t/dt)
        Tan = P['Tf'] - (P['Tf'] - P['T0'])*np.exp(-t/tau)
        ax[0].plot(t*1e3, Tan, '--', color=l.get_color(), lw=1, label=name + ' lumped Nu=2 exact')
        e['tau'] = tau; e['dt/tau'] = dt/tau
        e['max|Tp-Tbackward Euler|/dT'] = float(np.max(np.abs(Tp - Tbe))/(P['Tf'] - P['T0']))
        e['max|Tp-Texact|/dT'] = float(np.max(np.abs(Tp - Tan))/(P['Tf'] - P['T0']))
        ax[1].semilogy(t/tau, th, 'o', ms=3, color=l.get_color(), label=name)
        ax[1].semilogy(t/tau, np.exp(-t/tau), '--', color=l.get_color(), lw=1)
    # energy balance from the log
    lg = open(os.path.join(c, 'log.demInterFoam')).read().splitlines()
    E = [float(x.split()[-1]) for x in lg if x.startswith('particleHeat: energy')]
    if E:
        e['energy drift rel'] = float((max(E) - min(E))/abs(E[0]))
    res[name] = e
    print(name, e)
ax[0].set_xlabel('t (ms)'); ax[0].set_ylabel('particle T (K)'); ax[0].legend(fontsize=7)
ax[1].set_xlabel('t / tau'); ax[1].set_ylabel('(Tf - Tp)/(Tf - T0)'); ax[1].legend(fontsize=7)
ax[1].set_title('point particles vs lumped exponential')
fig.tight_layout(); fig.savefig(out, dpi=130)
json.dump(res, open(os.path.splitext(out)[0] + '.json', 'w'), indent=1)
