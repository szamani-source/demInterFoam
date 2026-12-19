#!/usr/bin/env python3
"""Liquid-bridge verification figure.
(a) force vs gap: exact Young-Laplace bridge (bridge_yl.py JSON), the solver's
    force from the debug output of two pair runs (bridgeModel rabinovich and
    toroidal), the rupture gaps (Lian 1993 cut-off, exact);
(b) error of the closed forms at contact over bridge volume and contact angle
    (all bridge_yl JSON files given).
Also prints the solver/formula agreement and the pair trajectory against an
ODE with the same force (rabinovich run).

Usage: analyse_bridge.py <out.png> <out.json> <rabinovich case> <toroidal case> <yl.json (theta 30, V 1%)> [more yl.json]
"""
import json, os, re, sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bridge_yl import rabinovich
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

png, js, cR, cT, yl0 = sys.argv[1:6]
yls = sys.argv[6:] or [yl0]
C1, C2, C3 = '#257de0', '#f47230', '#00b894'


def tor(phi, h, th):
    s = 0.5*h; r1 = ((1 - np.cos(phi)) + s)/np.cos(phi + th)
    y0 = np.sin(phi) - r1*(1 - np.sin(phi + th)); a = y0 + r1
    x = min(s + 1 - np.cos(phi), r1)
    I = a*a*x - a*(x*np.sqrt(max(r1*r1 - x*x, 0)) + r1*r1*np.arcsin(x/r1)) + r1*r1*x - x**3/3
    c = 1 - np.cos(phi)
    return 2*(np.pi*I - np.pi*c*c*(3 - c)/3), y0, r1


def toroidal(h, V, th):
    f = lambda p: tor(p, h, th)[0] - V
    ps = np.radians(np.linspace(0.5, 80, 400))
    vs = [f(p) if p < np.pi/2 - th else np.nan for p in ps]
    for i in range(len(ps) - 1):
        if vs[i]*vs[i+1] < 0:
            p = brentq(f, ps[i], ps[i+1]); _, y0, r1 = tor(p, h, th)
            return (np.pi*y0 + np.pi*y0*y0/r1)/(2*np.pi) if y0 > 0 else np.nan
    return np.nan


def solver(case):
    P = json.load(open(os.path.join(case, 'params.json')))
    rows = re.findall(r'^LFdbg h (\S+) vn (\S+) FLn (\S+)', open(os.path.join(case, 'log.demInterFoam')).read(), re.M)
    d = np.array(rows, float)
    return P, d[d[:, 0] > 0]


Y = json.load(open(yl0)); th = np.radians(Y['theta']); V = Y['Vfrac']*4/3*np.pi
yr = np.array(Y['rows'])
PR, dR = solver(cR); PT, dT = solver(cT)
R = PR['d']/2; sig = 0.072; F0 = 2*np.pi*R*sig       # equal spheres: Rb = R
res = dict(theta=Y['theta'], Vfrac=Y['Vfrac'], hRupExact=Y['hRupExact'], hRupLian=Y['hRupLian'])
res['solverVsFormula_rabinovich'] = float(np.max(np.abs(dR[:, 2]/(F0*np.array([rabinovich(h/R, V, th) for h in dR[:, 0]])) - 1)))

tt = np.array([toroidal(h/R, V, th) for h in dT[::10, 0]])
res['solverVsFormula_toroidal'] = float(np.nanmax(np.abs(dT[::10, 2]/(F0*tt) - 1)))

# trajectory of the rabinovich pair vs ODE (gas drag of the mixture, Stokes)
p = np.loadtxt(os.path.join(cR, 'postProcessing', 'resolvedCoupling', 'particles.dat'))
t = np.unique(p[:, 0]); gap = []
for ti in t:
    q = p[p[:, 0] == ti]; gap.append(abs(q[1, 3] - q[0, 3]) - PR['d'])
gap = np.array(gap)
m = PR['rhoP']*np.pi/6*PR['d']**3
a = PR.get('alpha', 0.01)
mu = a*PR['muL'] + (1 - a)*1.18*1.55e-5
beta = 3*np.pi*mu*PR['d']
def rhs(_, u):
    h, v = u            # v = dh/dt
    F = F0*rabinovich(max(h, 0)/R, V, th) if h < Y['hRupLian']*R else 0
    return [v, -2*F/m - beta/m*v]
ev = lambda _, u: u[0]; ev.terminal = True
sol = solve_ivp(rhs, [0, t[-1]], [PR['positions'][1][0] - PR['positions'][0][0] - PR['d'], 0],
                events=ev, max_step=1e-8, rtol=1e-9, atol=1e-15)
tc_ode = sol.t[-1]
k = np.argmax(gap <= 0.0) if np.any(gap <= 0) else -1
res['contactTimeSolver_us'] = float(t[k]*1e6); res['contactTimeODE_us'] = float(tc_ode*1e6)
mask = t < tc_ode*0.95
hode = np.interp(t[mask], sol.t, sol.y[0])
res['trajectoryMaxGapDiff_rel'] = float(np.max(np.abs(gap[mask] - hode))/gap[0])

# contact-force errors over volume and angle
tab = []
for f in yls:
    y = json.load(open(f)); r0 = y['rows'][0]; t2 = np.radians(y['theta']); V2 = y['Vfrac']*4/3*np.pi
    tab.append(dict(theta=round(y['theta']), Vfrac=y['Vfrac'], exact=r0[1],
                    rabinovich=r0[2]/r0[1] - 1, toroidal=toroidal(r0[0], V2, t2)/r0[1] - 1,
                    hRupExact=y['hRupExact'], hRupLian=y['hRupLian']))
res['contact'] = tab
json.dump(res, open(js, 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'contact'}, indent=1))
for r in tab:
    print('theta %2d V %.3f: exact %.3f  rabinovich %+.1f%%  toroidal %+.1f%%  rupture Lian/exact %.3f'
          % (r['theta'], r['Vfrac'], r['exact'], 100*r['rabinovich'], 100*r['toroidal'], r['hRupLian']/r['hRupExact']))

fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
hh = np.linspace(1e-4, Y['hRupExact'], 200)
ax[0].plot(yr[:, 0], yr[:, 1], 'k-', lw=2, label='exact (Young-Laplace, fixed volume)')
ax[0].plot(dR[::4, 0]/R, dR[::4, 2]/F0, 'o', ms=4, color=C2, label='solver, bridgeModel rabinovich (default)')
ax[0].plot(dT[::4, 0]/R, dT[::4, 2]/F0, 's', ms=4, color=C1, label='solver, bridgeModel toroidal')
ax[0].plot(hh, [rabinovich(h, V, th) for h in hh], '-', lw=1, color=C2)
ax[0].plot(hh, [toroidal(h, V, th) for h in hh], '-', lw=1, color=C1)
ax[0].axvline(Y['hRupLian'], color='#666666', ls='--', lw=1)
ax[0].axvline(Y['hRupExact'], color='k', ls=':', lw=1)
ax[0].text(Y['hRupLian'] - 0.005, 0.9, 'rupture: Lian (dashed, solver)\nexact (dotted)', fontsize=8, color='#666666', va='top', ha='right')
ax[0].set_xlabel('gap h / R'); ax[0].set_ylabel(r'F / (2$\pi$ R $\sigma$)')
ax[0].set_title('Equal spheres, bridge volume %.0f%% of a particle, %.0f deg' % (100*Y['Vfrac'], Y['theta']), fontsize=10)
ax[0].set_ylim(0, 1); ax[0].legend(fontsize=8, frameon=False)
lab = ['%d deg\n%.1f%%' % (r['theta'], 100*r['Vfrac']) for r in tab]
x = np.arange(len(tab))
ax[1].bar(x - 0.2, [100*r['rabinovich'] for r in tab], 0.38, color=C2, label='rabinovich (default)')
ax[1].bar(x + 0.2, [100*r['toroidal'] for r in tab], 0.38, color=C1, label='toroidal')
ax[1].axhline(0, color='k', lw=0.8)
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=8)
ax[1].set_ylabel('force error at contact vs exact (%)')
ax[1].set_title('Contact force error by contact angle and bridge volume', fontsize=10)
ax[1].legend(fontsize=8, frameon=False)
for s in ax: s.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(png, dpi=150)
