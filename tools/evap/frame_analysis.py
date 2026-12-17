#!/usr/bin/env python3
"""Drop released into a uniform stream, simulated in the drop's moving frame
(holdDrop mode frame). Compares the drop lab velocity with the point-particle
ODE using Schiller-Naumann drag: dV/dt = 3/4 rho_g/rho_l CD/d |Ur| Ur."""
import sys, os, re, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import logfile
from scipy.integrate import solve_ivp
c = sys.argv[1]
P = json.load(open(os.path.join(c, 'params.json')))
txt = open(logfile(c)).read()
t = np.array([float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)])
rows = np.array(re.findall(r'^dropFrame: x = (\S+) u = (\S+) af = (\S+) Vframe = (\S+) Vdrop = (\S+) Urel = (\S+) liquidMass = (\S+)', txt, re.M), float)
n = min(len(t), len(rows)); t = t[:n]; rows = rows[:n]
m = rows[0, 6]; R = (3*4*m/(4*np.pi*P['rhoL']))**(1/3)   # quarter domain
d = 2*R; U = P['hold']['Uair']
rhoG = P['p']*P['WG']*1e-3/(8.314462618*P['TG']); mu = P['muG']
def rhs(_, v):
    ur = U - v[0]; Re = rhoG*abs(ur)*d/mu
    CD = 24/max(Re, 1e-12)*(1 + 0.15*Re**0.687)
    return [0.75*rhoG/P['rhoL']*CD/d*abs(ur)*ur]
s = solve_ivp(rhs, (0, t[-1]), [0], t_eval=t, rtol=1e-9, atol=1e-12)
Vref = s.y[0]
V = rows[:, 4]
out = dict(t=t[::50].tolist(), V=V[::50].tolist(), Vref=Vref[::50].tolist(), x=rows[::50, 0].tolist(), R=R, rhoG=rhoG, U=U)
json.dump(out, open(os.path.join(c, 'frame.json'), 'w'))
for tt in [1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3]:
    if tt <= t[-1]:
        i = np.searchsorted(t, tt)
        print(f't={tt*1e3:.1f} ms  Vdrop {V[i]:.4f}  SN-ODE {Vref[i]:.4f}  Urel ratio {(U-V[i])/(U-Vref[i]):.4f}  x {rows[i,0]*1e6:.2f} um')
print(f'R {R*1e6:.2f} um  rhoG {rhoG:.3f}  Re0 {rhoG*U*d/mu:.2f}')

# Same ODE with added mass (0.5) and the Basset history force for an
# impulsively started stream (Maxey-Riley), explicit history integral
def mr(tend, N=20000):
    dt = tend/N; ts = np.arange(N+1)*dt; v = np.zeros(N+1); a = np.zeros(N+1)
    mp = P['rhoL']*4/3*np.pi*R**3; mf = rhoG*4/3*np.pi*R**3
    KB = 6*R**2*np.sqrt(np.pi*rhoG*mu)
    for k in range(N):
        ur = U - v[k]; Re = rhoG*abs(ur)*d/mu
        Fd = 3*np.pi*mu*d*(1 + 0.15*Re**0.687)*ur
        # history: initial jump U at t=0 plus integral of dur/dt = -a
        tk = ts[k] + 0.5*dt
        hist = U/np.sqrt(tk) + sum(-a[j]*dt/np.sqrt(tk - ts[j] - 0.5*dt + 1e-30) for j in range(max(0, k-2000), k)) if k else U/np.sqrt(tk)
        a[k] = (Fd + KB*hist)/(mp + 0.5*mf)
        v[k+1] = v[k] + a[k]*dt
    return ts, v
if len(sys.argv) > 2:
    ts, vb = mr(t[-1], int(sys.argv[2]))
    Vb = np.interp(t, ts, vb)
    for tt in [1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 3e-3, 4e-3, 5e-3]:
        if tt <= t[-1]:
            i = np.searchsorted(t, tt)
            print(f't={tt*1e3:.1f} ms  Vdrop {V[i]:.4f}  SN+Basset {Vb[i]:.4f}')
    out['Vbasset'] = Vb[::50].tolist(); json.dump(out, open(os.path.join(c, 'frame.json'), 'w'))
