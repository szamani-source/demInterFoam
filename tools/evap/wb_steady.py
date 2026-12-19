#!/usr/bin/env python3
"""Wet-bulb drop (drop3D octant) run long: liquid temperature from the written
fields and evaporation rate from the solver logs (several logs of a restarted
run are merged by time), against the quasi-steady wet-bulb temperature and
rate. Usage: wb_steady.py <case> <out.png> <out.json> <log> [<log> ...]
(the case needs V.npy: cell volumes of the octant mesh)"""
import sys, os, re, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times
from wetbulb import wetbulb, Ysat
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

c, png, js = sys.argv[1:4]
P = json.load(open(os.path.join(c, 'params.json')))
V = np.load(os.path.join(c, 'V.npy'))
rhoD = P['p']*P['WG']/(8314.46*298.15)*P['evap']['D0']
Ts, Ys, BM = wetbulb(P['TG'], P['Yinf'], rhoD, P['kG'], P['cpG'])
Rinf = 1.2407*P['L']
T, M, VL = [], [], []
for f in sys.argv[4:]:
    txt = open(os.path.join(c, f)).read()
    t = [float(x) for x in re.findall(r'^Time = (\S+)', txt, re.M)]
    ev = re.findall(r'^Evaporation: mDot = (\S+) kg/s  liquid volume = (\S+)', txt, re.M)
    n = min(len(t), len(ev))
    T += t[:n]; M += [float(e[0]) for e in ev[:n]]; VL += [float(e[1]) for e in ev[:n]]
T, M, VL = map(np.array, (T, M, VL))
o = np.argsort(T, kind='stable'); T, M, VL = T[o], 8*M[o], 8*VL[o]
# drop duplicated restart windows: keep the last copy of each time
keep = np.r_[np.diff(T) > 0, True]; T, M, VL = T[keep], M[keep], VL[keep]
R = (3*VL/(4*np.pi))**(1/3)
mwb = 4*np.pi*rhoD*np.log(1 + BM)/(1/R - 1/Rinf)
# 0.5 ms bins
edges = np.arange(0, T[-1] + 5e-4, 5e-4)
tb = 0.5*(edges[1:] + edges[:-1])
mb = np.array([M[(T >= a) & (T < b)].mean() if np.any((T >= a) & (T < b)) else np.nan for a, b in zip(edges[:-1], edges[1:])])
wb = np.array([mwb[(T >= a) & (T < b)].mean() if np.any((T >= a) & (T < b)) else np.nan for a, b in zip(edges[:-1], edges[1:])])
rows = []
for tt in times(c)[1:]:
    a = field(c, tt, 'alpha.water', len(V)); Tf = field(c, tt, 'T', len(V))
    liq = a > 0.5
    rows.append((float(tt), float(np.sum((a*V*Tf)[liq])/np.sum((a*V)[liq]) - 273.15)))
rows = np.array(rows)
late = rows[:, 0] >= 0.03
out = dict(Ts_theory_C=Ts - 273.15, T_rows=rows.tolist(),
           T_mean_late_C=float(rows[late, 1].mean()) if late.any() else None,
           T_min_late_C=float(rows[late, 1].min()) if late.any() else None,
           T_max_late_C=float(rows[late, 1].max()) if late.any() else None,
           mdot_over_wetbulb_late=float(np.nanmean((mb/wb)[tb >= 0.03])),
           R_end_um=float(R[-1]*1e6), t_end_ms=float(T[-1]*1e3))
json.dump(out, open(js, 'w'), indent=1)
print({k: v for k, v in out.items() if k != 'T_rows'})
fig, ax = plt.subplots(2, 1, figsize=(7, 6), sharex=True)
ax[0].plot(rows[:, 0]*1e3, rows[:, 1], 'o-', color='#257de0', ms=4, lw=1.5, label='solver, mean liquid temperature')
ax[0].axhline(Ts - 273.15, color='#f47230', lw=1.5, label='quasi-steady wet bulb %.2f C' % (Ts - 273.15))
ax[0].set_ylabel('drop temperature (C)'); ax[0].legend(fontsize=8, frameon=False)
ax[1].plot(tb*1e3, mb/wb, '-', color='#257de0', lw=1.5, label='solver rate / wet-bulb rate (0.5 ms means)')
ax[1].axhline(1, color='#f47230', lw=1.5)
ax[1].set_ylabel('evaporation rate / theory'); ax[1].set_xlabel('time (ms)')
ax[1].set_ylim(0.6, 1.4); ax[1].legend(fontsize=8, frameon=False)
ax[0].set_title('50 um water drop in dry air at 150 C, 5 cells per radius', fontsize=10)
for s in ax: s.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(png, dpi=150)
