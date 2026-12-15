#!/usr/bin/env python3
"""Verification figures for evapInterFoam (static PNGs)."""
import sys, os, json, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times
RUNS = sys.argv[1]; OUT = sys.argv[2]
os.makedirs(OUT, exist_ok=True)
C1, C2, C3 = '#257de0', '#f47230', '#00b894'   # validated categorical slots 1-3
REF = '#3a3a3a'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6,
                     'axes.edgecolor': '#9c9c9c', 'lines.linewidth': 2, 'savefig.dpi': 150})

def run(c): return os.path.join(RUNS, c)

# ---- 1. two-layer conduction
from slab_analysis import analytic
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
P = json.load(open(run('slab_cons') + '/params.json'))
n = P['n']; h = (P['x1'] - P['x0'])/n; x = P['x0'] + h*(np.arange(n) + 0.5)
Ta, Ti = analytic(x, 0.1, P, 0.0)
for a in ax:
    a.plot(x*1e3, Ta, color=REF, lw=1.2, ls='--', label='Exact')
    a.plot(x*1e3, field(run('slab_cons'), '0.1', 'T', n), color=C1, label='evapInterFoam')
    a.plot(x*1e3, field(run('slab_orig'), '0.1', 'T', n), color=C2, label='Stock compressibleInterFoam')
    a.axvline(0, color='#9c9c9c', lw=0.8)
    a.set_xlabel('x (mm), water left of 0, air right'); a.set_ylabel('T (K)')
ax[0].set_xlim(-0.6, 4); ax[0].legend(frameon=False, loc='lower right')
ax[0].set_title('Water/air contact, t = 0.1 s', loc='left')
ax[1].set_xlim(-0.4, 0.1); ax[1].set_ylim(299.8, 302.5)
ax[1].set_title('Zoom: liquid side', loc='left')
fig.tight_layout(); fig.savefig(OUT + '/T1_two_layer_conduction.png'); plt.close(fig)

# ---- 2. drop heating
from ref1d import solve
fig, ax = plt.subplots(figsize=(6, 3.8))
data = {}
for c in ['drop_heat5', 'drop_heat10', 'drop_heat5_orig']:
    if not os.path.isdir(run(c)): continue
    V = np.load(run('drop_heat5' if '5' in c else c) + '/V.npy')
    ts = [t for t in times(run(c)) if float(t) > 0]
    rows = []
    for t in ts:
        a = field(run(c), t, 'alpha.water', len(V)); T = field(run(c), t, 'T', len(V))
        rows.append((float(t), np.sum(a*V*T)/np.sum(a*V), 8*np.sum(a*V)))
    data[c] = np.array(rows)
P = json.load(open(run('drop_heat5') + '/params.json'))
R = (3*data['drop_heat5'][0, 2]/(4*np.pi))**(1/3)
tt = np.linspace(0.001, 0.04, 40)
ref = solve(P, 'spherical', R, 1.2407*P['L'] - R, list(tt), nl=100, ng=1500, dt=2e-6, stretch=200)
Tr = []
for (t, c_, T, f) in ref:
    Vl = 4/3*np.pi*(f[1:101]**3 - f[:100]**3); Tr.append(np.sum(Vl*T[:100])/np.sum(Vl))
ax.plot(np.concatenate([[0], tt])*1e3, np.concatenate([[P['TL']], Tr]), color=REF, lw=1.2, ls='--', label='1D reference')
lab = {'drop_heat5': ('evapInterFoam, 5 cells/R', C1, 'o'), 'drop_heat10': ('evapInterFoam, 10 cells/R', C3, 's'),
       'drop_heat5_orig': ('Stock compressibleInterFoam, 5 cells/R', C2, '^')}
for c, d in data.items():
    l, col, mk = lab[c]
    ax.plot(d[:, 0]*1e3, d[:, 1], color=col, marker=mk, ms=(10 if c == 'drop_heat5' else 6), lw=0, label=l, mec='white', mew=1)
ax.set_xlabel('t (ms)'); ax.set_ylabel('Mean drop temperature (K)')
ax.set_title('50 µm water drop in 400 K air (ideal gas)', loc='left')
ax.legend(frameon=False, loc='lower right'); fig.tight_layout()
fig.savefig(OUT + '/T2_drop_heating.png'); plt.close(fig)

# ---- 3. Stefan tube
from stefan_analysis import series, theory
fig, ax = plt.subplots(figsize=(6, 3.8))
for c, col, l in [('stefan_HardtWondra_n110', C1, 'h = 10 µm'), ('stefan_HardtWondra_n220', C2, 'h = 5 µm'),
                  ('stefan_HardtWondra_n440', C3, 'h = 2.5 µm')]:
    P, t, ev = series(run(c)); mth, Ys = theory(P, ev[:, 1])
    k = (t > 0.01) & (ev[:, 0] > 0)
    ax.plot(t[k]*1e3, ev[k, 0]/1e-8, color=col, label=l)
ax.plot(t[k]*1e3, mth[k]/1e-8, color=REF, lw=1.2, ls='--', label='Theory, ρD/L ln[(1−Y∞)/(1−Ys)]')
ax.set_ylim(0.017, 0.022); ax.set_xlabel('t (ms)'); ax.set_ylabel("Evaporation flux (kg/m²/s)")
ax.set_title('Stefan tube, Ys = 0.5, isothermal', loc='left'); ax.legend(frameon=False)
fig.tight_layout(); fig.savefig(OUT + '/M1_stefan_tube.png'); plt.close(fig)

# ---- 4. d2 law
from d2_analysis import analyse
from ref1d import evap_sphere
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for c, col, l, mk in [('d2b_HardtWondra_c5', C1, '5 cells/R', 'o'), ('d2b_HardtWondra_c8', C3, '8 cells/R', 's')]:
    if not os.path.isdir(run(c)): continue
    d = analyse(run(c)); P = d['P']
    tq = np.linspace(d['t'][-1]/15, d['t'][-1], 15)
    rr = evap_sphere(d['R'][0], 1.2407*P['L'], P['rhoG'], P['evap']['D0'], P['rhoL'], d['Ys'], P['Yinf'], list(tq), n=300, dt=5e-7)
    Rr = np.array([r[1] for r in rr]); mr = np.array([r[2] for r in rr])
    mf = np.array([np.mean(d['m'][(d['t'] > t - tq[0]/2) & (d['t'] <= t + tq[0]/2)]) for t in tq])
    ax[0].plot(d['t']*1e3, (2*d['R']*1e6)**2, color=col, label='evapInterFoam, ' + l)
    ax[0].plot(tq*1e3, (2*Rr*1e6)**2, color=col, marker=mk, ms=8, lw=0, mec='white', mew=1, label='1D reference, same R₀')
    ax[1].plot(tq*1e3, mf/mr, color=col, marker=mk, ms=8, lw=1, mec='white', mew=1, label=l)
ax[0].set_xlabel('t (ms)'); ax[0].set_ylabel('d² (µm²)'); ax[0].legend(frameon=False, fontsize=8)
ax[0].set_title('Isothermal drop, Ys = 0.3 (B = 0.43)', loc='left')
ax[1].axhline(1, color=REF, lw=1, ls='--'); ax[1].set_ylim(0.95, 1.05)
ax[1].set_xlabel('t (ms)'); ax[1].set_ylabel('Evaporation rate / reference'); ax[1].legend(frameon=False)
ax[1].set_title('Rate ratio', loc='left')
fig.tight_layout(); fig.savefig(OUT + '/M2_d2_law.png'); plt.close(fig)

# ---- 5. wet bulb
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for c, col, l, mk in [('wb150_c5', C1, '5 cells/R', 'o'), ('wb150_c8', C3, '8 cells/R', 's')]:
    f = run(c) + '/wb.json'
    if not os.path.exists(f): continue
    d = json.load(open(f)); r = np.array(d['rows'])
    ax[0].plot(r[:, 0]*1e3, r[:, 1], color=col, marker=mk, ms=8, mec='white', mew=1, label=l)
    ax[1].plot(r[:, 0]*1e3, r[:, 3], color=col, marker=mk, ms=8, mec='white', mew=1, label=l)
    Ts = d['Ts']
ax[0].axhline(Ts - 273.15, color=REF, lw=1.2, ls='--', label='Quasi-steady wet bulb')
ax[0].set_xlabel('t (ms)'); ax[0].set_ylabel('Drop temperature (°C)'); ax[0].legend(frameon=False)
ax[0].set_title('50 µm water drop in 150 °C dry air', loc='left')
ax[1].axhline(1, color=REF, lw=1.2, ls='--')
ax[1].set_xlabel('t (ms)'); ax[1].set_ylabel('Evaporation rate / quasi-steady theory'); ax[1].legend(frameon=False)
ax[1].set_title('Rate at the computed drop temperature', loc='left')
fig.tight_layout(); fig.savefig(OUT + '/M3_wet_bulb.png'); plt.close(fig)
print('done')
