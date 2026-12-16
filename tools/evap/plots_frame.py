#!/usr/bin/env python3
"""Figures for the surface-tension port and the moving-frame drop:
  L1_lamb_oscillation.png   shape oscillation vs Lamb (lamb_results.json)
  F1_moving_frame.png       drop velocity in the moving frame vs Schiller-Naumann
  F2_frame_fields.png       velocity around the drop with the PLIC interface
Usage: plots_frame.py RUNS OUT"""
import sys, os, json, glob, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import field, times, read_field
RUNS, OUT = sys.argv[1], sys.argv[2]
C1, C2, C3, C4 = '#257de0', '#f47230', '#00b894', '#8a5cd6'
REF = '#3a3a3a'
plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': '#e6e6e6', 'grid.linewidth': 0.6,
                     'axes.edgecolor': '#9c9c9c', 'lines.linewidth': 1.8, 'savefig.dpi': 150})
run = lambda c: os.path.join(RUNS, c)

# ---- L1 Lamb
f = os.path.join(RUNS, 'lamb_results.json')
if os.path.exists(f):
    L = json.load(open(f))
    fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), sharey=True)
    ref = L['lamb_s0c12']
    t = np.linspace(0, 150e-6, 600); A0 = ref['D'][0]
    th = A0*np.exp(-t/ref['tauLamb'])*np.cos(ref['omegaLamb']*t)
    for axi, cases, ttl in [
        (ax[0], [('lamb_stock', 'stock compressibleInterFoam', C2), ('lamb_csf', 'paraboloid curvature + CSF', C4),
                 ('lamb_pot', 'paraboloid + potential, smoothed', '#9c9c9c')], 'Earlier options (8 cells/R)'),
        (ax[1], [('lamb_s0', 'paraboloid + potential, 8 cells/R', C1), ('lamb_s0c12', 'same, 12 cells/R', C3),
                 ('lamb_p4', '8 cells/R on 4 processors', C2)], 'evapInterFoam default')]:
        axi.plot(t*1e6, th, color=REF, lw=1.2, ls='--', label='Lamb + viscous decay (theory)')
        for c, lab, col in cases:
            if c in L:
                ls = ':' if c == 'lamb_p4' else '-'
                axi.plot(np.array(L[c]['t'])*1e6, L[c]['D'], color=col, ls=ls, label=lab)
        axi.set_title(ttl, loc='left'); axi.set_xlabel('time (µs)'); axi.legend(frameon=False, fontsize=8)
    ax[0].set_ylabel('(a − b)/R')
    fig.suptitle('50 µm water drop released as a spheroid in air: n = 2 shape oscillation', x=0.01, ha='left')
    fig.tight_layout(); fig.savefig(OUT + '/L1_lamb_oscillation.png'); plt.close(fig)

# ---- F1 moving frame
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
done = False
for c, lab, col in [('frame_iso', 'old surface tension (stock curvature)', C2), ('frame_st', 'ported surface tension', C1)]:
    fj = run(c) + '/frame.json'
    if not os.path.exists(fj):
        continue
    d = json.load(open(fj)); done = True
    t = np.array(d['t'])*1e3
    ax[0].plot(t, d['V'], color=col, label=lab)
    ax[1].plot(t, np.array(d['x'])*1e6, color=col, label=lab)
    if c == 'frame_iso':
        ax[0].plot(t, d['Vref'], color=REF, ls='--', lw=1.2, label='Schiller–Naumann (quasi-steady)')
        if 'Vbasset' in d:
            ax[0].plot(t, d['Vbasset'], color=REF, ls=':', lw=1.2, label='+ added mass + history force')
if done:
    ax[0].set_xlabel('time (ms)'); ax[0].set_ylabel('drop velocity in the lab (m/s)')
    ax[0].set_title('50 µm drop released into 5 m/s air', loc='left'); ax[0].legend(frameon=False, fontsize=8)
    ax[1].set_xlabel('time (ms)'); ax[1].set_ylabel('drop centre offset in the frame (µm)')
    ax[1].set_title('Drop stays centred (domain follows it)', loc='left')
    fig.tight_layout(); fig.savefig(OUT + '/F1_moving_frame.png')
plt.close(fig)

# ---- M4 fields + PLIC interface (symmetry plane z = 0 of the quarter domain)
def plic_trace(objfile, z0):
    V, segs = [], []
    for line in open(objfile):
        if line.startswith('v '):
            V.append([float(x) for x in line.split()[1:4]])
        elif line.startswith('f '):
            idx = [int(x.split('/')[0]) - 1 for x in line.split()[1:]]
            P = np.array([V[i] for i in idx]); pts = []
            for k in range(len(P)):
                a, b = P[k], P[(k + 1) % len(P)]
                if (a[2] - z0)*(b[2] - z0) < 0:
                    s = (z0 - a[2])/(b[2] - a[2]); pts.append(a + s*(b - a))
            if len(pts) == 2:
                segs.append([pts[0][:2], pts[1][:2]])
    return np.array(segs)

case = sys.argv[3] if len(sys.argv) > 3 else 'frame_st'
if os.path.isdir(run(case)):
    tl = [t for t in times(run(case)) if float(t) > 0][-1]
    objs = sorted(glob.glob(run(case) + '/isoFaces/*.obj'))
    Cc = read_field(run(case) + '/0/C') if os.path.exists(run(case) + '/0/C') else None
    if objs and Cc is not None:
        n = len(Cc)
        zmin = np.min(Cc[:, 2]); sel = Cc[:, 2] < zmin + 1e-12
        T = field(run(case), tl, 'T', n)[sel] - 273.15
        U = field(run(case), tl, 'U', n)[sel]
        x = Cc[sel, 0]*1e6; y = Cc[sel, 1]*1e6
        win = (x > -80) & (x < 200) & (y < 90)
        segs = plic_trace(objs[-1], 1e-12)*1e6
        fig, ax = plt.subplots(figsize=(9, 3.4))
        sp = np.hypot(U[win, 0], U[win, 1])
        tc = ax.tricontourf(x[win], y[win], sp, 40, cmap='viridis')
        fig.colorbar(tc, ax=ax, label='|U| in the drop frame (m/s)')
        ax.add_collection(LineCollection(segs, colors='white', linewidths=2))
        ax.set_aspect('equal'); ax.grid(False); ax.set_xlim(-80, 200); ax.set_ylim(0, 90)
        ax.set_xlabel('x (µm), air flows left to right'); ax.set_ylabel('r (µm)')
        ax.set_title(f'Drop in the moving frame, t = {float(tl)*1e3:.2f} ms; white = PLIC interface', loc='left')
        fig.tight_layout(); fig.savefig(OUT + '/F2_frame_fields.png'); plt.close(fig)
print('plots done')
