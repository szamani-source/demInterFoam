#!/usr/bin/env python3
"""Mesh convergence of the Sherwood number of a drop held in a hot stream
(stream3D cases at several cells per radius): Sh in a time window from the
evaporation log, Richardson extrapolation with the observed order, and a plot
against Ranz-Marshall and Abramzon-Sirignano.
Usage: sherwood_convergence.py <out.png> <out.json> <tEnd of window> <case> ...
(each case needs 0/V from postProcess -func writeCellVolumes)"""
import sys, os, json
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from stream_analysis import load, correlations
from foamio import read_field, field
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt

png, js, tw = sys.argv[1], sys.argv[2], sys.argv[3]
rows = []
for c in sys.argv[4:]:
    P = json.load(open(os.path.join(c, 'params.json'))); t, ev, hd = load(c)
    V = read_field(os.path.join(c, '0', 'V'))
    tf = float(tw); k = (t > tf - 2e-4) & (t <= tf)
    Vq = ev[k, 1].mean(); R = (3*4*Vq/(4*np.pi))**(1/3); m = 4*ev[k, 0].mean()
    a = field(c, tw, 'alpha.water', len(V)); T = field(c, tw, 'T', len(V)); l = a > 0.5
    Tl = np.sum((a*V*T)[l])/np.sum((a*V)[l]); cr = correlations(P, Tl, R)
    rows.append(dict(case=os.path.basename(c), cpr=P['cpr'], cells=len(V), Sh=m/(cr['m_still']/2),
                     T_drop_C=Tl - 273.15, Re=cr['Re'], Sc=cr['Sc'], Sh_RM=cr['Sh_RM'], Sh_AS=cr['Sh_AS']))
rows.sort(key=lambda r: r['cpr'])
h = np.array([1/r['cpr'] for r in rows]); S = np.array([r['Sh'] for r in rows])
out = dict(window_end=tf, rows=rows)
if len(rows) >= 3:
    f = lambda p: (S[-3] - S[-2])/(h[-3]**p - h[-2]**p) - (S[-2] - S[-1])/(h[-2]**p - h[-1]**p)
    p = brentq(f, 0.1, 5); C = (S[-2] - S[-1])/(h[-2]**p - h[-1]**p); Sinf = S[-1] - C*h[-1]**p
    out.update(order=p, Sh_extrapolated=Sinf, finest_error=S[-1]/Sinf - 1,
               vs_RM=rows[-1]['Sh_RM']/Sinf - 1, vs_AS=rows[-1]['Sh_AS']/Sinf - 1)
json.dump(out, open(js, 'w'), indent=1)
print(json.dumps(out, indent=1))
fig, ax = plt.subplots(figsize=(6, 4.2))
ax.plot(h, S, 'o-', color='#257de0', lw=2, ms=7, label='solver (5, 8, 12 cells per radius)')
if 'Sh_extrapolated' in out:
    hh = np.linspace(0, h[0], 50)
    ax.plot(hh, Sinf + C*hh**p, '--', color='#257de0', lw=1, label='Richardson fit, order %.2f' % p)
    ax.plot([0], [Sinf], 's', color='#257de0', ms=7)
    ax.annotate('extrapolated %.2f' % Sinf, (0, Sinf), textcoords='offset points', xytext=(8, -12), fontsize=9)
ax.axhline(rows[-1]['Sh_RM'], color='#f47230', lw=1.5, label='Ranz-Marshall %.2f' % rows[-1]['Sh_RM'])
ax.axhline(rows[-1]['Sh_AS'], color='#00b894', lw=1.5, label='Abramzon-Sirignano / Clift %.2f' % rows[-1]['Sh_AS'])
ax.set_xlabel('cell size / drop radius'); ax.set_ylabel('Sherwood number')
ax.set_title('50 um water drop held in 150 C air at 5 m/s (Re %.1f)' % rows[-1]['Re'], fontsize=10)
ax.set_xlim(-0.01, h[0]*1.08); ax.legend(fontsize=8, frameon=False)
ax.spines[['top', 'right']].set_visible(False)
fig.tight_layout(); fig.savefig(png, dpi=150)
