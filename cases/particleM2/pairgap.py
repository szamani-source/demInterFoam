#!/usr/bin/env python3
"""Gap between the two particles of a pair case vs time. Usage: pairgap.py <case>..."""
import numpy as np, sys, json, os
for c in sys.argv[1:]:
    P = json.load(open(os.path.join(c, 'params.json')))
    d = np.loadtxt(os.path.join(c, 'postProcessing/resolvedCoupling/particles.dat'))
    t = np.unique(d[:, 0]); g = []
    for ti in t:
        x = d[d[:, 0] == ti][:, 3:6]
        g.append(np.linalg.norm(x[1] - x[0]) - P['d'] if len(x) == 2 else np.nan)
    g = np.array(g)
    sel = np.linspace(0, len(t) - 1, 9).astype(int)
    print(os.path.basename(c), ' '.join('%.2fms:%.2fnm' % (t[i]*1e3, g[i]*1e9) for i in sel))
