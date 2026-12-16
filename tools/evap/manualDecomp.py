#!/usr/bin/env python3
"""Write constant/cellDecomposition for 'manual' decomposition.
decomp 'manualX <x0>'      : 2 procs split at x = x0
decomp 'manualXY <x0> <y0>': 4 procs split at x = x0 and y = y0"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import read_field
case = sys.argv[1]
P = json.load(open(os.path.join(case, 'params.json')))
C = read_field(os.path.join(case, '0', 'C'))
parts = P['decomp'].split()
if parts[0] == 'manualX':
    proc = (C[:, 0] > float(parts[1])).astype(int)
else:
    proc = (C[:, 0] > float(parts[1])).astype(int) + 2*(C[:, 1] > float(parts[2])).astype(int)
[os.remove(os.path.join(case, '0', f)) for f in ('C', 'Cx', 'Cy', 'Cz') if os.path.exists(os.path.join(case, '0', f))]
body = 'FoamFile { version 2.0; format ascii; class labelList; object cellDecomposition; }\n%d\n(\n%s\n)\n' % (
    len(proc), '\n'.join(str(p) for p in proc))
open(os.path.join(case, 'constant', 'cellDecomposition'), 'w').write(body)
print('manualDecomp:', np.bincount(proc))
