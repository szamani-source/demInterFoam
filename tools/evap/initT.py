#!/usr/bin/env python3
"""Set T in each cell to the heat-capacity weighted mix of TL (liquid part)
and TG (gas part), so that the initial energy matches the sharp initial
condition exactly, also in cells cut by the interface."""
import sys, os, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import read_field
case = sys.argv[1]
P = json.load(open(os.path.join(case, 'params.json')))
a = read_field(os.path.join(case, '0', 'alpha.water'))
if isinstance(a, tuple):
    sys.exit(0)
rhoG = P['p']*P['WG']/(8314.46*P['TG']) if P['gasEoS'] == 'perfectGas' else P['rhoG']
cl = P['rhoL']*P['cpL']; cg = rhoG*P['cpG']
T = (a*cl*P['TL'] + (1 - a)*cg*P['TG'])/(a*cl + (1 - a)*cg)
f = os.path.join(case, '0', 'T')
s = open(f).read()
body = 'internalField nonuniform List<scalar>\n%d\n(\n%s\n)\n;' % (len(T), '\n'.join('%.10g' % v for v in T))
s = re.sub(r'internalField\s+[^;]*;', lambda m: body, s, count=1)
open(f, 'w').write(s)
print('initT: set', len(T), 'cells')
