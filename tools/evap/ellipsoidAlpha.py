#!/usr/bin/env python3
"""Replace 0/alpha.water by a volume-preserving prolate spheroid
(semi-axis a = R(1+eps) along x, b = R/sqrt(1+eps)) for the Lamb oscillation
test (or, with "periodic", a sphere/spheroid at (xd,0,0) wrapped
through the faces of the pbox3D periodic box). Needs 0/C (postProcess -func writeCellCentres) and a uniform core of
cell size h = R/cpr around the drop. Volume fractions by 10^3 subsampling."""
import sys, os, json, re, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from foamio import read_field
case, eps = sys.argv[1], float(sys.argv[2])
P = json.load(open(os.path.join(case, 'params.json')))
R = P['R']; h = R/P['cpr']
periodic = 'Lb' in P and len(sys.argv) > 3 and sys.argv[3] == 'periodic'
xd = P.get('xd', 0.0) if periodic else 0.0
if periodic:
    h = P['Lb']/P['nb']
a = R*(1 + eps); b = R/np.sqrt(1 + eps)
C = read_field(os.path.join(case, '0', 'C')).copy()
C[:, 0] -= xd
if periodic:   # minimum image about the drop centre
    C -= P['Lb']*np.round(C/P['Lb'])
al = np.zeros(len(C))
s = (np.arange(10) + 0.5)/10 - 0.5
X, Y, Z = np.meshgrid(s, s, s, indexing='ij'); X = X.ravel()*h; Y = Y.ravel()*h; Z = Z.ravel()*h
near = np.where((np.abs(C[:, 0]) < a + h) & (np.abs(C[:, 1]) < b + h) & (np.abs(C[:, 2]) < b + h))[0]
for i in near:
    x, y, z = C[i]
    al[i] = np.mean(((x + X)/a)**2 + ((y + Y)/b)**2 + ((z + Z)/b)**2 <= 1)
f = os.path.join(case, '0', 'alpha.water')
txt = open(f).read()
body = 'internalField nonuniform List<scalar>\n%d\n(\n%s\n)\n;' % (len(al), '\n'.join('%.10g' % v for v in al))
txt = re.sub(r'internalField\s+[^;]*;', lambda m: body, txt, count=1)
open(f, 'w').write(txt)
print('ellipsoid: a/R', 1 + eps, 'liquid volume (octant)', (al*h**3).sum(), 'exact', np.pi/6*a*b*b)
