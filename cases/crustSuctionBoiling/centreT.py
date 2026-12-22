import sys, os, numpy as np
sys.path.insert(0,'/home/user/deminterfoam/tools/evap')
from foamio import read_field, times
# usage: centreT.py <case> [postDir]  -> writes postProcessing/dropProbes/0/T (time, T at the cell nearest the origin)
c=sys.argv[1]; pd=sys.argv[2] if len(sys.argv)>2 else c+'/post'
C=read_field(pd+'/C'); i=np.argmin(np.linalg.norm(C,axis=1))
rows=[]
for t in times(c):
    try: T=read_field(c+'/'+t+'/T')
    except Exception: continue
    rows.append((float(t), T[i] if not isinstance(T,tuple) else T[1]))
os.makedirs(c+'/postProcessing/dropProbes/0',exist_ok=True)
np.savetxt(c+'/postProcessing/dropProbes/0/T',np.array(rows))
print(c,len(rows),rows[-1])
