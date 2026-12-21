import sys, numpy as np
sys.path.insert(0,'/home/user/deminterfoam/tools/evap')
from foamio import read_field, times
R=float(sys.argv[2]) if len(sys.argv)>2 else 0.96e-3
c=sys.argv[1]
C=read_field(c+'/post/C'); V=read_field(c+'/post/V'); r=np.linalg.norm(C,axis=1)
for t in times(c):
    try: a=read_field(c+'/'+t+'/alpha.water')
    except Exception: continue
    if isinstance(a,tuple): a=np.full(len(V),a[1])
    try:
        s=read_field(c+'/'+t+'/sCrust'); s=np.full(len(a),s[1]) if isinstance(s,tuple) else s
    except Exception: s=np.zeros_like(a)
    cr=s>0
    inner=(r<0.3*R)
    print('%s liq %.4g crust %.4g (%d cells, mean alpha %.3f) core %.4g  alpha(r<0.3R) min %.3f mean %.3f'%(t,(a*V).sum(),(a*V)[cr].sum(),cr.sum(),a[cr].mean() if cr.any() else 0,(a*V)[~cr&(r<R)].sum(),a[inner].min(),(a*V)[inner].sum()/V[inner].sum()))
