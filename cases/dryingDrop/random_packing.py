import numpy as np, sys
from scipy.spatial import cKDTree
def pack(N, phi, seed=0, tol=2e-3, it=20000):
    rng=np.random.default_rng(seed); d=1.0
    L=(N*np.pi/6/phi)**(1/3)
    x=rng.uniform(0,L,(N,3))
    for k in range(it):
        t=cKDTree(x,boxsize=L); p=t.query_pairs(d,output_type='ndarray')
        if len(p)==0: break
        v=x[p[:,1]]-x[p[:,0]]; v-=L*np.round(v/L)
        r=np.linalg.norm(v,axis=1); ov=d-r
        if ov.max()<tol*d: break
        u=v/np.maximum(r,1e-12)[:,None]*(0.5*ov*1.02)[:,None]
        dx=np.zeros_like(x); np.add.at(dx,p[:,0],-u); np.add.at(dx,p[:,1],u)
        x=(x+dx)%L
    return x,L,k,ov.max() if len(p) else 0
if __name__=="__main__":
    for phi in (0.58,0.62,0.64):
        x,L,k,o=pack(8000,phi)
        print(phi,k,o); np.save("/home/user/scratch/rcp_%g.npy"%phi,np.c_[x,np.full(len(x),L)])
