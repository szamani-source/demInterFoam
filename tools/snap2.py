import re,sys,os,numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
base=sys.argv[1]; out=sys.argv[2]; times=sys.argv[3].split(','); title=sys.argv[4]
def rd(f,vec):
    s=open(f).read(); i=s.index('internalField')
    m=re.search(r'nonuniform List<\w+>\s*\n?(\d+)',s[i:])
    if not m:
        v=re.search(r'uniform\s+([-\d.eE+]+)',s[i:]).group(1); return None
    n=int(m.group(1)); body=s[i:].split('(',1)[1]
    if vec: return np.array(re.findall(r'\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)',body)[:n],float)
    return np.array(body.split(')')[0].split(),float)[:n]
C=rd(f'{base}/{times[0]}/C',1)
P=np.loadtxt(f'{base}/postProcessing/resolvedCoupling/particles.dat')
fig,axs=plt.subplots(1,len(times),figsize=(2.6*len(times),5),sharey=True)
for ax,t in zip(np.atleast_1d(axs),times):
    a=rd(f'{base}/{t}/alpha.water',0); lam=rd(f'{base}/{t}/lambda',0)
    i=np.argmin(abs(P[:,0]-float(t))); p=P[i,3:6]
    ys=np.unique(np.round(C[:,1],7)); ysel=ys[np.argmin(abs(ys-p[1]))]
    k=np.isclose(C[:,1],ysel)
    xs=np.unique(np.round(C[k,0],7)); zs=np.unique(np.round(C[k,2],7))
    A=np.full((len(zs),len(xs)),np.nan); L=np.zeros_like(A)
    ix=np.searchsorted(xs,np.round(C[k,0],7)); iz=np.searchsorted(zs,np.round(C[k,2],7))
    A[iz,ix]=a[k]; 
    if lam is not None: L[iz,ix]=lam[k]
    dx=xs[1]-xs[0]; ext=(xs[0]-dx/2,xs[-1]+dx/2,zs[0]-dx/2,zs[-1]+dx/2)
    Aw=np.where(L>0.5,np.nan,A)
    ax.imshow(Aw,origin='lower',extent=ext,cmap='Blues',vmin=0,vmax=1.4,aspect='equal')
    ax.contour(xs,zs,Aw,[0.5],colors='#191919',linewidths=1)
    ax.add_patch(plt.Circle((p[0],p[2]),0.0025,color='#f47230',zorder=5))
    ax.set_title(f't = {float(t)*1000:.0f} ms',fontsize=9,loc='left'); ax.set_xlabel('x [m]')
np.atleast_1d(axs)[0].set_ylabel('z [m]')
fig.suptitle(title,x=0.01,ha='left',fontsize=10)
fig.tight_layout(rect=(0,0,1,0.93)); fig.savefig(out,dpi=150)
