import re,sys,numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
base=sys.argv[1]; out=sys.argv[2]; times=['0.02','0.04','0.1']
def rd(f,vec):
    s=open(f).read(); i=s.index('internalField'); n=int(re.search(r'nonuniform List<\w+>\s*\n?(\d+)',s[i:]).group(1))
    body=s[i:].split('(',1)[1]
    if vec: return np.array(re.findall(r'\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)',body)[:n],float)
    return np.array(body.split(')')[0].split(),float)[:n]
C=rd(f'{base}/0.02/C',1)
fig,axs=plt.subplots(1,3,figsize=(10,4.6),sharey=True)
for ax,t in zip(axs,times):
    a=rd(f'{base}/{t}/alpha.water',0); U=rd(f'{base}/{t}/U',1)
    pos=open(f'{base}/{t}/lagrangian/kinematicCloud/positions').read()
    p=np.array(re.findall(r'\(([-\d.eE+]+) ([-\d.eE+]+) ([-\d.eE+]+)\)',pos)[0],float)
    yp=np.unique(np.round(C[:,1],6)); ysel=yp[np.argmin(abs(yp-p[1]))]
    k=np.isclose(C[:,1],ysel)
    xs=np.unique(np.round(C[k,0],6)); zs=np.unique(np.round(C[k,2],6))
    A=np.zeros((len(zs),len(xs))); W=np.zeros_like(A)
    for c,av,u in zip(C[k],a[k],U[k]):
        A[np.searchsorted(zs,round(c[2],6)),np.searchsorted(xs,round(c[0],6))]=av
        W[np.searchsorted(zs,round(c[2],6)),np.searchsorted(xs,round(c[0],6))]=u[2]
    dx=xs[1]-xs[0]
    ax.imshow(A,origin='lower',extent=(xs[0]-dx/2,xs[-1]+dx/2,zs[0]-dx/2,zs[-1]+dx/2),cmap='Blues',vmin=0,vmax=1.6,aspect='equal')
    ax.contour(xs,zs,A,[0.5],colors='#191919',linewidths=1.2)
    ax.add_patch(plt.Circle((p[0],p[2]),0.0025,color='#f47230',zorder=5))
    ax.set_title(f't = {t} s   (sphere depth {0.25-p[2]:.3f} m)',fontsize=9.5,loc='left')
    ax.set_xlabel('x [m]'); ax.set_ylim(0.05,0.3)
axs[0].set_ylabel('z [m]')
fig.suptitle('8 m/s release, MPPICInterFoam: water (blue), α=0.5 contour (black), sphere (orange, to scale).\nThe free surface stays flat: no splash, no air cavity — the point particle does not displace the interface.',x=0.01,ha='left',fontsize=10)
fig.tight_layout(rect=(0,0,1,0.9)); fig.savefig(out,dpi=160)
