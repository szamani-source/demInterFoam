import sys, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
runs=[('E4c_contact','d/h = 6 (2.5 mm cells), with DEM wall contact','#257de0'),('E4f','d/h = 9 (1.67 mm cells), no wall contact model','#f47230')]
base='/root/dem/cases/runs'; out=sys.argv[1]
fig,ax=plt.subplots(1,2,figsize=(11,4.2))
res={}
for n,lab,c in runs:
    try: a=np.loadtxt(f'{base}/{n}/postProcessing/resolvedCoupling/particles.dat')
    except Exception: continue
    t,z,w=a[:,0],a[:,5],a[:,8]
    k=z>0.0074; t,z,w=t[k],z[k],w[k]
    ax[0].plot(t,(z-0.0075)*1000,color=c,lw=2,label=lab); ax[1].plot(t,-w,color=c,lw=2,label=lab)
    res[n]=float(-w.min())
for a_ in ax:
    a_.grid(color='#e6e6e6'); a_.spines[['top','right']].set_visible(False); a_.set_xlabel('Time [s]')
ax[1].axhline(0.128,color='#666666',ls='--',lw=1); ax[1].text(0.02,0.131,'u∞ = 0.128 m/s (ten Cate et al. 2002, E4)',color='#666666',fontsize=8)
ax[0].set_ylabel('Gap between sphere and bottom [mm]'); ax[1].set_ylabel('Settling velocity [m/s]')
ax[0].legend(frameon=False,fontsize=9)
fig.suptitle('demInterFoam: 15 mm sphere settling in silicone oil (ten Cate E4, Re ≈ 32)',x=0.01,ha='left')
fig.tight_layout(); fig.savefig(out,dpi=150); print(res)
