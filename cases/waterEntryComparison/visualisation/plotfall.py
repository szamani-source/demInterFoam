import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
R='/root/dem/cases/runs/'
bfz=np.array([3.5,1.885,0.153,-1.665,-3.530,-5.437,-7.381,-9.347,-11.325,-13.317,-15.326,-17.354,-19.401])
bfv=np.array([0.3,0.339,0.356,0.3695,0.377,0.3857,0.3914,0.3945,0.3969,0.400,0.4036,0.4075,0.4114])
def ib(c,lev=20.0):
    a=np.loadtxt(R+c+'/postProcessing/resolvedCoupling/particles.dat'); a=a[np.argsort(a[:,0])]
    a=a[a[:,0]<=0.04]; return a[:,5]*1e3-lev, -a[:,8]
S=[('Resolved, no contact-line pull','fallW_ncl','#257de0'),
   ('Resolved, with contact-line pull','fallW_cl','#f47230'),
   ('Unresolved, 2.5 mm cells','fallUw_16','#00b894')]
fig,ax=plt.subplots(figsize=(8,4.8),dpi=200)
ax.plot(-bfz[bfz>-12.5],bfv[bfz>-12.5],color='#191919',lw=2,ls=(0,(4,3)),label='Body-fitted reference')
for name,c,col in S:
    z,v=ib(c); m=z>-12.5
    ax.plot(-z[m],v[m],color=col,lw=2,label=name)
ax.axvline(0,color='#666666',lw=1,ls=':'); ax.text(0.15,0.297,'water surface',color='#666666',fontsize=8)
ax.axvline(-2.5,color='#cccccc',lw=1,ls=':'); ax.text(-2.35,0.297,'contact',color='#666666',fontsize=8)
ax.set_xlabel('Depth of sphere centre below the surface (mm)',color='#191919')
ax.set_ylabel('Fall speed (m/s)',color='#191919')
ax.set_title('5 mm glass sphere entering water at 0.3 m/s (real water)',color='#191919',fontsize=11,loc='left')
for s in ['top','right']: ax.spines[s].set_visible(False)
for s in ['left','bottom']: ax.spines[s].set_color('#999999')
ax.tick_params(colors='#666666'); ax.grid(axis='y',color='#eeeeee',lw=0.8)
ax.set_xlim(-3.6,11.8); ax.set_ylim(0.29,0.44)
ax.legend(frameon=False,fontsize=8.5,loc='lower right',labelcolor='#191919')
fig.tight_layout(); fig.savefig('/mnt/project-files/plots/fall_speed_resolved_vs_unresolved.png')
