import sys, os, json, numpy as np
sys.path.insert(0, os.path.expanduser('~/tools'))
from parse import parse
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

OUT = sys.argv[1] if len(sys.argv) > 1 else '/tmp/out'
os.makedirs(OUT, exist_ok=True)
RUNS = os.path.expanduser('~/cases/runs')
g=9.81; d=0.005; R=d/2; V=np.pi/6*d**3; A=np.pi*R**2
rp=2500.; rw=998.2; nuw=1.004e-6; ra=1.205; nua=1.516e-5; sig=0.0728
zs=0.25; z0=0.27; Cm=0.5; m=rp*V
VELS=[0.5,1,2,4,8]
COL=['#257de0','#f47230','#00b894','#f2a600','#ee7fac']
TXT='#191919'; TXT2='#666666'; GRID='#e6e6e6'
plt.rcParams.update({'font.size':10,'axes.edgecolor':TXT2,'axes.labelcolor':TXT,'xtick.color':TXT2,
  'ytick.color':TXT2,'axes.grid':True,'grid.color':GRID,'grid.linewidth':0.6,'axes.spines.top':False,
  'axes.spines.right':False,'lines.linewidth':2,'legend.frameon':False})

def CdAOB(Re): return 0.424 if Re>1000 else 24/Re*(1+Re**(2/3)/6)
def CdCG(Re): return 24/Re*(1+0.15*Re**0.687)+0.42/(1+42500*Re**-1.16)

# --- ODE-A: same model as OpenFOAM (cell-based props, step at interface, no entry impulse)
def odeA(U0, tend=0.6):
    def f(t,y):
        z,w=y; inw = z<zs
        rc = rw if inw else ra; nu = nuw if inw else nua
        Re=max(abs(w)*d/nu,1e-6); Fd=-0.5*rc*CdAOB(Re)*A*abs(w)*w
        Fg=-m*g*(1-rc/rp)
        return [w,(Fg+Fd)/(m+Cm*rc*V)]
    ev=lambda t,y: y[0]-R; ev.terminal=True
    s=solve_ivp(f,(0,tend),[z0,-U0],max_step=2e-5,events=ev,rtol=1e-8,atol=1e-10)
    return s.t,s.y[1],s.y[0]

# --- ODE-B: physics reduced model: Clift-Gauvin drag, partial immersion, added-mass momentum transfer
def frac(z):
    h=np.clip(zs-(z-R),0,d); return h*h*(3*R-h)/(4*R**3)
def odeB(U0, tend=0.6):
    def f(t,y):
        z,w=y; fr=frac(z); rc=ra+fr*(rw-ra); nu=nua+fr*(nuw-nua)
        Re=max(abs(w)*d/nu,1e-6); Fd=-0.5*rc*CdCG(Re)*A*abs(w)*w
        Fg=-m*g+rc*V*g
        dz=1e-7; dmadz=Cm*rw*V*(frac(z+dz)-frac(z-dz))/(2*dz); dmadt=dmadz*w
        ma=Cm*rw*V*fr
        return [w,(Fg+Fd-w*dmadt)/(m+ma)]
    ev=lambda t,y: y[0]-R; ev.terminal=True
    s=solve_ivp(f,(0,tend),[z0,-U0],max_step=2e-5,events=ev,rtol=1e-8,atol=1e-10)
    return s.t,s.y[1],s.y[0]

def ut(cd):
    fn=lambda u: m*g*(1-rw/rp)-0.5*rw*cd(u*d/nuw)*A*u*u
    return brentq(fn,1e-3,5)
summary={'Ut_OpenFOAM_AOB':ut(CdAOB),'Ut_CliftGauvin':ut(CdCG)}
summary['Re_t_CG']=summary['Ut_CliftGauvin']*d/nuw

def load(name):
    p=f'{RUNS}/{name}/log.MPPICInterFoam'
    if not os.path.exists(p): return None
    try: return parse(p,z0)
    except Exception as e: print(name,e); return None

def interp_on(tA,wA,t): return np.interp(t,tA,wA)

# ---- Fig 1: velocity vs depth, all speeds
fig,ax=plt.subplots(1,2,figsize=(12,4.6),sharey=False)
rows=[]
for U0,c in zip(VELS,COL):
    tA,wA,zA=odeA(U0); tB,wB,zB=odeB(U0); S=load(f'tw_V{U0}')
    for a in ax:
        a.plot(zs-zB, -wB, ':', color=c, lw=1.6)
        a.plot(zs-zA, -wA, '--', color=c, lw=1.4)
        if S: a.plot(zs-S[2], -S[1], '-', color=c, lw=2)
    Ue=np.sqrt(U0**2+2*g*(z0-zs))
    r={'U0':U0,'U_entry':Ue,'We':rw*Ue**2*R/sig,'Fr':Ue**2/(g*R),'Bo':rw*g*R**2/sig,
       'Re_entry':Ue*d/nuw}
    # velocity after full immersion (centre at zs-R) from each model
    def at(zz,ww,zq): i=np.argmin(abs(zz-zq)); return -ww[i]
    r['ODEA_u_immersed']=at(zA,wA,zs-R); r['ODEB_u_immersed']=at(zB,wB,zs-R)
    for depth in (0.02,0.05,0.10):
        r[f'ODEA_u_{depth}']=at(zA,wA,zs-depth); r[f'ODEB_u_{depth}']=at(zB,wB,zs-depth)
    if S:
        t,w,z,_=S
        r['sim_u_immersed']=at(z,w,zs-R)
        for depth in (0.02,0.05,0.10): r[f'sim_u_{depth}']=at(z,w,zs-depth)
        sub=(z<zs-0.01)&(z>R+0.01)
        wa=np.interp(t[sub],tA,wA); r['sim_vs_ODEA_maxrel_err_water']=float(np.max(abs(w[sub]-wa)/abs(wa)))
        r['sim_t_bottom']=float(t[-1])
        S1=load(f'ow_V{U0}')
        if S1:
            t1,w1,z1,_=S1; sub=(z1<zs-0.01)&(z1>R+0.01); wa=np.interp(t1[sub],tA,wA)
            r['oneway_vs_ODEA_maxrel_err_water']=float(np.max(abs(w1[sub]-wa)/abs(wa)))
    r['ODEA_t_bottom']=float(tA[-1]); r['ODEB_t_bottom']=float(tB[-1])
    rows.append(r)
    ax[1].text(0.0305, -np.interp(zs-0.030, zA[::-1], wA[::-1]), f'{U0:g} m/s', color=TXT, fontsize=8.5, va='center')
for a in ax:
    a.axvline(0,color=TXT2,lw=0.8); a.axhline(summary['Ut_CliftGauvin'],color=TXT2,lw=0.8,ls='-.')
    a.set_xlabel('Depth of sphere centre below initial free surface [m]'); a.set_ylabel('Downward velocity [m/s]')
ax[0].set_xlim(-0.03,0.25); ax[0].set_yscale('log'); ax[0].set_yticks([0.5,1,2,4,8]); ax[0].set_yticklabels(['0.5','1','2','4','8']); ax[0].minorticks_off(); ax[0].set_ylim(0.38,9)
ax[0].text(0.245,0.41,'terminal velocity (Clift–Gauvin)',color=TXT2,fontsize=8,ha='right'); ax[0].set_title('Whole fall (log scale)',color=TXT,loc='left')
ax[1].set_xlim(-0.005,0.03); ax[1].set_yscale('log'); ax[1].set_yticks([0.5,1,2,4,8]); ax[1].set_yticklabels(['0.5','1','2','4','8']); ax[1].minorticks_off(); ax[1].set_ylim(0.45,9); ax[1].set_title('Zoom: entry, first 3 cm (labels = release velocity)',color=TXT,loc='left')
from matplotlib.lines import Line2D
h=[Line2D([],[],color=TXT,ls='-'),Line2D([],[],color=TXT,ls='--',lw=1.4),Line2D([],[],color=TXT,ls=':',lw=1.6)]
fig.legend(h,['MPPICInterFoam (two-way coupled)','Reference ODE, same model as code','Physics ODE: Clift–Gauvin drag + added-mass impulse at entry'],
   loc='lower center',ncol=3,fontsize=9)
fig.suptitle('5 mm glass sphere entering water: velocity vs depth',x=0.01,ha='left',color=TXT,fontsize=12)
fig.tight_layout(rect=(0,0.07,1,0.95)); fig.savefig(f'{OUT}/fig1_velocity_vs_depth.png',dpi=160); plt.close(fig)

# ---- Fig 2: depth vs time
fig,ax=plt.subplots(figsize=(7,4.6))
for U0,c in zip(VELS,COL):
    tA,wA,zA=odeA(U0); S=load(f'tw_V{U0}')
    ax.plot(tA,zs-zA,'--',color=c,lw=1.4)
    if S: ax.plot(S[0],zs-S[2],'-',color=c,label=f'{U0:g} m/s')
ax.axhline(0,color=TXT2,lw=0.8); ax.set_xlabel('Time [s]'); ax.set_ylabel('Depth below free surface [m]')
ax.invert_yaxis(); ax.legend(title='release velocity',fontsize=9,title_fontsize=9,loc='upper right'); ax.axhline(zs-R,color=TXT2,lw=0.8,ls=':'); ax.set_title('Trajectory: solid = MPPICInterFoam, dashed = reference ODE',loc='left',color=TXT,fontsize=11)
fig.tight_layout(); fig.savefig(f'{OUT}/fig2_depth_vs_time.png',dpi=160); plt.close(fig)

# ---- Fig 3: verification error vs depth
fig,ax=plt.subplots(1,2,figsize=(11,4.2),sharey=True)
for U0,c in zip(VELS,COL):
    tA,wA,zA=odeA(U0)
    for k,(pre,a) in enumerate((('tw',ax[0]),('ow',ax[1]))):
        S=load(f'{pre}_V{U0}')
        if not S: continue
        t,w,z,_=S; wa=np.interp(-z,-zA,wA); sel=z>R+0.002
        a.plot(zs-z[sel],100*(w[sel]-wa[sel])/wa[sel],color=c,lw=1.6,label=f'{U0:g} m/s')
for a,tt in zip(ax,('Two-way coupled','One-way coupled (particle does not push fluid)')):
    a.axvline(0,color=TXT2,lw=0.8); a.axhline(0,color=TXT2,lw=0.8); a.set_title(tt,loc='left',color=TXT,fontsize=11)
    a.set_xlabel('Depth below free surface [m]'); a.set_xlim(-0.03,0.25)
ax[0].set_ylabel('Velocity error vs same-model ODE\nat the same depth [%]'); ax[1].legend(fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/fig3_code_verification_error.png',dpi=160); plt.close(fig)

# ---- Fig 4: mesh study
fig,ax=plt.subplots(figsize=(7,4.4))
tA,wA,zA=odeA(2); ax.plot(zs-zA,-wA,'--',color=TXT2,lw=1.4,label='reference ODE')
for (name,lab),c in zip((('mesh10_V2','10 mm cells (θ≈0.07)'),('tw_V2','6.25 mm cells (θ≈0.27)'),('mesh5_V2','5 mm cells (θ≈0.52)'),('mesh3_V2','3.125 mm cells (θ>1, clipped)')),COL):
    S=load(name)
    if not S: continue
    t,w,z,_=S
    if name=='mesh3_V2':
        k=t<0.0110; ax.plot(zs-z[k],-w[k],color=c,label=lab+' — diverged at t≈0.011 s'); ax.plot(zs-z[k][-1],-w[k][-1],'x',color=c,ms=9,mew=2)
    else: ax.plot(zs-z,-w,color=c,label=lab)
ax.set_xlim(-0.03,0.25); ax.axvline(0,color=TXT2,lw=0.8); ax.set_xlabel('Depth below free surface [m]'); ax.set_ylabel('Downward velocity [m/s]')
ax.set_title('Mesh sensitivity, release at 2 m/s',loc='left',color=TXT,fontsize=11); ax.legend(fontsize=9)
fig.tight_layout(); fig.savefig(f'{OUT}/fig4_mesh_study.png',dpi=160); plt.close(fig)

summary['cases']=rows
json.dump(summary,open(f'{OUT}/summary.json','w'),indent=1,default=float)
print(json.dumps(summary,indent=1,default=float))
