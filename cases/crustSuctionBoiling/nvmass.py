import re, sys, json, numpy as np
# usage: nvmass.py case log1 [log2 ...] -> prints real time, mass (mg), rate, and boiling share
c=sys.argv[1]; P=json.load(open(c+'/params.json')); F=P['F']; R0=P['R']
rhoSl=1/(P['wSolids']/P['rhoS']+(1-P['wSolids'])/P['rhoWreal']); m0=rhoSl*4/3*np.pi*R0**3
t=[];md=[];mb=[]
for lf in sys.argv[2:]:
    for b in open(lf).read().split('\nTime = ')[1:]:
        tt=float(b.split('\n',1)[0]); m=re.search(r'Evaporation: mDot = (\S+) kg/s',b)
        if not m: continue
        x=re.search(r'Boiling: mDot = (\S+) kg/s',b)
        if t and tt<=t[-1]: # restart overlap: drop later duplicates
            k=np.searchsorted(t,tt); t=t[:k]; md=md[:k]; mb=mb[:k]
        t.append(tt); md.append(float(m.group(1))); mb.append(float(x.group(1)) if x else 0.0)
t=np.array(t); md=np.array(md); mb=np.array(mb)
dt=np.diff(np.concatenate([[0.0],t]))
m=m0-F*4*np.cumsum((md+mb)*dt)
out=dict(t_real=list(t*F), m_mg=list(m*1e6), mDot=list(4*md), mBoil=list(4*mb))
if len(sys.argv)>1: json.dump(out, open(c+'/mass.json','w'))
for T in np.arange(0, t[-1]*F+1e-9, max(1.0, round(t[-1]*F/12))):
    i=np.argmin(abs(t*F-T)); print('%6.1f s  m %.4f mg  evap %.3e  boil %.3e kg/s'%(t[i]*F, m[i]*1e6, 4*md[i], 4*mb[i]))
