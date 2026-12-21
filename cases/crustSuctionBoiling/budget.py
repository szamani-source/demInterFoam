import re,sys,json,numpy as np
c=sys.argv[1]; P=json.load(open(c+'/params.json')); rho1=P['rhoL']
t=[];md=[];mb=[];lv=[]
for lf in sys.argv[2:]:
    for b in open(lf,errors='ignore').read().split('\nTime = ')[1:]:
        tt=float(b.split('\n',1)[0]); m=re.search(r'Evaporation: mDot = (\S+) kg/s\s+liquid volume = (\S+)',b)
        if not m: continue
        x=re.search(r'Boiling: mDot = (\S+) kg/s',b)
        if t and tt<=t[-1]:
            k=np.searchsorted(t,tt); t=t[:k]; md=md[:k]; mb=mb[:k]; lv=lv[:k]
        t.append(tt); md.append(float(m.group(1))); lv.append(float(m.group(2))); mb.append(float(x.group(1)) if x else 0)
t=np.array(t);md=np.array(md);lv=np.array(lv);mb=np.array(mb)
dt=np.diff(np.concatenate([[t[0]],t]))
ev=np.cumsum((md+mb)*dt)/rho1
for T in np.linspace(t[0],t[-1],10):
    i=np.argmin(abs(t-T)); print('%.3f  Vliq %.4e  V0-evap %.4e  diff %.3e'%(t[i],lv[i],lv[0]-ev[i],lv[i]-(lv[0]-ev[i])))
