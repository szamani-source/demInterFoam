import re,sys,numpy as np
def parse(f):
    t=None; rows={}; z=None
    for l in open(f):
        if l.startswith('Time = '): t=float(l.split()[2])
        elif 'Centre of mass:' in l: z=float(l.split('(')[1].split(')')[0].split()[2])
        elif 'Linear velocity:' in l and t is not None and z is not None:
            rows[t]=(z,float(l.split('(')[1].split(')')[0].split()[2]))
    ts=sorted(rows); return np.array([[t,*rows[t]] for t in ts])
if __name__=='__main__':
    for f in sys.argv[1:]:
        a=parse(f); dep=-a[:,1]*1e3
        out=[]
        for D in [-2.5,0,2.5,5,7.5,10,12]:
            i=np.where(dep>=D)[0]; out.append(f'{a[i[0],2]:.3f}' if len(i) else '  -  ')
        print(f.split('/')[-2],' '.join(out), 'last t',a[-1,0])
