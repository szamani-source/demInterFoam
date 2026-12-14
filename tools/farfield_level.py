import numpy as np,sys,os,re
def rd(f):
    s=open(f,'rb').read()
    if b'binary' in s[:600]:
        return None
    s=s.decode(); i=s.index('internalField'); s=s[i:]; b=s.index('(')+1; e=s.index(')',b)
    return np.array(s[b:e].split(),float)
for n in sys.argv[1:]:
    ts=sorted([d for d in os.listdir(n) if re.match(r'^[0-9.]+$',d) and d!='0'],key=float)
    N=int(n.split('_')[-1]); h=12.0/N
    t=ts[-1]; a=rd(f'{n}/{t}/alpha.water'); lam=rd(f'{n}/{t}/lambda')
    if a is None: print(n,'binary'); continue
    a=a.reshape(N,N,N); lam=lam.reshape(N,N,N)
    # far-field level: mean liquid height over columns within 2 cells of the walls
    m=np.zeros((N,N),bool); m[:2,:]=m[-2:,:]=m[:,:2]=m[:,-2:]=True
    H=(a.sum(0))*h+4.0  # mm, z of interface in each column
    Hff=H[m].mean()
    # particle z at that time
    pts=[l.split() for l in open(f'{n}/postProcessing/resolvedCoupling/particles.dat') if not l.startswith('#')]
    row=min(pts,key=lambda r:abs(float(r[0])-float(t)))
    z=float(row[5])*1e3
    print(n,'t',t,'z_c - z_farfield = %.3f mm'%(z-Hff),'(far-field level %.3f mm)'%Hff)
