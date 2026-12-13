import re, sys, numpy as np
def parse(log, z0=0.27):
    t=None; rows=[]; mass=None
    for line in open(log):
        if line.startswith('Time = '): t=float(line.split()[2])
        elif 'Current mass in system' in line: mass=float(line.split('=')[1])
        elif line.strip().startswith('Linear momentum') and t is not None:
            v=[float(x) for x in re.findall(r'[-+0-9.eE]+', line.split('=')[1])]
            if mass and mass>0: rows.append((t, v[2]/mass, v[0]/mass, v[1]/mass))
    a=np.array(rows)
    t=np.concatenate([[0],a[:,0]]); w=a[:,1]
    # momentum printed after evolve at time t; velocity at t
    # first row: approximate initial velocity unknown -> use first value
    w=np.concatenate([[w[0]],w])
    z=z0+np.concatenate([[0],np.cumsum(0.5*(w[1:]+w[:-1])*np.diff(t))])
    k=np.argmax(z<=0.0025+1e-4) if (z<=0.0025+1e-4).any() else len(z)
    k=max(k,2)
    return t[:k+1],w[:k+1],z[:k+1],mass
if __name__=='__main__':
    t,w,z,m=parse(sys.argv[1]); print('mass',m, 'n',len(t))
    for i in range(0,len(t),max(1,len(t)//15)): print(f'{t[i]:.5f} {w[i]:.4f} {z[i]:.4f}')
