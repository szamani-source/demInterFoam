import numpy as np, re, json, os, sys
from skimage.measure import marching_cubes
from scipy.ndimage import zoom
from scipy.interpolate import griddata
sys.path.insert(0,'/tmp/anim')
R='/root/dem/cases/runs/'; OUT='/mnt/project-files/blender/frames/'
exec(open('/tmp/anim/render.py').read().split("XL,ZB,ZT")[0].split("TR={")[0])
def track(c):
    a=np.loadtxt(R+c+'/postProcessing/resolvedCoupling/particles.dat'); return a[np.argsort(a[:,0])]
TR={'res':track('anim_res'),'unr':track('anim_unr')}
CROP=12.0; ZBOT=-20.0; ZTOP=8.0; RAD=2.5
def write_obj(path,v,f):
    with open(path,'w') as o:
        o.write(''.join(f'v {a:.4f} {b:.4f} {c:.4f}\n' for a,b,c in v))
        o.write(''.join(f'f {a+1} {b+1} {c+1}\n' for a,b,c in f))
def mc(A,x,y,z,zc):
    # A indexed [ix,iy,iz]; hole for the sphere; pad with air so the volume is closed
    X,Y,Z=np.meshgrid(x,y,z,indexing='ij')
    A=A.copy(); A[(X**2+Y**2+(Z-zc)**2)<RAD**2]=0
    A=np.pad(A,1,constant_values=0)
    dx=x[1]-x[0]; dy=y[1]-y[0]; dz=z[1]-z[0]
    v,f,_,_=marching_cubes(A,0.5,spacing=(dx,dy,dz))
    v+=np.array([x[0]-dx,y[0]-dy,z[0]-dz])
    return v,f[:,::-1]
def ib(case,t,n,L,zlo,h,key,up):
    a=rd(f'{R}{case}/{t}/alpha.water'); nx,ny,nz=n
    A=a.reshape(nz,ny,nx).transpose(2,1,0)  # [ix,iy,iz]
    x=np.linspace(-L+h/2,L-h/2,nx); z=np.linspace(zlo+h/2,zlo+nz*h-h/2,nz)-20.0
    mx=abs(x)<=CROP+h; mz=(z>=ZBOT-h)&(z<=ZTOP+h)
    A=A[mx][:,mx][:,:,mz]; x=x[mx]; z=z[mz]
    if up>1:
        A=zoom(A,up,order=1); x=np.linspace(x[0],x[-1],A.shape[0]); z=np.linspace(z[0],z[-1],A.shape[2])
    tr=TR[key]; i=np.argmin(abs(tr[:,0]-float(t))); zc=tr[i,5]*1e3-20.0
    A=np.clip(A,0,1)
    # clip to display window: outside -> air
    X,Y,Z=np.meshgrid(x,x,z,indexing='ij')
    A[(abs(X)>CROP)|(abs(Y)>CROP)|(Z<ZBOT)|(Z>ZTOP)]=0
    v,f=mc(A,x,x,z,zc); return v,f,zc,-tr[i,8]
def bf(t):
    d=f'{R}anim_bf/{t}'; C=rd(d+'/C'); a=rd(d+'/alpha.water')
    st=open(d+'/uniform/sixDoFRigidBodyMotionState').read()
    zc=float(re.search(r'centreOfRotation\s*\(\s*\S+\s+\S+\s+(\S+)\s*\)',st).group(1))*1e3
    v=-float(re.search(r'\n\s*velocity\s*\(\s*\S+\s+\S+\s+(\S+)\s*\)',st).group(1))
    r=np.hypot(C[:,0],C[:,1])*1e3; z=C[:,2]*1e3
    h=0.2; rg=np.arange(0,CROP*1.5+h,h); zg=np.arange(ZBOT-1,ZTOP+1,h)
    m=(r<CROP*1.5+1)&(z>ZBOT-2)&(z<ZTOP+2)
    RG,ZG=np.meshgrid(rg,zg,indexing='ij')
    img=griddata((r[m],z[m]),a[m],(RG,ZG),method='linear')
    bad=np.isnan(img)
    if bad.any(): img[bad]=griddata((r[m],z[m]),a[m],(RG[bad],ZG[bad]),method='nearest')
    # air inside the sphere region is fine (hole cut later)
    x=np.arange(-CROP-h,CROP+h+1e-9,h); X,Y=np.meshgrid(x,x,indexing='ij'); rr=np.hypot(X,Y)
    ir=np.clip(np.round(rr/h).astype(int),0,len(rg)-1)
    A=img[ir][:, :, :]  # [ix,iy,iz]
    Z=zg[None,None,:]
    A=np.where((abs(X)[...,None]>CROP)|(abs(Y)[...,None]>CROP)|(Z<ZBOT)|(Z>ZTOP),0,A)
    vv,ff=mc(A,x,x,zg,zc); return vv,ff,zc,v

if __name__=='__main__':
    os.makedirs(OUT,exist_ok=True)
    meta={'bf':[],'res':[],'unr':[]}
    ts=[f'{k*0.001:g}' for k in range(1,41)]
    only=sys.argv[1:] or ['bf','res','unr']
    for k,t in enumerate(ts,1):
        for m in only:
            if m=='bf': v,f,zc,u=bf(t)
            elif m=='res': v,f,zc,u=ib('anim_res',t,(80,80,60),20,0,0.5,'res',2)
            else: v,f,zc,u=ib('anim_unr',t,(16,16,16),20,0,2.5,'unr',5)
            write_obj(f'{OUT}{m}_{k:03d}.obj',v,f); meta[m].append([float(t)*1e3,zc,u])
        print(t,{m:len(meta[m]) for m in only},flush=True)
    import json; json.dump(meta,open(OUT+'spheres_'+'_'.join(only)+'.json','w'))
