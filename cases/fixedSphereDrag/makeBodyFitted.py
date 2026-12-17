import math, os, sys
case=sys.argv[1]; theta=float(sys.argv[2]); ref=float(sys.argv[3]) if len(sys.argv)>3 else 1.0; v0=float(sys.argv[4]) if len(sys.argv)>4 else 0.3
os.makedirs(case+'/system',exist_ok=True); os.makedirs(case+'/constant',exist_ok=True); os.makedirs(case+'/0',exist_ok=True)
mm=1e-3
a=2.5*mm; b=5*mm; W=7.5*mm; R=0.03/math.sqrt(math.pi); zc=0; zbot=-20*mm; ztop=20*mm
wa=math.radians(2.5); c,s=math.cos(wa),math.sin(wa)
s2=1/math.sqrt(2)
P2={ # (r,z)
 'Sa':(0,zc-a),'Ma1':(a*s2,zc-a*s2),'Ea':(a,zc),'Ma2':(a*s2,zc+a*s2),'Na':(0,zc+a),
 'Sb':(0,zc-b),'Mb1':(b*s2,zc-b*s2),'Eb':(b,zc),'Mb2':(b*s2,zc+b*s2),'Nb':(0,zc+b),
 'Sw':(0,zc-W),'Dw1':(W,zc-W),'Ew':(W,zc),'Dw2':(W,zc+W),'Nw':(0,zc+W),
 'Rb':(R,zc-W),'Rm':(R,zc),'Rt':(R,zc+W),
 'B0':(0,zbot),'BW':(W,zbot),'BR':(R,zbot),'T0':(0,ztop),'TW':(W,ztop),'TR':(R,ztop)}
verts=[]; idx={}
def p3(r,z,side): return (r*c, side*r*s, z)
for k,(r,z) in P2.items():
    if r==0:
        idx[(k,1)]=idx[(k,-1)]=len(verts); verts.append(p3(0,z,1))
    else:
        for sd in (1,-1):
            idx[(k,sd)]=len(verts); verts.append(p3(r,z,sd))
def area(q):
    pts=[P2[k] for k in q]; A=0
    for i in range(4):
        x1,y1=pts[i]; x2,y2=pts[(i+1)%4]; A+=x1*y2-x2*y1
    return A/2
blocks=[]
def blk(q,n1,n2,grade):
    # q ordered so q0->q1 is direction 1, q0->q3 direction 2; ensure CCW in (r,z)
    assert area(q)>0, q
    v=[idx[(k,1)] for k in q]+[idx[(k,-1)] for k in q]
    blocks.append(f"hex ({' '.join(map(str,v))}) ({n1} {n2} 1) simpleGrading ({grade[0]} {grade[1]} 1)")
NA,NR1,NR2,NRf,NZb,NZt=[int(round(n*ref)) for n in (24,40,16,24,30,30)]
# ring a->b: direction1 radial? choose q0->q1 along arc, q0->q3 radial outward
# CCW check handles order; arc direction from S to N is CCW? test
blk(['Sa','Sb','Mb1','Ma1'],NR1,NA,(6,1))
blk(['Ma1','Mb1','Eb','Ea'],NR1,NA,(6,1))
blk(['Ea','Eb','Mb2','Ma2'],NR1,NA,(6,1))
blk(['Ma2','Mb2','Nb','Na'],NR1,NA,(6,1))
blk(['Sb','Sw','Dw1','Mb1'],NR2,NA,(1.5,1))
blk(['Mb1','Dw1','Ew','Eb'],NR2,NA,(1.5,1))
blk(['Eb','Ew','Dw2','Mb2'],NR2,NA,(1.5,1))
blk(['Mb2','Dw2','Nw','Nb'],NR2,NA,(1.5,1))
blk(['Dw1','Rb','Rm','Ew'],NRf,NA,(4,1))
blk(['Ew','Rm','Rt','Dw2'],NRf,NA,(4,1))
blk(['B0','BW','Dw1','Sw'],NA,NZb,(1,0.5))
blk(['BW','BR','Rb','Dw1'],NRf,NZb,(4,0.5))
blk(['Nw','Dw2','TW','T0'],NA,NZt,(1,2))
blk(['Dw2','Rt','TR','TW'],NRf,NZt,(4,2))
edges=[]
def arc(k1,k2,rad,ang_mid_from_south):
    for sd in (1,-1):
        r=rad*math.sin(ang_mid_from_south); z=zc-rad*math.cos(ang_mid_from_south)
        x,y,zz=p3(r,z,sd)
        edges.append(f"arc {idx[(k1,sd)]} {idx[(k2,sd)]} ({x:.9g} {y:.9g} {zz:.9g})")
d=math.radians
for rad,ks in [(a,['Sa','Ma1','Ea','Ma2','Na']),(b,['Sb','Mb1','Eb','Mb2','Nb'])]:
    for i,m in enumerate([22.5,67.5,112.5,157.5]):
        arc(ks[i],ks[i+1],rad,d(m))
def face(q,sd_pair=True):
    return f"({idx[(q[0],1)]} {idx[(q[1],1)]} {idx[(q[1],-1)]} {idx[(q[0],-1)]})"
def faces2(pairs): return '\n            '.join(face(p) for p in pairs)
sphere=[('Sa','Ma1'),('Ma1','Ea'),('Ea','Ma2'),('Ma2','Na')]
side=[('BR','Rb'),('Rb','Rm'),('Rm','Rt'),('Rt','TR')]
bottom=[('B0','BW'),('BW','BR')]
top=[('T0','TW'),('TW','TR')]
# wedge faces: front (side +1) and back
def wface(q,sd):
    v=[idx[(k,sd)] for k in q]
    # remove duplicates preserving order
    out=[]
    for x in v:
        if x not in out: out.append(x)
    return '('+' '.join(map(str,out))+')'
quads=[]
for line in blocks:
    pass
H="FoamFile { version 2.0; format ascii; class %s; object %s; }\n"
def F(path,cls,obj,body): open(case+'/'+path,'w').write(H%(cls,obj)+body)
def bf(lst): return ' '.join(f'({b} {f})' for b,f in lst)
F('system/blockMeshDict','dictionary','blockMeshDict',
 "scale 1;\nvertices (\n"+'\n'.join(f"({x:.9g} {y:.9g} {z:.9g})" for x,y,z in verts)+"\n);\nblocks (\n"+'\n'.join(blocks)+
 "\n);\nedges (\n"+'\n'.join(edges)+"\n);\nboundary (\n"
 f" sphere {{ type wall; faces ({bf([(0,0),(1,0),(2,0),(3,0)])}); }}\n"
 f" side {{ type patch; faces ({bf([(8,1),(9,1),(11,1),(13,1)])}); }}\n"
 f" inlet {{ type patch; faces ({bf([(10,2),(11,2)])}); }}\n"
 f" outlet {{ type patch; faces ({bf([(12,3),(13,3)])}); }}\n"
 f" front {{ type wedge; faces ({bf([(i,4) for i in range(14)])}); }}\n"
 f" back {{ type wedge; faces ({bf([(i,5) for i in range(14)])}); }}\n"
 ");\n")

U0=0.2
F('constant/transportProperties','dictionary','transportProperties',"transportModel Newtonian;\nnu 1.004e-06;\n")
F('constant/turbulenceProperties','dictionary','turbulenceProperties',"simulationType laminar;\n")
F('constant/momentumTransport','dictionary','momentumTransport',"simulationType laminar;\n")
wedge="    front { type wedge; }\n    back { type wedge; }\n"
F('0/U','volVectorField','U',"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 %g);\nboundaryField\n{\n"%U0+
 "    sphere { type noSlip; }\n    side { type fixedValue; value uniform (0 0 %g); }\n    inlet { type fixedValue; value uniform (0 0 %g); }\n"%(U0,U0)+
 "    outlet { type zeroGradient; }\n"+wedge+"}\n")
F('0/p','volScalarField','p',"dimensions [0 2 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
 "    sphere { type zeroGradient; }\n    side { type zeroGradient; }\n    inlet { type zeroGradient; }\n    outlet { type fixedValue; value uniform 0; }\n"+wedge+"}\n")
F('system/controlDict','dictionary','controlDict',"""application pimpleFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.3;
deltaT 1e-5; writeControl adjustable; writeInterval 0.05; purgeWrite 0;
writeFormat ascii; writePrecision 8; timeFormat general; timePrecision 6; runTimeModifiable yes;
adjustTimeStep yes; maxCo 0.5; maxDeltaT 1e-4;
functions { forces { type forces; libs (forces); patches (sphere); rho rhoInf; rhoInf 998.2; CofR (0 0 0);
  writeControl timeStep; writeInterval 10; } }
""")
F('system/fvSchemes','dictionary','fvSchemes',"""ddtSchemes { default backward; }
gradSchemes { default Gauss linear; }
divSchemes { default none; div(phi,U) Gauss linearUpwind grad(U); div((nuEff*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
F('system/fvSolution','dictionary','fvSolution',"""solvers
{
    p { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    pFinal { $p; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 1; }
""")
