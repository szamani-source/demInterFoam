import math, os, sys
case=sys.argv[1]; theta=float(sys.argv[2]); ref=float(sys.argv[3]) if len(sys.argv)>3 else 1.0; v0=float(sys.argv[4]) if len(sys.argv)>4 else 0.3
os.makedirs(case+'/system',exist_ok=True); os.makedirs(case+'/constant',exist_ok=True); os.makedirs(case+'/0.orig',exist_ok=True)
mm=1e-3
a=2.5*mm; b=5*mm; W=7.5*mm; R=20*mm; zc=3.5*mm; zbot=-60*mm; ztop=50*mm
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
NA,NR1,NR2,NRf,NZb,NZt=[int(round(n*ref)) for n in (24,40,16,34,70,60)]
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
blk(['B0','BW','Dw1','Sw'],NA,NZb,(1,0.12))
blk(['BW','BR','Rb','Dw1'],NRf,NZb,(4,0.12))
blk(['Nw','Dw2','TW','T0'],NA,NZt,(1,6))
blk(['Dw2','Rt','TR','TW'],NRf,NZt,(4,6))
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
 f" side {{ type wall; faces ({bf([(8,1),(9,1),(11,1),(13,1)])}); }}\n"
 f" bottom {{ type wall; faces ({bf([(10,2),(11,2)])}); }}\n"
 f" atmosphere {{ type patch; faces ({bf([(12,3),(13,3)])}); }}\n"
 f" front {{ type wedge; faces ({bf([(i,4) for i in range(14)])}); }}\n"
 f" back {{ type wedge; faces ({bf([(i,5) for i in range(14)])}); }}\n"
 ");\n")
frac=5.0/360
m=2500*math.pi/6*(5*mm)**3*frac
I=0.4*m*a*a
F('constant/dynamicMeshDict','dictionary','dynamicMeshDict',f"""
dynamicFvMesh dynamicMotionSolverFvMesh;
motionSolverLibs (sixDoFRigidBodyMotion);
motionSolver sixDoFRigidBodyMotion;
sixDoFRigidBodyMotionCoeffs
{{
    patches (sphere);
    innerDistance 0.004;
    outerDistance 0.04;
    centreOfMass (0 0 {zc});
    mass {m*1e5:.9g};   // 5-degree wedge share of the 5 mm glass sphere
    momentOfInertia ({I*1e5:.6g} {I*1e5:.6g} {I*1e5:.6g});
    velocity (0 0 {-v0});
    rho rho;
    report on;
    accelerationRelaxation 0.7;
    solver {{ type Newmark; }}
    constraints
    {{
        zLine {{ sixDoFRigidBodyMotionConstraint line; centreOfRotation (0 0 {zc}); direction (0 0 1); }}
        fixedOrientation {{ sixDoFRigidBodyMotionConstraint orientation; centreOfRotation (0 0 {zc}); }}
    }}
}}
""")
F('constant/g','uniformDimensionedVectorField','g',"dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 -9.81);\n")
F('constant/transportProperties','dictionary','transportProperties',
 "phases (water air);\nwater { transportModel Newtonian; nu 1.004e-06; rho 998.2; }\nair { transportModel Newtonian; nu 1.516e-05; rho 1.205; }\nsigma 0.0728;\n")
F('constant/turbulenceProperties','dictionary','turbulenceProperties',"simulationType laminar;\n")
wedge="    front { type wedge; }\n    back { type wedge; }\n"
F('0.orig/U','volVectorField','U',"dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
 "    sphere { type movingWallVelocity; value uniform (0 0 0); }\n    side { type noSlip; }\n    bottom { type noSlip; }\n"
 "    atmosphere { type pressureInletOutletVelocity; value uniform (0 0 0); }\n"+wedge+"}\n")
F('0.orig/p_rgh','volScalarField','p_rgh',"dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
 "    sphere { type fixedFluxPressure; value uniform 0; }\n    side { type fixedFluxPressure; value uniform 0; }\n    bottom { type fixedFluxPressure; value uniform 0; }\n"
 "    atmosphere { type totalPressure; p0 uniform 0; }\n"+wedge+"}\n")
F('0.orig/alpha.water','volScalarField','alpha.water',"dimensions [0 0 0 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n"
 f"    sphere {{ type constantAlphaContactAngle; theta0 {theta}; limit gradient; value uniform 0; }}\n"
 "    side { type zeroGradient; }\n    bottom { type zeroGradient; }\n"
 "    atmosphere { type inletOutlet; inletValue uniform 0; value uniform 0; }\n"+wedge+"}\n")
F('0.orig/pointDisplacement','pointVectorField','pointDisplacement',"dimensions [0 1 0 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n"
 "    sphere { type calculated; value uniform (0 0 0); }\n    side { type fixedNormalSlip; n (1 0 0); value uniform (0 0 0); }\n"
 "    bottom { type fixedValue; value uniform (0 0 0); }\n    atmosphere { type fixedValue; value uniform (0 0 0); }\n"+wedge+"}\n")
F('system/setFieldsDict','dictionary','setFieldsDict',
 "defaultFieldValues ( volScalarFieldValue alpha.water 0 );\nregions ( boxToCell { box (-1 -1 -1) (1 1 0); fieldValues ( volScalarFieldValue alpha.water 1 ); } );\n")
F('system/controlDict','dictionary','controlDict',f"""application interFoam;
startFrom startTime; startTime 0; stopAt endTime; endTime 0.045;
deltaT 1e-6; writeControl adjustable; writeInterval {0.0015/v0:.3g}; purgeWrite 0;
writeFormat binary; writePrecision 8; timeFormat general; timePrecision 6; runTimeModifiable yes;
adjustTimeStep yes; maxCo 0.3; maxAlphaCo 0.3; maxDeltaT 2e-5;
functions {{ forces {{ type forces; libs (forces); patches (sphere); rho rho; CofR (0 0 0); writeControl timeStep; writeInterval 5; }} }}
""")
F('system/fvSchemes','dictionary','fvSchemes',"""ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes { div(rhoPhi,U) Gauss linearUpwind grad(U); div(phi,alpha) Gauss vanLeer; div(phirb,alpha) Gauss linear;
 div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
F('system/fvSolution','dictionary','fvSolution',"""solvers
{
    "alpha.water.*" { nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1; MULESCorr yes; nLimiterIter 5;
        solver smoothSolver; smoother symGaussSeidel; tolerance 1e-8; relTol 0; }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-6; relTol 0; }
    p_rgh { solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; }
    "U.*" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-7; relTol 0; }
}
PIMPLE { momentumPredictor yes; nOuterCorrectors 3; nCorrectors 2; nNonOrthogonalCorrectors 1;
    correctPhi yes; moveMeshOuterCorrectors yes; }
relaxationFactors { equations { ".*" 1; } }
""")
open(case+'/Allrun','w').write("""#!/bin/bash
cd "${0%/*}" || exit 1
rm -rf 0 && cp -r 0.orig 0
blockMesh > log.blockMesh 2>&1
checkMesh > log.checkMesh 2>&1
setFields > log.setFields 2>&1
interFoam > log.interFoam 2>&1
""")
