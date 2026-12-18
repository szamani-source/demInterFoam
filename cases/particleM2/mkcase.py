#!/usr/bin/env python3
"""Verification cases for milestone M2 (particle temperature, liquid-phase
forces, Brownian motion). Cubic box of liquid (alpha.water = 1), walls or
periodic in x. Usage: mkcase.py <type> <dir> [key=value ...]

Types:
  heatPoint     one or more point particles (d/h < 5) at T0 in hot still liquid
  heatResolved  one fixed resolved sphere (d/h >= 5) at T0 in hot still liquid
  lubWall       one point particle settling onto the bottom wall (lubrication)
  pair          two point particles released at a gap (vdW / double layer)
  brownian      neutrally buoyant point particles diffusing (g = 0)
  mix           many particles, all M2 options on, x periodic (serial vs parallel)
"""
import json, math, os, sys, random

T = sys.argv[1]; D = sys.argv[2]
kv = dict(a.split('=', 1) for a in sys.argv[3:])
def g(k, v):
    x = kv.get(k, v)
    return type(v)(x) if not isinstance(v, bool) else str(x).lower() in ('1', 'true', 'yes')

P = dict(type=T)
L = g('L', 200e-6); n = g('n', 20); h = L/n
rhoL = g('rhoL', 1000.0); muL = g('muL', 1e-3)
cpL = g('cpL', 4180.0); kL = g('kL', 0.6)
Tf = g('Tf', 350.0); T0 = g('T0', 300.0)
dP = g('d', 20e-6); rhoP = g('rhoP', 2200.0)
cpP = g('cpP', 700.0); kP = g('kP', 1.4)
grav = g('g', 0.0)
heat = g('heat', T in ('heatPoint', 'heatResolved', 'mix'))
periodic = g('periodic', T == 'mix')
dt = g('dt', 5e-6); endTime = g('endTime', 5e-4); wi = g('writeInterval', endTime)
nu = g('Nu', 'ranzMarshall')
liquid = g('liquid', T in ('lubWall', 'pair', 'mix'))
lub = g('lub', liquid); vdw = g('vdw', T in ('pair', 'mix')); edl = g('edl', T in ('pair', 'mix'))
bridge = g('bridge', False)
brown = g('brownian', T in ('brownian', 'mix'))
kn = g('kn', 0.2)
seed = g('seed', 1)
nProc = g('np', 1)
P.update(L=L, n=n, h=h, rhoL=rhoL, muL=muL, cpL=cpL, kL=kL, Tf=Tf, T0=T0, d=dP, rhoP=rhoP, cpP=cpP,
         kP=kP, g=grav, heat=heat, periodic=periodic, dt=dt, endTime=endTime, Nu=nu, lub=lub, vdw=vdw,
         edl=edl, bridge=bridge, brownian=brown, kn=kn)

# particle positions
random.seed(seed)
c = 0.5*L
if T in ('heatPoint',):
    N = g('N', 1)
    pos = [(c + (i - (N-1)/2)*3*dP, c, c) for i in range(N)]
elif T == 'heatResolved':
    pos = [(c + 0.13*h, c + 0.07*h, c + 0.03*h)]
elif T == 'lubWall':
    z0 = g('z0', 0.5*dP + 2*dP)
    pos = [(c + 0.13*h, c + 0.07*h, z0)]
elif T == 'pair':
    gap = g('gap', 0.05*dP)
    pos = [(c - 0.5*(dP + gap), c + 0.07*h, c), (c + 0.5*(dP + gap), c + 0.07*h, c)]
else:
    N = g('N', 200)
    pos = []
    while len(pos) < N:
        p = tuple(random.uniform(0.6*dP, L - 0.6*dP) for _ in range(3))
        if all(sum((a - b)**2 for a, b in zip(p, q)) > (1.02*dP)**2 for q in pos):
            pos.append(p)
P['N'] = len(pos)
P['positions'] = pos

def w(rel, txt):
    f = os.path.join(D, rel); os.makedirs(os.path.dirname(f), exist_ok=True)
    open(f, 'w').write(txt)
def hdr(cls, obj):
    return 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n' % (cls, obj)

side = 'walls' if not periodic else None
if periodic:
    bnd = """    left  { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right { type cyclic; neighbourPatch left;  faces ((1 2 6 5)); }
    walls { type wall; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }"""
else:
    bnd = """    walls { type wall; faces ((0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }"""
w('system/blockMeshDict', hdr('dictionary', 'blockMeshDict') + """scale 1;
vertices ( (0 0 0) (%g 0 0) (%g %g 0) (0 %g 0) (0 0 %g) (%g 0 %g) (%g %g %g) (0 %g %g) );
blocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );
boundary
(
%s
);
""" % (L, L, L, L, L, L, L, L, L, L, L, L, n, n, n, bnd))

cyc = '    "(left|right)" { type cyclic; }\n' if periodic else ''
w('0.orig/U', hdr('volVectorField', 'U') + 'dimensions [0 1 -1 0 0 0 0];\ninternalField uniform (0 0 0);\nboundaryField\n{\n%s    walls { type noSlip; }\n}\n' % cyc)
w('0.orig/p_rgh', hdr('volScalarField', 'p_rgh') + 'dimensions [1 -1 -2 0 0 0 0];\ninternalField uniform 0;\nboundaryField\n{\n%s    walls { type fixedFluxPressure; value uniform 0; }\n}\n' % cyc)
w('0.orig/alpha.water', hdr('volScalarField', 'alpha.water') + 'dimensions [0 0 0 0 0 0 0];\ninternalField uniform %g;\nboundaryField\n{\n%s    walls { type zeroGradient; }\n}\n' % (g('alpha', 1.0), cyc))
if heat:
    w('0.orig/T', hdr('volScalarField', 'T') + 'dimensions [0 0 0 1 0];\ninternalField uniform %g;\nboundaryField\n{\n%s    walls { type zeroGradient; }\n}\n' % (Tf, cyc))
    w('constant/evaporationProperties', hdr('dictionary', 'evaporationProperties') +
      'evaporation false;\nlatentHeat false;\nsolveEnergy true;\ncpLiquid %g; cpGas 1007; kLiquid %g; kGas 0.0263;\n' % (cpL, kL))
    w('constant/particleHeatProperties', hdr('dictionary', 'particleHeatProperties') +
      'cpParticle %g;\nkParticle %g;\nT0 %g;\nnusselt %s;\nresolvedSolid true;\nhistory %s;\n' % (cpP, kP, T0, nu, 'true' if g('history', True) else 'false'))

w('constant/g', hdr('uniformDimensionedVectorField', 'g') + 'dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 %g);\n' % (-grav))
w('constant/transportProperties', hdr('dictionary', 'transportProperties') +
  'phases (water air);\nwater { transportModel Newtonian; nu %.10g; rho %g; }\nair { transportModel Newtonian; nu 1.55e-05; rho 1.18; }\nsigma 0.072;\n' % (muL/rhoL, rhoL))
w('constant/turbulenceProperties', hdr('dictionary', 'turbulenceProperties') + 'simulationType laminar;\n')

rc = """surfaceForce potential; faceFraction geometric; nMuSmooth 0; curvature paraboloid;
correctNormal false; contactLineForce false; contactGhost true;
nSample 5; nExtrapolation 2; projection true; maxParticleCo 0.2; extrapolation fujita; nPseudo 30;
conserveLiquidVolume true;
infoParticles 0;
"""
if T == 'heatResolved':
    rc += 'unresolved false;\nfixedParticles true;\n'
else:
    rc += 'unresolved true; dragCd CliftGauvin; implicitAddedMass true; implicitDrag true;\n'
    rc += 'contactDrag %s;\n' % ('true' if g('contactDrag', True) else 'false')
if brown:
    rc += 'brownianMotion true; brownianTemperature %g; brownianSeed %d;\n' % (g('Tbrown', 293.15), seed)
w('constant/resolvedCouplingProperties', hdr('dictionary', 'resolvedCouplingProperties') + rc)

lf = ''
if lub or vdw or edl or bridge:
    lf = '        liquidForces\n        {\n            alphaField alpha.water;\n'
    if lub:
        lf += '            lubrication true; muLiquid %g; lubricationMinGap %g; lubricationCutoff %g;\n' % (
            muL, g('lubMin', 0.01), g('lubCut', 0.5))
    if vdw:
        lf += '            vanDerWaals true; hamakerLiquid %g; hamakerGas %g; vdwMinGap %g; vdwCutoff 1;\n' % (
            g('AL', 0.8e-20), g('AG', 6.5e-20), g('vdwMin', 4e-10))
    if edl:
        lf += '            doubleLayer true; debyeLength %g; surfacePotential %g; relativePermittivity 78.5;\n' % (
            g('debye', 1e-8), g('psi', 0.05))
    if bridge:
        lf += '            liquidBridge true; sigma 0.072; bridgeContactAngle 30; bridgeVolume 0.01;\n'
    lf += '        }\n'
w('constant/kinematicCloudProperties', hdr('dictionary', 'kinematicCloudProperties') + """solution
{
    active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; }
    integrationSchemes { U Euler; }
}
constantProperties { rho0 %g; youngsModulus 1e8; poissonsRatio 0.35; }
subModels
{
    particleForces {}
    injectionModels
    {
        model1
        {
            type manualInjection; massTotal 0; parcelBasisType fixed; nParticle 1; SOI 0;
            positionsFile "kinematicCloudPositions"; U0 (0 0 0);
            sizeDistribution { type fixedValue; fixedValueDistribution { value %g; } }
        }
    }
    dispersionModel none;
    patchInteractionModel standardWallInteraction;
    standardWallInteractionCoeffs { type rebound; e 0; mu 0; }
    surfaceFilmModel none;
    stochasticCollisionModel none;
    collisionModel sphereContact;
    sphereContactCoeffs
    {
        kn %g; e 0.1; mu 0.3; collisionResolutionSteps 20; contactPatches ();
%s    }
}
cloudFunctions {}
""" % (rhoP, dP, kn, lf))
w('constant/kinematicCloudPositions', hdr('vectorField', 'kinematicCloudPositions') +
  '(\n' + '\n'.join('(%.12g %.12g %.12g)' % p for p in pos) + '\n)\n')

w('system/controlDict', hdr('dictionary', 'controlDict') + """application demInterFoam;
startFrom latestTime; startTime 0; stopAt endTime; endTime %g;
deltaT %g; writeControl adjustable; writeInterval %g;
purgeWrite 0; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 10;
runTimeModifiable false;
adjustTimeStep yes; maxCo 0.3; maxAlphaCo 0.3; maxDeltaT %g;
""" % (endTime, dt, wi, dt))
w('system/fvSchemes', hdr('dictionary', 'fvSchemes') + """ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(alphaRhoPhic,U) Gauss linearUpwindV grad(U);
    div(rhoCpPhi,T) Gauss linearUpwind grad(T);
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
w('system/fvSolution', hdr('dictionary', 'fvSolution') + """solvers
{
    "alpha.water.*"
    {
        nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1;
        isoAdvector yes; MULESCorr yes; reconstructionScheme plicRDFperiodic; isoFaceTol 1e-8; surfCellTol 1e-8;
        nAlphaBounds 3; snapTol 1e-12; clip true;
    }
    "pcorr.*" { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0; }
    p_rgh { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    p_rghFinal { $p_rgh; relTol 0; }
    phiIB { solver PCG; preconditioner DIC; tolerance 1e-10; relTol 0.01; }
    "U.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
    "(T|Yv).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }
}
PIMPLE { pRefCell 0; pRefValue 0; momentumPredictor no; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; }
relaxationFactors { equations { ".*" 1; } }
""")
w('system/decomposeParDict', hdr('dictionary', 'decomposeParDict') +
  'numberOfSubdomains %d;\nmethod simple;\ncoeffs { n (%d 1 1); }\n' % (max(nProc, 1), max(nProc, 1)))
w('Allrun', """#!/bin/sh
cd ${0%%/*} || exit 1
rm -rf 0 && cp -r 0.orig 0
blockMesh > log.blockMesh 2>&1
if [ %d -gt 1 ]; then
  decomposePar -force > log.decomposePar 2>&1
  mpirun --oversubscribe -np %d demInterFoam -parallel > log.demInterFoam 2>&1
else
  demInterFoam > log.demInterFoam 2>&1
fi
""" % (nProc, nProc))
os.chmod(os.path.join(D, 'Allrun'), 0o755)
json.dump(P, open(os.path.join(D, 'params.json'), 'w'), indent=1)
print('made', D, T, 'N', len(pos), 'd/h %.2f' % (dP/h))
