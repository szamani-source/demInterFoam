#!/usr/bin/env python3
"""Thermocapillary two-layer benchmark case for demInterFoam
(Pendse & Esmaeeli 2010; exact Stokes solution in layers_exact.py).

Usage: mklayers.py <out> [N=32] [props=1] [mode=liquid] [marangoni=1]
                   [np=1] [endTime=0.02] [solver=demInterFoam]
                   [nSmooth=8] [liquidDepth=0]
  N      cells across the channel height (1 mm); 2N along x (period 2 mm),
         2 cells in z (cyclic). Interface at y = 0, mid-cell.
  props  1: equal fluids; 2: fluid 2 with half the density, viscosity
         and conductivity
  mode   surfaceTemperature liquid | cell
  np     >1 writes decomposeParDict (x slabs: processor and processorCyclic
         boundaries)
Lower wall T = 293.15 + 4 cos(pi x/L), upper wall 283.15 K, sigma0 0.1 N/m,
dsigma/dT -2e-3 N/m/K. Re ~ 0.03, Ma ~ 0.003, Ca ~ 3e-3.
"""
import json, math, os, shutil, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import layers_exact as LE

out = sys.argv[1]
opt = dict(a.split("=", 1) for a in sys.argv[2:])
N = int(opt.get("N", 32)); props = opt.get("props", "1")
mode = opt.get("mode", "liquid"); mar = opt.get("marangoni", "1") == "1"
nP = int(opt.get("np", 1)); endTime = float(opt.get("endTime", 0.02))
solver = opt.get("solver", "demInterFoam")
nSmooth = int(opt.get("nSmooth", 8)); liqDepth = int(opt.get("liquidDepth", 0))
H = 1e-3; L = 1e-3; h = H/N; Nx = 2*N
a = (N/2 + 0.5)*h; b = (N/2 - 0.5)*h
rho1, mu1, k1, cp = 1000.0, 0.1, 1.0, 1.0
rho2, mu2, k2 = (rho1, mu1, k1) if props == "1" else (0.5*rho1, 0.5*mu1, 0.5*k1)
Th, Tc, T0, sT, sig0 = 293.15, 283.15, 4.0, -2e-3, 0.1
P = dict(a=a, b=b, L=L, k1=k1, k2=k2, mu1=mu1, mu2=mu2, Th=Th, Tc=Tc, T0=T0,
         sigmaT=sT, rho1=rho1, rho2=rho2, cp=cp, sigma0=sig0, N=N, h=h,
         mode=mode, marangoni=mar, np=nP, props=props, endTime=endTime)
S = LE.solve(P)

if os.path.exists(out):
    shutil.rmtree(out)
for d in ["0", "constant", "system"]:
    os.makedirs(os.path.join(out, d))
json.dump(P, open(os.path.join(out, "params.json"), "w"), indent=1)

def w(rel, cls, obj, body):
    with open(os.path.join(out, rel), "w") as f:
        f.write("FoamFile { version 2.0; format ascii; class %s; object %s; }\n" % (cls, obj) + body)

w("system/blockMeshDict", "dictionary", "blockMeshDict", """
scale 1;
vertices ( (%(x0)g %(y0)g 0) (%(x1)g %(y0)g 0) (%(x1)g %(y1)g 0) (%(x0)g %(y1)g 0)
           (%(x0)g %(y0)g %(z)g) (%(x1)g %(y0)g %(z)g) (%(x1)g %(y1)g %(z)g) (%(x0)g %(y1)g %(z)g) );
blocks ( hex (0 1 2 3 4 5 6 7) (%(Nx)d %(N)d 2) simpleGrading (1 1 1) );
boundary
(
    left   { type cyclic; neighbourPatch right; faces ((0 4 7 3)); }
    right  { type cyclic; neighbourPatch left;  faces ((1 2 6 5)); }
    bottom { type wall; faces ((0 1 5 4)); }
    top    { type wall; faces ((3 7 6 2)); }
    back   { type cyclic; neighbourPatch front; faces ((0 3 2 1)); }
    front  { type cyclic; neighbourPatch back;  faces ((4 5 6 7)); }
);
""" % dict(x0=-L, x1=L, y0=-a, y1=b, z=2*h, Nx=Nx, N=N))

# cell centres in blockMesh order (x fastest, then y, then z)
i = np.arange(Nx); j = np.arange(N); k = np.arange(2)
K, J, I = np.meshgrid(k, j, i, indexing="ij")
xc = (-L + (I + 0.5)*h).ravel(); yc = (-a + (J + 0.5)*h).ravel()
T, u, v = LE.fields(S, xc, yc)
alpha = np.where(yc < -0.25*h, 1.0, np.where(yc > 0.25*h, 0.0, 0.5))

def lst(vals, fmt="%.10g"):
    return "nonuniform List<scalar>\n%d\n(\n%s\n)" % (len(vals), "\n".join(fmt % x for x in vals))

cyc = "    \"(left|right|back|front)\" { type cyclic; }\n"
w("0/alpha.water", "volScalarField", "alpha.water", """dimensions [0 0 0 0 0];
internalField %s;
boundaryField
{
%s    "(bottom|top)" { type zeroGradient; }
}
""" % (lst(alpha), cyc))
w("0/T", "volScalarField", "T", """dimensions [0 0 0 1 0];
internalField %s;
boundaryField
{
%s    bottom { type exprFixedValue; valueExpr "%.10g + %.10g*cos(pi()*pos().x()/%.10g)"; value uniform %.10g; }
    top    { type fixedValue; value uniform %.10g; }
}
""" % (lst(T), cyc, Th, T0, L, Th, Tc))
w("0/U", "volVectorField", "U", """dimensions [0 1 -1 0 0];
internalField uniform (0 0 0);
boundaryField
{
%s    "(bottom|top)" { type noSlip; }
}
""" % cyc)
w("0/p_rgh", "volScalarField", "p_rgh", """dimensions [1 -1 -2 0 0];
internalField uniform 0;
boundaryField
{
%s    "(bottom|top)" { type fixedFluxPressure; value uniform 0; }
}
""" % cyc)
w("constant/transportProperties", "dictionary", "transportProperties", """phases (water air);
water { transportModel Newtonian; nu %.10g; rho %g; }
air   { transportModel Newtonian; nu %.10g; rho %g; }
sigma %g;
""" % (mu1/rho1, rho1, mu2/rho2, rho2, sig0))
w("constant/turbulenceProperties", "dictionary", "turbulenceProperties", "simulationType laminar;\n")
w("constant/g", "uniformDimensionedVectorField", "g", "dimensions [0 1 -2 0 0 0 0];\nvalue (0 0 0);\n")
w("constant/kinematicCloudPositions", "vectorField", "kinematicCloudPositions", "0\n(\n)\n")
w("constant/kinematicCloudProperties", "dictionary", "kinematicCloudProperties", """
solution { active true; coupled false; transient yes; cellValueSourceCorrection off; maxCo 0.3;
    interpolationSchemes { rho cell; U cellPoint; mu cell; } integrationSchemes { U Euler; } }
constantProperties { rho0 1000; youngsModulus 1e8; poissonsRatio 0.35; }
subModels
{
    particleForces {}
    injectionModels { model1 { type manualInjection; massTotal 0; parcelBasisType fixed; nParticle 1; SOI 0;
        positionsFile "kinematicCloudPositions"; U0 (0 0 0);
        sizeDistribution { type fixedValue; fixedValueDistribution { value 1e-5; } } } }
    dispersionModel none; patchInteractionModel none; surfaceFilmModel none;
    stochasticCollisionModel none; collisionModel sphereContact;
    sphereContactCoeffs { kn 5e3; e 0.9; mu 0.3; collisionResolutionSteps 20; }
}
cloudFunctions {}
""")
w("constant/resolvedCouplingProperties", "dictionary", "resolvedCouplingProperties", """
// Demonstrated demInterFoam surface-tension setup
curvature paraboloid; surfaceForce potential; faceFraction geometric; nMuSmooth 0;
contactLineForce false; correctNormal false;
capillaryDtCoeff 1;
""")
w("constant/evaporationProperties", "dictionary", "evaporationProperties", """
evaporation false; latentHeat false; solveEnergy true; pressureWork false;
energyForm conservative; kappaInterpolation harmonic;
cpLiquid %g; cpGas %g; kLiquid %g; kGas %g;
""" % (cp, cp, k1, k2))
w("constant/surfaceTensionProperties", "dictionary", "surfaceTensionProperties", """
model linear; T0 %g; dSigmadT %g; marangoni %s; surfaceTemperature %s;
nSmooth %d; liquidDepth %d;
""" % (Tc, sT, "true" if mar else "false", mode, nSmooth, liqDepth))
# sigma0 = case sigma at T0 = Tc: sigma = 0.1 - 2e-3 (T - Tc)
w("system/controlDict", "dictionary", "controlDict", """
application %s;
startFrom latestTime; startTime 0; stopAt endTime; endTime %g;
deltaT 1e-6; writeControl adjustable; writeInterval %g;
purgeWrite 0; writeFormat ascii; writePrecision 12; timeFormat general; timePrecision 8;
runTimeModifiable false;
adjustTimeStep yes; maxCo 0.3; maxAlphaCo 0.3; maxDeltaT 1e-4;
""" % (solver, endTime, endTime/2))
w("system/fvSchemes", "dictionary", "fvSchemes", """
ddtSchemes { default Euler; }
gradSchemes { default Gauss linear; }
divSchemes
{
    default none;
    div(rhoPhi,U) Gauss linearUpwindV grad(U);
    div(rhoCpPhi,T) Gauss linearUpwind grad(T);
    div(rhoPhi,T) Gauss linearUpwind grad(T);
    div(phi,alpha) Gauss vanLeer;
    div(phirb,alpha) Gauss linear;
    div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
""")
w("system/fvSolution", "dictionary", "fvSolution", """
solvers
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
    "T.*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }
}
PIMPLE
{
    momentumPredictor yes; nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0;
    pRefCell 0; pRefValue 0;
}
relaxationFactors { equations { ".*" 1; } }
""")
if solver == "compressibleDemInterFoam":
    # same case for the compressible core: rhoConst phases, absolute p_rgh
    os.remove(os.path.join(out, "constant/transportProperties"))
    w("constant/thermophysicalProperties", "dictionary", "thermophysicalProperties",
      "phases (water air);\npMin 1000;\nsigma %g;\n" % sig0)
    for ph, rho, mu, k in (("water", rho1, mu1, k1), ("air", rho2, mu2, k2)):
        w("constant/thermophysicalProperties." + ph, "dictionary", "thermophysicalProperties." + ph, """
thermoType
{
    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;
}
mixture
{
    specie { molWeight 18; }
    equationOfState { rho %g; }
    thermodynamics { Cp %g; Hf 0; }
    transport { mu %g; Pr %.10g; }
}
""" % (rho, cp, mu, mu*cp/k))
        w("constant/turbulenceProperties." + ph, "dictionary", "turbulenceProperties." + ph,
          "simulationType laminar;\n")
    s0 = open(os.path.join(out, "0/p_rgh")).read().replace("uniform 0", "uniform 101325")
    open(os.path.join(out, "0/p_rgh"), "w").write(s0)
    open(os.path.join(out, "0/p"), "w").write(s0.replace("object p_rgh", "object p")
        .replace("fixedFluxPressure", "calculated"))
    w("0/Yv", "volScalarField", "Yv", """dimensions [0 0 0 0 0];
internalField uniform 0;
boundaryField
{
%s    "(bottom|top)" { type zeroGradient; }
}
""" % cyc)
    s0 = open(os.path.join(out, "system/fvSolution")).read().replace("pRefValue 0", "pRefValue 101325")
    open(os.path.join(out, "system/fvSolution"), "w").write(s0)
    s0 = open(os.path.join(out, "system/fvSchemes")).read().replace(
        "    div(phirb,alpha) Gauss linear;",
        "    div(phirb,alpha) Gauss linear;\n    div(phi,p) Gauss linear;\n    div(rhoPhi,K) Gauss linear;\n"
        "    div(phi,thermo:rho.water) Gauss linear;\n    div(phi,thermo:rho.air) Gauss linear;")
    open(os.path.join(out, "system/fvSchemes"), "w").write(s0)
    s0 = open(os.path.join(out, "constant/evaporationProperties")).read()
    s0 = s0.replace("cpLiquid", "// cpLiquid")
    open(os.path.join(out, "constant/evaporationProperties"), "w").write(s0)
if nP > 1:
    w("system/decomposeParDict", "dictionary", "decomposeParDict", """
numberOfSubdomains %d; method simple; coeffs { n (%d 1 1); }
""" % (nP, nP))
run = "cd ${0%/*} || exit 1\nblockMesh > log.blockMesh 2>&1\n"
if nP > 1:
    run += "decomposePar -force > log.decomposePar 2>&1\nmpirun --oversubscribe -np %d %s -parallel > log.%s 2>&1\nreconstructPar -latestTime > log.reconstructPar 2>&1\n" % (nP, solver, solver)
else:
    run += "%s > log.%s 2>&1\n" % (solver, solver)
with open(os.path.join(out, "Allrun"), "w") as f:
    f.write("#!/bin/sh\n" + run)
os.chmod(os.path.join(out, "Allrun"), 0o755)
print("case", out, "N", N, "h", h, "a", a, "b", b, "u_max exact", np.abs(u).max())
