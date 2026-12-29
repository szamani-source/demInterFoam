#!/usr/bin/env python3
"""Nesic & Vodnik (1991) colloidal-silica drop (M4 validation): a 1.96 mm
drop of 30 wt% colloidal silica (16 nm, volume fraction 0.163) held in a
hot air stream, continuum suspension method (the particles are colloidal:
explicit DEM cannot hold ~1e16 of them). Data: nesic_vodnik_data.json,
extracted from the vector figures of Bhattacharjee & Gnanaskandan (2024,
arXiv 2402.13480).

Usage: mknv.py <out> [case=101|178] [F=100] [cpr=8] [nProcs=4] [endReal=90]
               [cMax=0.64] [DB=SE] [crust=1] [diffusionExponent=1.5]
               [knudsen=0] [crustEvap=0] [radiation=0] [emissivity=0.95]
               [suction=0] [suctionSolids=carry] [boiling=0] [waterLimit=0]
               [crustMinSolids=0] [resuspendTraces=0] [holdCrustVolume=0]

F    : drying acceleration as in cases/dryingDrop (liquid density / F,
       liquid viscosity kept). Real time = F x simulated time. Kept by the
       scaling: gas-side Re, Pr, Sc, Sh, Nu, wet-bulb temperature, Biot
       number, capillary and Weber numbers; liquid heating and recession
       are both F times faster. The solids diffusivity DBrownian is
       multiplied by F so the drying Peclet number R Rdot / D is kept
       (see docs/nesicVodnik/README.md for the full argument).
knudsen, crustEvap: crust drying physics of the suspension module
       (Knudsen diffusion in the 16 nm pores; meniscus flux limited by the
       crust pore factor). radiation: grey exchange with surroundings at
       the air temperature (heated duct), emissivity as given.
suction: capillary suction through the crust (v0.7.1): the crust gives back
       the liquid that evaporates from it, drained from the core (a void
       opens at the centre), capped by the Darcy flow that the pore
       capillary pressure can drive (suctionScale = F, sigma as the drop).
waterLimit: evaporation of a cell stops when its liquid fraction reaches the
       solids volume it holds (v0.7.2): the drop dries to its solids mass,
       dry cells keep their solids as a dry porous cake.
crustMinSolids: crust drag and pore factors only where the crust solids
       are at least this fraction of cLock cMax. 0 = every cell (as the
       cluster runs of Dec 2026); 0.1 keeps the solid traces that the
       receding surface leaves in the gas from stopping the air flow.
resuspendTraces: deposits below that level are traces, not crust: liquid
       picks them up again instead of losing its solids to them (needs
       crustMinSolids > 0; without it solids pile up and lock too early).
holdCrustVolume: the VoF advection cannot carry the volume of immobile
       solids out of a crust cell, so the drop ends at its solids mass.
boiling: bulk boiling of liquid above the boiling point (v0.7.1), vapour
       vented through the gas side.
DB   : Brownian diffusivity of the solids in the real drop; SE = Stokes-
       Einstein of a 16 nm sphere in water at the wet-bulb temperature.
Builds on the validated demInterFoam defaults (paraboloid curvature,
potential force, geometric PLIC face fraction) written by tools/evap/mkcase.py.
"""
import json, math, os, re, shutil, subprocess, sys
here = os.path.dirname(os.path.abspath(__file__))
tools = os.path.join(here, "..", "..", "tools", "evap")
out = sys.argv[1]
opt = dict(a.split("=", 1) for a in sys.argv[2:])
case = opt.get("case", "101")
F = float(opt.get("F", 100)); cpr = int(opt.get("cpr", 8)); nP = int(opt.get("nProcs", 4))
endReal = float(opt.get("endReal", 90))

# Experiment (Nesic & Vodnik 1991, conditions as in Bhattacharjee 2024)
if case == "101":
    R0, TG, U, TL, RH = 0.98e-3, 374.15, 1.73, 302.95, 0.004
else:
    R0, TG, U, TL, RH = 0.96e-3, 451.15, 2.5, 290.15, 0.0375*0  # RH not stated: dry
w0, rhoS = 0.3, 2200.0
# water near the wet bulb (~33 C at 101 C air, ~48 C at 178 C air)
Twb = 306.5 if case == "101" else 321.0
rhoW, muW, kL = (994.5, 0.745e-3, 0.62) if case == "101" else (988.9, 0.56e-3, 0.64)
phi0 = (w0/rhoS)/(w0/rhoS + (1 - w0)/rhoW)
cpL = ((1 - phi0)*rhoW*4180 + phi0*rhoS*730)/rhoW   # slurry heat capacity per water mass basis
# gas: air at the film temperature (1/3 rule)
Tf = Twb + (TG - Twb)/3
rhoG = 101325*28.96/(8314.46*Tf)
muG = 1.716e-5*(Tf/273.15)**1.5*(273.15 + 110.4)/(Tf + 110.4)
kG = 0.0241*(Tf/273.15)**0.81
Dv = 2.6e-5*(Tf/298.15)**1.75
# inlet vapour mass fraction from RH at TG
def psat(T):  # IAPWS-IF97 region 4, Pa
    n = [0.11670521452767e4, -0.72421316703206e6, -0.17073846940092e2, 0.12020824702470e5,
         -0.32325550322333e7, 0.14915108613530e2, -0.48232657361591e4, 0.40511340542057e6,
         -0.23855557567849, 0.65017534844798e3]
    th = T + n[8]/(T - n[9]); A = th*th + n[0]*th + n[1]; B = n[2]*th*th + n[3]*th + n[4]
    C = n[5]*th*th + n[6]*th + n[7]
    return (2*C/(-B + math.sqrt(B*B - 4*A*C)))**4*1e6
pv = RH*min(psat(TG), 101325)
Yinf = 18.015*pv/(18.015*pv + 28.96*(101325 - pv))
sigma = 0.0705
# drag of the held drop -> initial holding acceleration guess
Re = rhoG*U*2*R0/muG
Cd = 24/Re*(1 + 0.15*Re**0.687)
g0 = -0.5*rhoG*U**2*Cd*math.pi*R0**2/(rhoW/F*4/3*math.pi*R0**3)
kB = 1.380649e-23; aP = 8e-9
DB = float(opt["DB"]) if "DB" in opt and opt["DB"] != "SE" else kB*Twb/(6*math.pi*muW*aP)
endT = endReal/F
h = R0/cpr
dt0 = 0.2*h/U
P = dict(R=R0, cpr=cpr, Lu=5*R0, Ld=12*R0, Ls=5*R0, nUp=int(1.3*cpr), nDown=int(2.2*cpr), nSide=int(1.3*cpr),
         rhoL=rhoW, cpL=cpL, kL=kL, muL=muW, rhoG=rhoG, cpG=1007.0, kG=kG, muG=muG,
         TL=TL, TG=TG, Yinf=Yinf, sigma=sigma, Uinf=U,
         endTime=endT, dt=dt0, writeInterval=endT/30, maxCo=0.25, adjust=True,
         nProcs=nP, decomp="scotch 1" if nP > 1 else "simple (1 1 1)",
         evap=dict(evaporation="true", latentHeat="true", solveEnergy="true", D0=Dv, nD=0, TD0=Tf,
                   pSatModel="IAPWS"),
         hold=dict(active="true", mode="force", direction="(1 0 0)", origin="(0 0 0)",
                   tau=2e-3/math.sqrt(F/100.0), g0=g0))
tmp = out + "_comp"
for d in (tmp, out, out + "_compressible"):
    if os.path.exists(d):
        shutil.rmtree(d)
subprocess.check_call([sys.executable, os.path.join(tools, "mkcase.py"), tmp, "--geom", "stream3D",
                       "--json", json.dumps(P)])
subprocess.check_call([sys.executable, os.path.join(tools, "to_incompressible.py"), tmp, out])
if opt.get("keepComp", "0") == "1":
    # keep the compressibleDemInterFoam form too (cross-checks)
    shutil.copytree(tmp, out + "_compressible")
shutil.rmtree(tmp)
if nP > 1:
    open(os.path.join(out, "system/decomposeParDict"), "w").write(
        "FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\n"
        "numberOfSubdomains %d;\nmethod scotch;\n" % nP)

def sub(rel, pat, rep):
    p = os.path.join(out, rel); s = open(p).read()
    s2, n = re.subn(pat, rep, s, flags=re.M)
    if n == 0:
        raise SystemExit("no match for %s in %s" % (pat, rel))
    open(p, "w").write(s2)

# drying acceleration (as cases/dryingDrop/mkcase.py accel=rho)
tp = open(os.path.join(out, "constant/transportProperties")).read()
m = re.search(r"water \{[^}]*nu ([^;]*); rho ([^;]*);", tp)
nuL, rhoL = float(m.group(1)), float(m.group(2))
sub("constant/transportProperties", r"(water \{[^}]*)nu [^;]*; rho [^;]*;",
    r"\g<1>nu %.10g; rho %.10g;" % (nuL*F, rhoL/F))
with open(os.path.join(out, "constant/evaporationProperties"), "a") as fe:
    fe.write("liquidSink sharp;\n")
    if opt.get("crust", "1") == "1":
        fe.write("residualEvaporation true;\n")
    if opt.get("boiling", "0") == "1":
        fe.write("boiling { active true; }\n")
    if opt.get("radiation", "0") == "1":
        fe.write("radiation { active true; emissivity %s; Tsurroundings %.6g; }\n"
                 % (opt.get("emissivity", "0.95"), TG))
# continuum suspension (as cases/dryingDrop/mkcont.py) + Brownian diffusivity
crust = opt.get("crust", "1") == "1"
open(os.path.join(out, "constant/suspensionProperties"), "w").write(
    "FoamFile { version 2.0; format ascii; class dictionary; object suspensionProperties; }\n"
    "cMax %s;\nc0 %.6g;\nu0 (0 0 0);\nnRZ 4.48;\nD0 %g;\nbeta 3;\nDBrownian %.6g;\npackEps 0.01;\n"
    "viscosity true;\nmuCap 1e3;\n" % (opt.get("cMax", "0.64"), phi0, 1e-9*F, DB*F)
    + ("crust true;\ncLock 0.95;\ndCrust 16e-9;\ndarcy true;\ndiffusionExponent %s;\n"
       % opt.get("diffusionExponent", "1.5") if crust else "")
    + ("knudsen true;\nmolWeightVapour 18.015;\n" if crust and opt.get("knudsen", "0") == "1" else "")
    + ("crustLimitedEvaporation true;\n" if crust and opt.get("crustEvap", "0") == "1" else "")
    + ("capillarySuction true;\nsuctionSigma %g;\nsuctionScale %g;\nsuctionSolids %s;\n"
       % (sigma, F, opt.get("suctionSolids", "carry")) if crust and opt.get("suction", "0") == "1" else "")
    + ("crustMinSolids %s;\n" % opt["crustMinSolids"] if crust and "crustMinSolids" in opt else "")
    + ("resuspendTraces true;\n" if crust and opt.get("resuspendTraces", "0") == "1" else "")
    + ("holdCrustVolume true;\n" if crust and opt.get("holdCrustVolume", "0") == "1" else "")
    + ("waterLimit true;\n" if crust and opt.get("waterLimit", "0") == "1" else ""))
with open(os.path.join(out, "constant/resolvedCouplingProperties"), "a") as fr:
    fr.write("unresolved false;\ncapillaryDtCoeff 1;\n")
fs = open(os.path.join(out, "system/fvSchemes")).read()
sub("system/fvSchemes", r"(divSchemes\s*\{)",
    r"\1\n    div(phiLS,cS) Gauss upwind;\n    div(phiSettle,cS) Gauss upwind;")
sub("system/fvSchemes", r"(laplacianSchemes\s*\{)",
    r"\1\n    laplacian(Df,cS) Gauss linear corrected;\n    laplacian(muSuspension,U) Gauss linear corrected;")
if "alphaRhoPhic" not in fs:
    sub("system/fvSchemes", r"^(\s*)div\(rhoPhi,U\)(.*)$", r"\1div(rhoPhi,U)\2\n\1div(alphaRhoPhic,U)\2")
sub("system/fvSolution", r"(solvers\s*\{)",
    r"\1\n    cS { solver PBiCGStab; preconditioner DILU; tolerance 1e-14; relTol 0; }")
sub("system/fvSolution", r"momentumPredictor\s+\w+", "momentumPredictor no")
sub("system/controlDict", r"maxDeltaT [^;]*;", "maxDeltaT %g;" % (4*dt0))
pj = json.load(open(os.path.join(out, "params.json")))
pj.update(rhoL=rhoL/F, method="cont", F=F, phi0=phi0, wSolids=w0, rhoS=rhoS, DB=DB, case=case,
          rhoWreal=rhoW, endReal=endReal, Twb=Twb, Re=Re, Tf=Tf)
json.dump(pj, open(os.path.join(out, "params.json"), "w"), indent=1)
print("NV %s: R0 %.3g mm phi0 %.4f Re %.1f rhoG %.3f muG %.3g kG %.4f Dv %.3g Yinf %.3g DB %.3g g0 %.1f dt0 %.2g end %.3g s"
      % (case, R0*1e3, phi0, Re, rhoG, muG, kG, Dv, Yinf, DB, g0, dt0, endT))
nm = os.path.basename(os.path.normpath(out))
run = ("/root/dem/of.sh \"cd /dem/runs/%s && decomposePar -force > log.decomposePar 2>&1 && "
       "mpirun -np %d demInterFoam -parallel > log.demInterFoam 2>&1\"\n" % (nm, nP)) if nP > 1 else \
      "/root/dem/of.sh \"cd /dem/runs/%s && demInterFoam > log.demInterFoam 2>&1\"\n" % nm
open(os.path.join(out, "Allrun"), "w").write(
    "#!/bin/sh\ncd ${0%%/*} || exit 1\n"
    "/root/dem/of.sh \"cd /dem/runs/%s && ./Allpre && postProcess -func writeCellCentres -time 0 > log.C 2>&1"
    " && postProcess -func writeCellVolumes -time 0 > log.V 2>&1\"\n"
    "python3 /home/user/deminterfoam/tools/evap/ellipsoidAlpha.py . 0\n"
    "python3 /home/user/deminterfoam/tools/evap/initT.py .\n"
    "mkdir -p post && mv 0/C 0/Cx 0/Cy 0/Cz 0/V post/ 2>/dev/null\n" % nm + run)
os.chmod(os.path.join(out, "Allrun"), 0o755)
