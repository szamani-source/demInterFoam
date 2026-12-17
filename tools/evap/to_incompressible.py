#!/usr/bin/env python3
"""Make a demInterFoam (incompressible) copy of a compressibleDemInterFoam
verification case written by mkcase.py, for constant-density cases
(gasEoS rhoConst). Phase properties come from params.json:

    python3 to_incompressible.py <source case> <new case> [rhoG]

Giving rhoG converts a perfect-gas case: the gas density is held at rhoG and
the diffusivity exponent nD is set to 0, so rho*D keeps the value it has at
TD0 in the perfect-gas case (where rho*D is constant for nD 1).

The copy runs the same heat transfer / evaporation modules from
libdemModules, switched on by the same constant/evaporationProperties, with
cpLiquid, cpGas, kLiquid, kGas added. Run it with <new case>/Allrun."""
import sys, os, json, shutil, re

src, dst = sys.argv[1:3]
P = json.load(open(os.path.join(src, 'params.json')))
rhoG = float(sys.argv[3]) if len(sys.argv) > 3 else None
if rhoG is None and P.get('gasEoS', 'rhoConst') != 'rhoConst':
    sys.exit('to_incompressible: perfect-gas case, give the constant gas density rhoG')
if rhoG is not None:
    if P['evap'] and float(P['evap'].get('nD', 0)) not in (0, 1):
        sys.exit('to_incompressible: rhoG override needs nD 0 or 1')
    P['gasEoS'] = 'rhoConst'; P['rhoG'] = rhoG
    if P['evap']:
        P['evap']['nD'] = 0

if os.path.exists(dst):
    shutil.rmtree(dst)
os.makedirs(dst)
for d in ('0.orig', 'constant', 'system'):
    shutil.copytree(os.path.join(src, d), os.path.join(dst, d),
                    ignore=shutil.ignore_patterns('polyMesh'))
shutil.copy2(os.path.join(src, 'Allpre'), dst)
json.dump(P, open(os.path.join(dst, 'params.json'), 'w'), indent=1)
for f in ('V.npy',):
    if os.path.exists(os.path.join(src, f)):
        shutil.copy2(os.path.join(src, f), dst)
os.makedirs(os.path.join(dst, 'constant', 'polyMesh'), exist_ok=True)

c = os.path.join(dst, 'constant')
for f in os.listdir(c):
    if f.startswith('thermophysicalProperties') or f.startswith('turbulenceProperties.'):
        os.remove(os.path.join(c, f))
p0 = os.path.join(dst, '0.orig', 'p')
if os.path.exists(p0):
    os.remove(p0)

open(os.path.join(c, 'transportProperties'), 'w').write(
    "FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }\n"
    "phases (water air);\n"
    f"water {{ transportModel Newtonian; nu {P['muL']/P['rhoL']:.10g}; rho {P['rhoL']:g}; }}\n"
    f"air   {{ transportModel Newtonian; nu {P['muG']/P['rhoG']:.10g}; rho {P['rhoG']:g}; }}\n"
    f"sigma {P['sigma']:g};\n")
if not os.path.exists(os.path.join(c, 'turbulenceProperties')):
    open(os.path.join(c, 'turbulenceProperties'), 'w').write(
        "FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }\n"
        "simulationType laminar;\n")

# cases made before the solver merge lack the coupling / cloud files
tdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'templates')
for f in os.listdir(tdir):
    if not os.path.exists(os.path.join(c, f)):
        shutil.copy2(os.path.join(tdir, f), c)
rc = os.path.join(c, 'resolvedCouplingProperties')
if not os.path.exists(rc):
    # demInterFoam's validated interface setup, as mkcase.py writes it
    itf = dict(curvature='paraboloid', surfaceForce='potential',
               faceFraction='geometric', nMuSmooth=0,
               contactLineForce='false', correctNormal='false')
    itf.update(P.get('interface', {}))
    open(rc, 'w').write(
        "FoamFile { version 2.0; format ascii; class dictionary; object resolvedCouplingProperties; }\n"
        + ''.join(f"{k} {v};\n" for k, v in itf.items()))

ep = os.path.join(c, 'evaporationProperties')
s = open(ep).read() if os.path.exists(ep) else \
    "FoamFile { version 2.0; format ascii; class dictionary; object evaporationProperties; }\n"
if rhoG is not None:
    s = re.sub(r'\bnD\s+[^;]*;', 'nD 0;', s)
s += f"\ncpLiquid {P['cpL']:g}; cpGas {P['cpG']:g}; kLiquid {P['kL']:g}; kGas {P['kG']:g};\n"
open(ep, 'w').write(s)

fs = os.path.join(dst, 'system', 'fvSolution')
s = open(fs).read()
if 'isoAdvector' not in s:
    s = re.sub(r'reconstructionScheme\s+\w+;',
               'isoAdvector yes; MULESCorr yes; reconstructionScheme plicRDFperiodic;', s, count=1)
if 'pRefCell' not in s:
    s = re.sub(r'PIMPLE\s*\{', 'PIMPLE\n{ pRefCell 0; pRefValue 0;', s, count=1)
if 'phiIB' not in s:
    s = s.replace('"U.*"', 'phiIB { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }\n    "U.*"', 1)
open(fs, 'w').write(s)

name = os.path.basename(os.path.abspath(dst))
allrun = os.path.join(dst, 'Allrun')
open(allrun, 'w').write(f"""#!/bin/sh
# run on the host: ofdev container for OpenFOAM, host python for initT
cd ${{0%/*}} || exit 1
/root/dem/of.sh "cd /dem/runs/{name} && ./Allpre"
python3 /home/user/deminterfoam/tools/evap/initT.py .
/root/dem/of.sh "cd /dem/runs/{name} && demInterFoam > log.demInterFoam 2>&1"
""")
os.chmod(allrun, 0o755)
print('to_incompressible:', dst)
