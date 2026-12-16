#!/usr/bin/env python3
"""Make a compressibleDemInterFoam copy of a demInterFoam case (e.g. the
parallelBoundaryTests particle cases), with constant phase densities
(rhoConst), so both solvers can be compared on the same case:

    python3 to_compressible.py <source case> <new case> [pAbs] [--absolute]

transportProperties (water/air: nu, rho; sigma) becomes thermophysicalProperties
with rhoConst / hConst / const transport; p_rgh stays a gauge pressure and
constant/pRef holds the level pAbs (default 101325 Pa) (with --absolute,
pAbs is added to p_rgh instead, no pRef); T (300 K) and Yv (0) are added with
zeroGradient on non-coupled patches; evaporationProperties switches heat
transfer and evaporation off. Allrun is copied with SOLVER set to
compressibleDemInterFoam. Simple one-line-per-patch boundary files only."""
import sys, os, re, shutil

args = [a for a in sys.argv[1:] if not a.startswith('--')]
gauge = '--absolute' not in sys.argv
src, dst = args[:2]
pAbs = float(args[2]) if len(args) > 2 else 101325.0
if os.path.exists(dst):
    shutil.rmtree(dst)
def ignore(d, names):
    def timeDir(n):
        try:
            float(n); return True
        except ValueError:
            return False
    return [n for n in names if n.startswith(('processor', 'log.')) or timeDir(n)
            or n in ('postProcessing', 'polyMesh')]
shutil.copytree(src, dst, ignore=ignore)
c = os.path.join(dst, 'constant')
os.makedirs(os.path.join(c, 'polyMesh'), exist_ok=True)
pm = os.path.join(src, 'constant', 'polyMesh', 'blockMeshDict')
if os.path.exists(pm):
    shutil.copy2(pm, os.path.join(c, 'polyMesh'))

def hdr(obj, cls='dictionary'):
    return f"FoamFile {{ version 2.0; format ascii; class {cls}; object {obj}; }}\n"

tp = open(os.path.join(c, 'transportProperties')).read()
phases = re.search(r'phases\s*\((\w+)\s+(\w+)\)', tp).groups()
sigma = re.search(r'^sigma\s+([^;]+);', tp, re.M).group(1)
os.remove(os.path.join(c, 'transportProperties'))
open(os.path.join(c, 'thermophysicalProperties'), 'w').write(
    hdr('thermophysicalProperties')
    + f"phases ({phases[0]} {phases[1]});\npMin 1000;\nsigma {sigma};\n")
props = {phases[0]: (18.015, 4180, 0.6), phases[1]: (28.96, 1007, 0.0263)}
for ph in phases:
    blk = re.search(ph + r'\s*\{([^}]*)\}', tp).group(1)
    nu = float(re.search(r'nu\s+([^;]+);', blk).group(1))
    rho = float(re.search(r'rho\s+([^;]+);', blk).group(1))
    W, cp, k = props[ph]
    mu = nu*rho
    open(os.path.join(c, f'thermophysicalProperties.{ph}'), 'w').write(
        hdr(f'thermophysicalProperties.{ph}') +
        "thermoType\n{\n    type heRhoThermo; mixture pureMixture; transport const; thermo hConst;\n"
        "    equationOfState rhoConst; specie specie; energy sensibleInternalEnergy;\n}\n"
        "mixture\n{\n"
        f"    specie {{ molWeight {W}; }}\n"
        f"    equationOfState {{ rho {rho:g}; }}\n"
        f"    thermodynamics {{ Cp {cp}; Hf 0; }}\n"
        f"    transport {{ mu {mu:.10g}; Pr {mu*cp/k:.10g}; }}\n}}\n")
    shutil.copy2(os.path.join(c, 'turbulenceProperties'),
                 os.path.join(c, f'turbulenceProperties.{ph}'))
open(os.path.join(c, 'evaporationProperties'), 'w').write(
    hdr('evaporationProperties') + "evaporation false;\nlatentHeat false;\nsolveEnergy false;\n")

# ---- 0.orig: absolute p_rgh, and p, T, Yv
z = os.path.join(dst, '0.orig')
prgh = open(os.path.join(z, 'p_rgh')).read()
if gauge:
    # p_rgh stays a gauge pressure; the level goes in constant/pRef
    open(os.path.join(c, 'pRef'), 'w').write(
        hdr('pRef', 'uniformDimensionedScalarField')
        + f"dimensions [1 -1 -2 0 0 0 0];\nvalue {pAbs:g};\n")
else:
    prgh = re.sub(r'uniform\s+0(\.0*)?\s*;', f'uniform {pAbs:g};', prgh)
    open(os.path.join(z, 'p_rgh'), 'w').write(prgh)
keep = ('cyclic', 'empty', 'symmetry', 'symmetryPlane', 'wedge', 'processor', 'cyclicAMI')

def scalar_field(obj, dims, val, other):
    lines = []
    body = re.search(r'boundaryField\s*\{(.*)\}', prgh, re.S).group(1)
    for m in re.finditer(r'^\s*("[^"]*"|\S+)\s*\{([^}]*)\}', body, re.M):
        name, b = m.groups()
        t = re.search(r'type\s+(\w+)', b).group(1)
        lines.append(f"    {name} {{ type {t}; }}" if t in keep else f"    {name} {other}")
    return (hdr(obj, 'volScalarField') + f"dimensions {dims};\ninternalField uniform {val:g};\n"
            "boundaryField\n{\n" + "\n".join(lines) + "\n}\n")

open(os.path.join(z, 'p'), 'w').write(scalar_field(
    'p', '[1 -1 -2 0 0 0 0]', pAbs, f"{{ type calculated; value uniform {pAbs:g}; }}"))
open(os.path.join(z, 'T'), 'w').write(scalar_field(
    'T', '[0 0 0 1 0 0 0]', 300, "{ type zeroGradient; }"))
open(os.path.join(z, 'Yv'), 'w').write(scalar_field(
    'Yv', '[0 0 0 0 0 0 0]', 0, "{ type zeroGradient; }"))

# ---- system: schemes and solvers the compressible solver needs
fs = os.path.join(dst, 'system', 'fvSchemes')
s = open(fs).read()
extra = ["div(rhoPhi,T) Gauss linearUpwind grad(T);", "div(rhoCpPhi,T) Gauss linearUpwind grad(T);",
         "div(alphaRhoPhi2,Yv) Gauss linearUpwind grad(Yv);", "div(phi,p) Gauss linear;",
         "div(rhoPhi,K) Gauss linear;"] + [f"div(phi,thermo:rho.{ph}) Gauss linear;" for ph in phases]
s = re.sub(r'(divSchemes\s*\{)', r'\1\n    ' + '\n    '.join(extra), s, count=1)
open(fs, 'w').write(s)
fs = os.path.join(dst, 'system', 'fvSolution')
s = open(fs).read()
if '(T|Yv)' not in s:
    s = re.sub(r'(solvers\s*\{)', r'\1\n    "(T|Yv).*" { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }',
               s, count=1)
open(fs, 'w').write(s)
fc = os.path.join(dst, 'system', 'controlDict')
s = open(fc).read()
s = re.sub(r'^application\s+\w+;', 'application compressibleDemInterFoam;', s, flags=re.M)
open(fc, 'w').write(s)

a = os.path.join(dst, 'Allrun')
if os.path.exists(a):
    s = open(a).read().replace('SOLVER=${SOLVER:-demInterFoam}', 'SOLVER=${SOLVER:-compressibleDemInterFoam}')
    open(a, 'w').write(s)
print('to_compressible:', dst)
