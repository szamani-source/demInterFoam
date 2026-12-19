#!/usr/bin/env python3
"""Build Paper 1 verification cases from the validated resolved setup
(cases/waterEntryComparison/anim_res: paraboloid curvature, contact-angle ghost
points, CSF on fine meshes or the potential force, PLIC/geometric face fraction).

usage: mkcase.py <kind> <dir> key=value ...
kinds: floating   (g = 0 floating sphere, contact angle)
       drop       (static drop, Laplace pressure)
       tencate    (settling sphere, ten Cate et al. 2002 E1-E4)
       entry      (sphere entering water, prescribed release speed)
"""
import os, sys, shutil

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.join(HERE, '..', 'waterEntryComparison', 'anim_res')

HDR = 'FoamFile { version 2.0; format ascii; class %s; object %s; }\n'


def w(case, rel, text, cls='dictionary'):
    p = os.path.join(case, rel)
    os.makedirs(os.path.dirname(p), exist_ok=True)
    with open(p, 'w') as f:
        f.write(HDR % (cls, os.path.basename(rel)) + text)


def block(case, lo, hi, n, sym=False):
    (x0, y0, z0), (x1, y1, z1) = lo, hi
    v = '(%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g) (%g %g %g)' % (
        x0, y0, z0, x1, y0, z0, x1, y1, z0, x0, y1, z0, x0, y0, z1, x1, y0, z1, x1, y1, z1, x0, y1, z1)
    w(case, 'system/blockMeshDict',
      ('scale 1;\nvertices ( %s );\nblocks ( hex (0 1 2 3 4 5 6 7) (%d %d %d) simpleGrading (1 1 1) );\n'
      % (v, n[0], n[1], n[2]))
      + ('boundary ( walls { type wall; faces ( (1 2 6 5) (3 7 6 2) (4 5 6 7) ); }\n'
         '           symX { type symmetryPlane; faces ( (0 4 7 3) ); }\n'
         '           symY { type symmetryPlane; faces ( (0 1 5 4) ); }\n'
         '           symZ { type symmetryPlane; faces ( (0 3 2 1) ); } );\n' if sym else
         'boundary ( walls { type wall; faces ( (0 4 7 3) (1 2 6 5) (0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7) ); } );\n'))
    if sym:
        for f, bc in (('U', 'noSlip'), ('alpha.water', 'zeroGradient'), ('p_rgh', 'fixedFluxPressure; value uniform 0')):
            p = os.path.join(case, '0.orig', f)
            t = open(p).read().replace('boundaryField { walls { type %s; } }' % bc,
                                       'boundaryField { walls { type %s; } "sym.*" { type symmetryPlane; } }' % bc)
            open(p, 'w').write(t)


def control(case, end, wi, dtmax=1e-4, maxCo=0.5, fmt='ascii', app='demInterFoam'):
    w(case, 'system/controlDict', f'''application {app};
startFrom latestTime; startTime 0; stopAt endTime; endTime {end}; deltaT {min(1e-5, dtmax)};
writeControl adjustable; writeInterval {wi}; purgeWrite 0; writeFormat {fmt}; writePrecision 10;
timeFormat general; timePrecision 10; runTimeModifiable yes; adjustTimeStep yes;
maxCo {maxCo}; maxAlphaCo {maxCo}; maxDeltaT {dtmax};
''')


def rcp(case, extra):
    d = dict(contactAngle=90, nSample=5, nExtrapolation=2, projection='true', maxParticleCo=0.2,
             contactLineForce='true', correctNormal='false', extrapolation='fujita', nPseudo=30,
             curvature='paraboloid', contactGhost='true', surfaceForce='csf', faceFraction='geometric',
             nMuSmooth=0, paraboloidAlphaTol=0.05, projectedFitPoints='true')
    d.update(extra)
    w(case, 'constant/resolvedCouplingProperties', ''.join(f'{k} {v};\n' for k, v in d.items()))


def cloud(case, rho, d, U0=(0, 0, 0), pos=()):
    s = open(os.path.join(BASE, 'constant/kinematicCloudProperties')).read()
    s = s.replace('rho0            2500', f'rho0            {rho}')
    s = s.replace('U0              (0 0 -0.3)', 'U0              (%g %g %g)' % tuple(U0))
    s = s.replace('value 0.005;', f'value {d};')
    open(os.path.join(case, 'constant/kinematicCloudProperties'), 'w').write(s)
    w(case, 'constant/kinematicCloudPositions',
      '( ' + ' '.join('(%.9g %.9g %.9g)' % p for p in pos) + ' )\n', 'vectorField')


def transport(case, nuL, rhoL, nuG, rhoG, sigma):
    w(case, 'constant/transportProperties',
      f'phases (water air);\nwater {{ transportModel Newtonian; nu {nuL}; rho {rhoL}; }}\n'
      f'air   {{ transportModel Newtonian; nu {nuG}; rho {rhoG}; }}\nsigma {sigma};\n')


def gravity(case, g):
    w(case, 'constant/g', 'dimensions [0 1 -2 0 0 0 0]; value (0 0 %g);\n' % g,
      'uniformDimensionedVectorField')


def setfields_box(case, zlevel):
    w(case, 'system/setFieldsDict', 'defaultFieldValues ( volScalarFieldValue alpha.water 0 );\n'
      'regions ( boxToCell { box (-1 -1 -1) (1 1 %.9g); fieldValues ( volScalarFieldValue alpha.water 1 ); } );\n' % zlevel)


def base(case):
    if os.path.exists(case):
        shutil.rmtree(case)
    shutil.copytree(BASE, case)
    for f in ('system/setAlphaFieldDict',):
        p = os.path.join(case, f)
        if os.path.exists(p):
            os.remove(p)


def decompose(case, n):
    w(case, 'system/decomposeParDict', f'numberOfSubdomains {n};\nmethod scotch;\n')


def allrun(case, setf, np=1):
    pre = 'blockMesh > log.blockMesh 2>&1\n'
    if setf == 'box':
        pre += 'setFields > log.setFields 2>&1\n'
    elif setf == 'sphere':
        pre += 'setAlphaField > log.setAlphaField 2>&1\n'
    run = 'demInterFoam > log.demInterFoam 2>&1\n'
    if np > 1:
        pre += 'decomposePar -force > log.decomposePar 2>&1\n'
        run = f'mpirun -np {np} demInterFoam -parallel > log.demInterFoam 2>&1\n'
    w_ = os.path.join(case, 'Allrun')
    open(w_, 'w').write('#!/bin/bash\ncd "${0%/*}" || exit 1\nif [ ! -d 0 ]; then\ncp -r 0.orig 0\n'
                        + pre + 'fi\n' + run)
    os.chmod(w_, 0o755)


def floating(case, dh=10, theta=60, start='above', L=0.01, d=0.005, zi=None, end=0.3, np=1, **kw):
    """Floating sphere, g = 0. Equilibrium z_c - z_i = -R cos(theta)."""
    base(case)
    n = int(round(L / (d / dh)))
    h = L / n
    zi = zi if zi is not None else 0.5 * L + 0.2 * h      # interface off the cell faces
    R = d / 2
    import math
    zeq = -R * math.cos(math.radians(theta))
    # 'above': start from the side the sphere must move down to, 'below' the other side
    # start a full R/2 beyond the equilibrium on either side
    zc0 = zi + (zeq + 0.5 * R if start == 'above' else zeq - 0.5 * R)
    block(case, (0, 0, 0), (L, L, L), (n, n, n))
    control(case, end, end / 30)
    rcp(case, dict(contactAngle=theta, **kw))
    cloud(case, 1000, d, pos=[(L / 2, L / 2, zc0)])
    transport(case, 5e-5, 1000, 1.5e-5, 1.2, 0.07)
    gravity(case, 0)
    setfields_box(case, zi)
    if np > 1:
        decompose(case, np)
    allrun(case, 'box', np)
    open(os.path.join(case, 'case.info'), 'w').write(
        f'kind floating\ndh {dh}\ntheta {theta}\nstart {start}\nzi {zi}\nzeq {zeq}\nzc0 {zc0}\nn {n}\nL {L}\nR {R}\n')


def drop(case, dh=10, R=0.0025, L=0.004, force='csf', end=0.05, sigma=0.07, nuL=1.004e-6, rhoL=1000,
         **kw):
    """Static drop (no particles), one octant with three symmetry planes; dp = 2 sigma / R.
    dh = drop diameter / cell size. Time step <= 0.5 x the capillary limit."""
    import math
    base(case)
    n = int(round(L / (2 * R / dh)))
    h = L / n
    block(case, (0, 0, 0), (L, L, L), (n, n, n), sym=True)
    dtc = math.sqrt(0.5 * (rhoL + 1.2) * h ** 3 / (2 * math.pi * sigma))
    control(case, end, end / 10, dtmax=min(1e-4, 0.5 * dtc))
    extra = dict(surfaceForce=force)
    if force == 'potential':
        extra['nMuSmooth'] = 2
    extra.update(kw)
    rcp(case, extra)
    cloud(case, 2500, 0.001, pos=[])
    transport(case, nuL, rhoL, 1.5e-5, 1.2, sigma)
    gravity(case, 0)
    w(case, 'system/setAlphaFieldDict', f'field alpha.water; type sphere; origin (0 0 0); radius {R};\n')
    allrun(case, 'sphere')
    open(os.path.join(case, 'case.info'), 'w').write(f'kind drop\ndh {dh}\nR {R}\nforce {force}\nn {n}\nL {L}\nsigma {sigma}\n')


def tencate(case, run='E4', nx=40, end=1.5, np=1, **kw):
    """ten Cate et al. 2002: 15 mm nylon sphere (1120 kg/m3) in a 100x100x160 mm box of silicon oil."""
    oil = {'E1': (970, 373e-3), 'E2': (965, 212e-3), 'E3': (962, 113e-3), 'E4': (960, 58e-3)}[run]
    rhof, mu = oil
    base(case)
    nz = int(round(nx * 1.6))
    block(case, (0, 0, 0), (0.1, 0.1, 0.16), (nx, nx, nz))
    control(case, end, 0.05, dtmax=2e-3, fmt='binary')
    rcp(case, dict(contactLineForce='false', **kw))
    cloud(case, 1120, 0.015, pos=[(0.05, 0.05, 0.1275)])
    transport(case, mu / rhof, rhof, mu / rhof, rhof, 0)
    gravity(case, -9.81)
    w(case, 'system/setFieldsDict', 'defaultFieldValues ( volScalarFieldValue alpha.water 1 );\nregions ( );\n')
    if np > 1:
        decompose(case, np)
    allrun(case, 'box', np)
    open(os.path.join(case, 'case.info'), 'w').write(f'kind tencate\nrun {run}\nnx {nx}\nrhof {rhof}\nmu {mu}\n')


def entry(case, dh=10, U0=2.0, theta=20, d=0.005, rhop=2500, Lx=0.04, Lz=0.04, zi=0.025, z0=None,
          end=0.03, np=1, **kw):
    """Sphere entering water. Domain Lx x Lx x Lz, interface at zi."""
    base(case)
    h = d / dh
    nx, nz = int(round(Lx / h)), int(round(Lz / h))
    block(case, (-Lx / 2, -Lx / 2, 0), (Lx / 2, Lx / 2, Lz), (nx, nx, nz))
    control(case, end, end / 30)
    rcp(case, dict(contactAngle=theta, **kw))
    z0 = z0 if z0 is not None else zi + d / 2 + 2 * h
    cloud(case, rhop, d, U0=(0, 0, -U0), pos=[(0, 0, z0)])
    transport(case, 1.004e-6, 998, 1.5e-5, 1.2, 0.072)
    gravity(case, -9.81)
    setfields_box(case, zi)
    if np > 1:
        decompose(case, np)
    allrun(case, 'box', np)
    open(os.path.join(case, 'case.info'), 'w').write(f'kind entry\ndh {dh}\nU0 {U0}\ntheta {theta}\nzi {zi}\n')


if __name__ == '__main__':
    kind, case = sys.argv[1], sys.argv[2]
    kw = {}
    for a in sys.argv[3:]:
        k, v = a.split('=', 1)
        for t in (int, float):
            try:
                v = t(v)
                break
            except ValueError:
                pass
        kw[k] = v
    globals()[kind](case, **kw)
