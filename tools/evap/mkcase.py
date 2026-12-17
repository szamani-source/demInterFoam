#!/usr/bin/env python3
"""Case generator for compressibleDemInterFoam verification cases.

geometry:
  slab1D  - 1D column along x, liquid for x < xi, gas above; walls at x0,
            open (fixed pressure) end at x1.
  drop    - axisymmetric wedge (5 deg) around the y axis, spherical drop of
            radius R at the origin, far-field open boundary at radius Rinf
            (quarter of an annulus in x-y, symmetry plane at y=0).
"""
import argparse, json, os, math, shutil, textwrap

HDR = """FoamFile
{{
    version 2.0; format ascii; class {cls}; object {obj};
}}
"""

def w(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, 'w') as f:
        f.write(HDR.format(cls=cls, obj=obj) + textwrap.dedent(body))

def thermo(eos, rho, W, cp, mu, Pr):
    eosd = f"rho {rho};" if eos == 'rhoConst' else ''
    return f"""
    thermoType
    {{
        type heRhoThermo; mixture pureMixture; transport const; thermo hConst;
        equationOfState {eos}; specie specie; energy sensibleInternalEnergy;
    }}
    mixture
    {{
        specie {{ molWeight {W}; }}
        equationOfState {{ {eosd} }}
        thermodynamics {{ Cp {cp}; Hf 0; }}
        transport {{ mu {mu}; Pr {Pr}; }}
    }}
    """

def main():
    a = argparse.ArgumentParser()
    a.add_argument('dir')
    a.add_argument('--geom', default='slab1D')
    a.add_argument('--json', default='{}', help='parameter overrides')
    args = a.parse_args()
    P = dict(
        # liquid (water) and gas (air) properties
        rhoL=998.0, cpL=4180.0, kL=0.6, muL=1e-3, WL=18.015,
        gasEoS='rhoConst', rhoG=1.0, cpG=1007.0, kG=0.0263, muG=1.84e-5, WG=28.96,
        TL=300.0, TG=400.0, p=1.01325e5, Yinf=0.0, sigma=0.072,
        # slab
        x0=-1e-3, x1=10e-3, xi=0.0, n=1100,
        # drop
        R=25e-6, L=2.5e-3, cpr=10, nGrade=25,
        # control
        endTime=0.1, dt=1e-4, writeInterval=0.01, maxCo=0.2, adjust=False,
        g=0.0, evap={}, nCorr=2, nOuter=1, YoutletFixed=False, ToutletFixed=False,
        gasMix=False, Uinf=0.0, Lu=5e-4, Ld=1e-3, Ls=5e-4, nUp=14, nDown=20, nSide=14, hold={}, interface={}, nyz=4, Lb=1e-4, nb=32, xd=0.0, recon='plicRDF', nProcs=1, decomp='simple (2 1 1)', preserveCyclic=False, WV=18.015, cpV=1880.0, muV=1.15e-5, kV=0.022,
    )
    P.update(json.loads(args.json))
    d = args.dir
    os.makedirs(d, exist_ok=True)
    json.dump(P, open(os.path.join(d, 'params.json'), 'w'), indent=1)

    # ---------------- mesh
    if args.geom == 'slab1D':
        w(f'{d}/system/blockMeshDict', 'dictionary', 'blockMeshDict', f"""
        scale 1; h 1e-4;
        vertices ( ({P['x0']} 0 0) ({P['x1']} 0 0) ({P['x1']} $h 0) ({P['x0']} $h 0)
                   ({P['x0']} 0 $h) ({P['x1']} 0 $h) ({P['x1']} $h $h) ({P['x0']} $h $h) );
        blocks ( hex (0 1 2 3 4 5 6 7) ({P['n']} 1 1) simpleGrading (1 1 1) );
        boundary
        (
            wall   {{ type wall; faces ((0 4 7 3)); }}
            outlet {{ type patch; faces ((1 2 6 5)); }}
            sides  {{ type empty; faces ((0 1 5 4) (3 7 6 2) (0 3 2 1) (4 5 6 7)); }}
        );
        """)
        alphaInit = f"""
        field alpha.water; type plane; origin ({P['xi']} 0 0); normal (-1 0 0);
        """
        walls = ['wall']; outlets = ['outlet']; empties = ['sides']; wedges = []; syms = []; inlets = []
    elif args.geom == 'film3D':
        # slab1D with a periodic (cyclic) cross-section of nyz x nyz cells
        hh = (P['x1'] - P['x0'])/P['n']; W = P['nyz']*hh
        w(f'{d}/system/blockMeshDict', 'dictionary', 'blockMeshDict', f"""
        scale 1;
        vertices ( ({P['x0']} 0 0) ({P['x1']} 0 0) ({P['x1']} {W} 0) ({P['x0']} {W} 0)
                   ({P['x0']} 0 {W}) ({P['x1']} 0 {W}) ({P['x1']} {W} {W}) ({P['x0']} {W} {W}) );
        blocks ( hex (0 1 2 3 4 5 6 7) ({P['n']} {P['nyz']} {P['nyz']}) simpleGrading (1 1 1) );
        boundary
        (
            wall   {{ type wall; faces ((0 4 7 3)); }}
            outlet {{ type patch; faces ((1 2 6 5)); }}
            y0 {{ type cyclic; neighbourPatch y1; faces ((0 1 5 4)); }}
            y1 {{ type cyclic; neighbourPatch y0; faces ((3 7 6 2)); }}
            z0 {{ type cyclic; neighbourPatch z1; faces ((0 3 2 1)); }}
            z1 {{ type cyclic; neighbourPatch z0; faces ((4 5 6 7)); }}
        );
        """)
        alphaInit = f"""
        field alpha.water; type plane; origin ({P['xi']} 0 0); normal (-1 0 0);
        """
        walls = ['wall']; outlets = ['outlet']; empties = []; wedges = []; syms = []; inlets = []
        cycs = ['y0', 'y1', 'z0', 'z1']
    elif args.geom == 'pbox3D':
        R = P['R']
        # fully periodic cube of side Lb (nb cells) centred on the origin, drop
        # of radius R at the centre, uniform initial velocity (Uinf 0 0)
        a = P['Lb']/2
        w(f'{d}/system/blockMeshDict', 'dictionary', 'blockMeshDict', f"""
        scale 1;
        vertices ( ({-a} {-a} {-a}) ({a} {-a} {-a}) ({a} {a} {-a}) ({-a} {a} {-a})
                   ({-a} {-a} {a}) ({a} {-a} {a}) ({a} {a} {a}) ({-a} {a} {a}) );
        blocks ( hex (0 1 2 3 4 5 6 7) ({P['nb']} {P['nb']} {P['nb']}) simpleGrading (1 1 1) );
        boundary
        (
            x0 {{ type cyclic; neighbourPatch x1; faces ((0 4 7 3)); }}
            x1 {{ type cyclic; neighbourPatch x0; faces ((1 2 6 5)); }}
            y0 {{ type cyclic; neighbourPatch y1; faces ((0 1 5 4)); }}
            y1 {{ type cyclic; neighbourPatch y0; faces ((3 7 6 2)); }}
            z0 {{ type cyclic; neighbourPatch z1; faces ((0 3 2 1)); }}
            z1 {{ type cyclic; neighbourPatch z0; faces ((4 5 6 7)); }}
        );
        """)
        alphaInit = f"""
        field alpha.water; type sphere; origin ({P['xd']} 0 0); radius {R}; scale 1;
        """
        walls = []; outlets = []; empties = []; wedges = []; syms = []; inlets = []
        cycs = ['x0', 'x1', 'y0', 'y1', 'z0', 'z1']
    elif args.geom == 'stream3D':
        # quarter domain around the drop in a uniform stream along +x;
        # symmetry planes y=0 and z=0, slip (symmetry) lateral walls
        R = P['R']; h = R/P['cpr']; nc = int(round(1.5*R/h)); xc = nc*h
        Lu, Ld, Ls = P['Lu'], P['Ld'], P['Ls']
        def grade(L, n):
            r = 1.1
            for _ in range(300):
                r = (1 + (L - xc)/h*(r - 1))**(1.0/n)
            return r**(n - 1)
        nu_, nd_, ns_ = P['nUp'], P['nDown'], P['nSide']
        gx = (f"(({(Lu-xc)/(Lu+Ld)} {nu_} {1/grade(Lu, nu_)}) ({2*xc/(Lu+Ld)} {2*nc} 1) "
              f"({(Ld-xc)/(Lu+Ld)} {nd_} {grade(Ld, nd_)}))")
        gs = f"(({xc/Ls} {nc} 1) ({1-xc/Ls} {ns_} {grade(Ls, ns_)}))"
        w(f'{d}/system/blockMeshDict', 'dictionary', 'blockMeshDict', f"""
        scale 1;
        vertices ( ({-Lu} 0 0) ({Ld} 0 0) ({Ld} {Ls} 0) ({-Lu} {Ls} 0)
                   ({-Lu} 0 {Ls}) ({Ld} 0 {Ls}) ({Ld} {Ls} {Ls}) ({-Lu} {Ls} {Ls}) );
        blocks ( hex (0 1 2 3 4 5 6 7) ({nu_+2*nc+nd_} {nc+ns_} {nc+ns_}) simpleGrading ({gx} {gs} {gs}) );
        boundary
        (
            inlet  {{ type patch; faces ((0 4 7 3)); }}
            outlet {{ type patch; faces ((1 2 6 5)); }}
            symY   {{ type symmetryPlane; faces ((0 1 5 4)); }}
            symZ   {{ type symmetryPlane; faces ((0 3 2 1)); }}
            sideY  {{ type symmetryPlane; faces ((3 7 6 2)); }}
            sideZ  {{ type symmetryPlane; faces ((4 5 6 7)); }}
        );
        """)
        alphaInit = f"""
        field alpha.water; type sphere; origin (0 0 0); radius {R}; scale 1;
        """
        walls = []; outlets = ['outlet']; empties = []; wedges = []; inlets = ['inlet']
        syms = ['symY', 'symZ', 'sideY', 'sideZ']
    else:
        # 3D octant: symmetry planes x=0, y=0, z=0; uniform cells of size
        # R/cpr out to 1.5 R (core), then geometric grading to L
        R = P['R']; L = P['L']; h = R/P['cpr']
        nc = int(round(1.5*R/h)); xc = nc*h
        ng = P['nGrade']
        # expansion ratio so that first graded cell ~ h
        r = 1.05
        for _ in range(200):
            r = (1 + (L - xc)/h*(r - 1))**(1.0/ng) if r > 1 else 1.1
        er = r**(ng - 1)
        gr = f"(({xc/L} {nc} 1) ({1 - xc/L} {ng} {er}))"
        w(f'{d}/system/blockMeshDict', 'dictionary', 'blockMeshDict', f"""
        scale 1;
        vertices ( (0 0 0) ({L} 0 0) ({L} {L} 0) (0 {L} 0) (0 0 {L}) ({L} 0 {L}) ({L} {L} {L}) (0 {L} {L}) );
        blocks ( hex (0 1 2 3 4 5 6 7) ({nc+ng} {nc+ng} {nc+ng}) simpleGrading ({gr} {gr} {gr}) );
        boundary
        (
            symX {{ type symmetryPlane; faces ((0 4 7 3)); }}
            symY {{ type symmetryPlane; faces ((0 1 5 4)); }}
            symZ {{ type symmetryPlane; faces ((0 3 2 1)); }}
            outlet {{ type patch; faces ((1 2 6 5) (3 7 6 2) (4 5 6 7)); }}
        );
        """)
        alphaInit = f"""
        field alpha.water; type sphere; origin (0 0 0); radius {R}; scale 1;
        """
        walls = []; outlets = ['outlet']; empties = []; wedges = []
        syms = ['symX', 'symY', 'symZ']; inlets = []

    cycs = locals().get('cycs', [])
    # ---------------- 0/
    def bc(f, dims, internal, wallbc, outletbc, cls='volScalarField', inletbc=None):
        s = f"dimensions {dims};\ninternalField uniform {internal};\nboundaryField\n{{\n"
        for p in inlets: s += f"    {p} {{ {inletbc} }}\n"
        for p in walls: s += f"    {p} {{ {wallbc} }}\n"
        for p in outlets: s += f"    {p} {{ {outletbc} }}\n"
        for p in empties: s += f"    {p} {{ type empty; }}\n"
        for p in wedges: s += f"    {p} {{ type wedge; }}\n"
        for p in syms: s += f"    {p} {{ type symmetryPlane; }}\n"
        for p in cycs: s += f"    {p} {{ type cyclic; }}\n"
        s += "}\n"
        w(f'{d}/0.orig/{f}', cls, f, s)
    Uin = f"({P['Uinf']} 0 0)"
    bc('alpha.water', '[0 0 0 0 0]', 0, 'type zeroGradient;',
       'type inletOutlet; inletValue uniform 0; value uniform 0;', inletbc='type fixedValue; value uniform 0;')
    bc('U', '[0 1 -1 0 0]', Uin, 'type noSlip;',
       'type pressureInletOutletVelocity; value uniform (0 0 0);', 'volVectorField',
       inletbc=f'type fixedValue; value uniform {Uin};')
    bc('p_rgh', '[1 -1 -2 0 0]', P['p'], 'type fixedFluxPressure; value uniform %g;' % P['p'],
       'type fixedValue; value uniform %g;' % P['p'], inletbc='type fixedFluxPressure; value uniform %g;' % P['p'])
    bc('p', '[1 -1 -2 0 0]', P['p'], 'type calculated; value uniform %g;' % P['p'],
       'type calculated; value uniform %g;' % P['p'], inletbc='type calculated; value uniform %g;' % P['p'])
    bc('T', '[0 0 0 1 0]', P['TG'], 'type zeroGradient;',
       ('type fixedValue; value uniform %g;' % P['TG']) if P['ToutletFixed'] else
       'type inletOutlet; inletValue uniform %g; value uniform %g;' % (P['TG'], P['TG']),
       inletbc='type fixedValue; value uniform %g;' % P['TG'])
    if P['gasMix']:
        for nm, val in [('H2O.air', P['Yinf']), ('AIR.air', 1 - P['Yinf'])]:
            bc(nm, '[0 0 0 0 0]', val, 'type zeroGradient;',
               'type inletOutlet; inletValue uniform %g; value uniform %g;' % (val, val),
               inletbc='type fixedValue; value uniform %g;' % val)
    bc('Yv', '[0 0 0 0 0]', P['Yinf'], 'type zeroGradient;',
       ('type fixedValue; value uniform %g;' % P['Yinf']) if P['YoutletFixed'] else
       'type inletOutlet; inletValue uniform %g; value uniform %g;' % (P['Yinf'], P['Yinf']),
       inletbc='type fixedValue; value uniform %g;' % P['Yinf'])

    # ---------------- constant/
    w(f'{d}/constant/g', 'uniformDimensionedVectorField', 'g',
      f"dimensions [0 1 -2 0 0 0 0];\nvalue ({-P['g']} 0 0);\n")
    w(f'{d}/constant/thermophysicalProperties', 'dictionary', 'thermophysicalProperties',
      f"phases (water air);\npMin 1000;\nsigma {P['sigma']};\n")
    w(f'{d}/constant/thermophysicalProperties.water', 'dictionary', 'thermophysicalProperties.water',
      thermo('rhoConst', P['rhoL'], P['WL'], P['cpL'], P['muL'], P['muL']*P['cpL']/P['kL']))
    if P['gasMix']:
        sp = lambda W, cp, mu, k: f"""{{
            specie {{ molWeight {W}; }}
            thermodynamics {{ Cp {cp}; Hf 0; }}
            transport {{ mu {mu}; Pr {mu*cp/k}; }}
        }}"""
        w(f'{d}/constant/thermophysicalProperties.air', 'dictionary', 'thermophysicalProperties.air', f"""
        thermoType
        {{
            type heRhoThermo; mixture multiComponentMixture; transport const; thermo hConst;
            equationOfState perfectGas; specie specie; energy sensibleEnthalpy;
        }}
        species (H2O AIR);
        H2O {sp(P['WV'], P['cpV'], P['muV'], P['kV'])}
        AIR {sp(P['WG'], P['cpG'], P['muG'], P['kG'])}
        """)
    else:
        w(f'{d}/constant/thermophysicalProperties.air', 'dictionary', 'thermophysicalProperties.air',
          thermo(P['gasEoS'], P['rhoG'], P['WG'], P['cpG'], P['muG'], P['muG']*P['cpG']/P['kG']))
    for ph in ['', '.water', '.air']:
        w(f'{d}/constant/turbulenceProperties{ph}', 'dictionary', 'turbulenceProperties' + ph,
          "simulationType laminar;\n")
    ev = dict(evaporation='false', latentHeat='false', solveEnergy='true',
              pressureWork='true', energyForm='conservative', kappaInterpolation='harmonic')
    ev.update(P['evap'])
    # Interface treatment = demInterFoam's resolvedCoupling module.  Defaults
    # are demInterFoam's validated free-drop setup (paraboloid curvature,
    # potential force, PLIC face fraction).  Old cases put these keys in
    # evaporationProperties; move them across.
    IKEYS = ('curvature', 'surfaceForce', 'nMuSmooth', 'faceFraction',
             'shiftFaceFraction', 'nMuLayers', 'wallMirror', 'mirrorSymmetryPlanes')
    itf = dict(curvature='paraboloid', surfaceForce='potential',
               faceFraction='geometric', nMuSmooth=0,
               contactLineForce='false', correctNormal='false')
    for k in IKEYS:
        if k in ev:
            itf[k] = ev.pop(k)
    itf.update(P['interface'])
    w(f'{d}/constant/resolvedCouplingProperties', 'dictionary', 'resolvedCouplingProperties',
      ''.join(f"{k} {v};\n" for k, v in itf.items()))
    # empty particle cloud (particles module present but no parcels)
    tdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'templates')
    for fn in ('kinematicCloudProperties', 'kinematicCloudPositions'):
        shutil.copy(os.path.join(tdir, fn), os.path.join(d, 'constant', fn))
    w(f'{d}/constant/evaporationProperties', 'dictionary', 'evaporationProperties',
      ''.join(f"{k} {v};\n" for k, v in ev.items())
      + ('holdDrop { ' + ' '.join(f"{k} {v};" for k, v in P['hold'].items()) + ' }\n' if P['hold'] else ''))

    # ---------------- system/
    w(f'{d}/system/setAlphaFieldDict', 'dictionary', 'setAlphaFieldDict', alphaInit)
    if args.geom in ('slab1D', 'film3D'):
        box = f"box ({P['x0']-1} -1 -1) ({P['xi']} 1 1);"
    else:
        box = "box (1 1 1) (2 2 2);"
    w(f'{d}/system/setFieldsDict', 'dictionary', 'setFieldsDict', f"""
    defaultFieldValues ( );
    regions ( boxToCell {{ {box} fieldValues ( volScalarFieldValue T {P['TL']} ); }}
              sphereToCell {{ origin (0 0 0); radius {P['R']*1.2 if args.geom == 'stream3D' else 0}; fieldValues ( volVectorFieldValue U (0 0 0) ); }} );
    """)
    w(f'{d}/system/controlDict', 'dictionary', 'controlDict', f"""
    application compressibleDemInterFoam;
    startFrom startTime; startTime 0; stopAt endTime; endTime {P['endTime']};
    deltaT {P['dt']}; writeControl adjustable; writeInterval {P['writeInterval']};
    purgeWrite 0; writeFormat ascii; writePrecision 10; timeFormat general; timePrecision 8;
    runTimeModifiable false;
    adjustTimeStep {'yes' if P['adjust'] else 'no'}; maxCo {P['maxCo']}; maxAlphaCo {P['maxCo']}; maxDeltaT {P['dt']};
    """)
    w(f'{d}/system/fvSchemes', 'dictionary', 'fvSchemes', """
    ddtSchemes { default Euler; }
    gradSchemes { default Gauss linear; }
    divSchemes
    {
        default none;
        div(rhoPhi,U) Gauss linearUpwindV grad(U);
        div(rhoPhi,T) Gauss linearUpwind grad(T);
        div(rhoCpPhi,T) Gauss linearUpwind grad(T);
        div(alphaRhoPhi2,Yv) Gauss linearUpwind grad(Yv);
        div(phi,p) Gauss linear;
        div(rhoPhi,K) Gauss linear;
        div(phi,thermo:rho.water) Gauss linear;
        div(phi,thermo:rho.air) Gauss linear;
        div(phi,alpha) Gauss vanLeer;
        div(phirb,alpha) Gauss linear;
        div(((rho*nuEff)*dev2(T(grad(U))))) Gauss linear;
    }
    laplacianSchemes { default Gauss linear corrected; }
    interpolationSchemes { default linear; }
    snGradSchemes { default corrected; }
    """)
    psolver = 'solver PCG; preconditioner DIC;' if args.geom in ('slab1D', 'film3D') else 'solver GAMG; smoother DICGaussSeidel;'
    ptol = "1e-10" if args.geom in ("slab1D", "film3D") else "1e-7; maxIter 20"
    w(f'{d}/system/fvSolution', 'dictionary', 'fvSolution', f"""
    solvers
    {{
        "alpha.water.*"
        {{
            nAlphaCorr 2; nAlphaSubCycles 1; cAlpha 1;
            reconstructionScheme {P['recon']}; isoFaceTol 1e-8; surfCellTol 1e-8; writeIsoFaces yes;
            nAlphaBounds 3; snapTol 1e-12; clip true;
        }}
        "pcorr.*" {{ solver PCG; preconditioner DIC; tolerance 1e-8; relTol 0; }}
        p_rgh {{ {psolver} tolerance {ptol}; relTol 0.01; }}
        p_rghFinal {{ $p_rgh; relTol 0; }}
        "U.*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-9; relTol 0; }}
        "(T|Yv).*" {{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; }}
        mDotSmooth {{ solver PCG; preconditioner DIC; tolerance 1e-14; relTol 0; }}
    }}
    PIMPLE
    {{
        momentumPredictor no; nOuterCorrectors {P['nOuter']}; nCorrectors {P['nCorr']};
        nNonOrthogonalCorrectors 0;
    }}
    relaxationFactors {{ equations {{ ".*" 1; }} }}
    """)
    with open(f'{d}/Allpre', 'w') as f:
        f.write("#!/bin/sh\ncd ${0%/*} || exit 1\nrm -rf 0 && cp -r 0.orig 0\n"
                "blockMesh > log.blockMesh 2>&1\nsetAlphaField > log.setAlphaField 2>&1\n"
                "setFields > log.setFields 2>&1\n"
                + ("postProcess -func writeCellCentres -time 0 > log.C 2>&1\n" if (P['decomp'].startswith('manual') and P['nProcs'] > 1) or args.geom == 'pbox3D' else ""))
    os.chmod(f'{d}/Allpre', 0o755)
    # periodic box: the drop is set by sampling with minimum images, so a drop
    # on a periodic plane wraps round (setAlphaField would cut it off)
    wrapAlpha = ("python3 /home/user/deminterfoam/tools/evap/ellipsoidAlpha.py . 0 periodic\n"
                 if args.geom == 'pbox3D' else "")
    # stream drop: exact (sub-sampled) volume fractions; setAlphaField's
    # iso-surface cut gives ~2.5% less liquid at 5 cells/R
    if args.geom == 'stream3D':
        wrapAlpha = ("/root/dem/of.sh \"cd /dem/runs/$(basename $PWD) && postProcess -func writeCellCentres -time 0 > log.C 2>&1\"\n"
                     "python3 /home/user/deminterfoam/tools/evap/ellipsoidAlpha.py . 0\n")
    if P['nProcs'] > 1:
        if P['decomp'].startswith('manual'):
            meth = 'method manual; coeffs { dataFile "cellDecomposition"; }'
        else:
            kind, n = P['decomp'].split(' ', 1)
            meth = f'method {kind}; coeffs {{ n {n}; }}'
        cons = ('constraints { cyc { type preservePatches; patches (y0 y1 z0 z1); } }'
                if P['preserveCyclic'] else '')
        w(f'{d}/system/decomposeParDict', 'dictionary', 'decomposeParDict',
          f"numberOfSubdomains {P['nProcs']};\n{meth}\n{cons}\n")
    with open(f'{d}/Allrun', 'w') as f:
        f.write("#!/bin/sh\n# run on the host: ofdev container for OpenFOAM, host python for initT\n"
                "cd ${0%/*} || exit 1\nC=$(cd .. && pwd)/$(basename $PWD)\n"
                "/root/dem/of.sh \"cd /dem/runs/$(basename $PWD) && ./Allpre\"\n"
                + wrapAlpha +
                "python3 /home/user/deminterfoam/tools/evap/initT.py .\n"
                + ("rm -f 0/C 0/Cx 0/Cy 0/Cz\n" if args.geom in ('pbox3D', 'stream3D') and not P['decomp'].startswith('manual') else "")
                + ("/root/dem/of.sh \"cd /dem/runs/$(basename $PWD) && compressibleDemInterFoam > log.compressibleDemInterFoam 2>&1\"\n"
                   if P['nProcs'] == 1 else
                   ("python3 /home/user/deminterfoam/tools/evap/manualDecomp.py .\n" if P['decomp'].startswith('manual') else "")
                   + "/root/dem/of.sh \"cd /dem/runs/$(basename $PWD) && decomposePar -force > log.decomposePar 2>&1 && "
                     f"mpirun -np {P['nProcs']} compressibleDemInterFoam -parallel > log.compressibleDemInterFoam 2>&1 && "
                     "reconstructPar > log.reconstructPar 2>&1\"\n"))
    os.chmod(f'{d}/Allrun', 0o755)

if __name__ == '__main__':
    main()
