// ---- Heat transfer and interface evaporation (evapInterFoam additions)

Info<< "Reading evaporationProperties\n" << endl;
IOdictionary evapProperties
(
    IOobject
    (
        "evaporationProperties",
        runTime.constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE
    )
);

// Phase 1 (alpha1) is the liquid, phase 2 is the gas
const bool evapActive = evapProperties.getOrDefault<bool>("evaporation", true);
const bool latentHeatActive = evapProperties.getOrDefault<bool>("latentHeat", true);
const bool solveEnergy = evapProperties.getOrDefault<bool>("solveEnergy", true);
const bool pressureWork = evapProperties.getOrDefault<bool>("pressureWork", true);
// energyForm: conservative (rho*cp form, default) | original (stock compressibleInterFoam)
const word energyForm = evapProperties.getOrDefault<word>("energyForm", "conservative");
// kappaInterpolation: harmonic | linear
const word kappaInterp = evapProperties.getOrDefault<word>("kappaInterpolation", "harmonic");
// kappaMixing (cut cells): harmonic | arithmetic
const word kappaMixing = evapProperties.getOrDefault<word>("kappaMixing", "harmonic");
// interfaceDistance: alpha (volume-fraction estimate) | cellCentre
const word interfaceDistance = evapProperties.getOrDefault<word>("interfaceDistance", "alpha");
const scalar thetaMin = evapProperties.getOrDefault<scalar>("thetaMin", 0.05);
// Hardt-Wondra smearing of the volumetric source
const scalar smearWidth = evapProperties.getOrDefault<scalar>("smearWidth", 1.0);
const scalar smearCutoff = evapProperties.getOrDefault<scalar>("smearCutoff", 1e-6);
// liquidSink: HardtWondra (smeared liquid sink in the continuity equation,
// interface recedes by advection; default) | sharp (sink in the volume-
// fraction equation, liquid at rest)
const word liquidSink = evapProperties.getOrDefault<word>("liquidSink", "HardtWondra");
const bool smearSource = evapProperties.getOrDefault<bool>("smearSource", true);

// Thermodynamic (ambient) pressure for the saturation mole fraction and the
// diffusivity; the local p carries acoustic/impulsive transients that must
// not enter the equilibrium condition (low-Mach assumption)
const scalar pAmbient = evapProperties.getOrDefault<scalar>("pAmbient", 1.01325e5);

evapCoeffs evap;
evap.pSatModel = evapProperties.getOrDefault<word>("pSatModel", "IAPWS");
evap.AntA = evapProperties.getOrDefault<scalar>("A", 0);
evap.AntB = evapProperties.getOrDefault<scalar>("B", 0);
evap.AntC = evapProperties.getOrDefault<scalar>("C", 0);
evap.pSatConst = evapProperties.getOrDefault<scalar>("pSat", 0);
evap.latentModel = evapProperties.getOrDefault<word>("latentHeatModel", "Watson");
evap.L0 = evapProperties.getOrDefault<scalar>("L", 2.257e6);
evap.Wv = evapProperties.getOrDefault<scalar>("Wv", 18.015);
evap.Wg = evapProperties.getOrDefault<scalar>("Wg", 28.96);
evap.D0 = evapProperties.getOrDefault<scalar>("D0", 2.6e-5);
evap.TD0 = evapProperties.getOrDefault<scalar>("TD0", 298.15);
evap.nD = evapProperties.getOrDefault<scalar>("nD", 1.75);
evap.pD0 = evapProperties.getOrDefault<scalar>("pD0", 1.01325e5);

Info<< "Reading vapour mass fraction Yv\n" << endl;
volScalarField Yv
(
    IOobject("Yv", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
    mesh
);

// Optional multi-component gas (air + vapour): if the gas phase uses a
// multiComponentMixture thermo, its vapour mass fraction follows Yv so that
// gas density, heat capacity and conductivity include the vapour.
basicSpecieMixture* gasCompPtr = nullptr;
label vapourIndex = -1;
if (isA<rhoReactionThermo>(mixture.thermo2()))
{
    gasCompPtr = &refCast<rhoReactionThermo>(mixture.thermo2()).composition();
    const word vapourSpecie =
        evapProperties.getOrDefault<word>("vapourSpecie", "H2O");
    vapourIndex = gasCompPtr->species().find(vapourSpecie);
    if (vapourIndex < 0 || gasCompPtr->species().size() != 2)
    {
        FatalErrorInFunction
            << "Gas mixture must hold exactly two species, one of them "
            << vapourSpecie << "; found " << gasCompPtr->species()
            << exit(FatalError);
    }
    evap.Wv = gasCompPtr->W(vapourIndex);
    evap.Wg = gasCompPtr->W(1 - vapourIndex);
    Info<< "Multi-component gas: vapour " << vapourSpecie
        << " W = " << evap.Wv << ", inert "
        << gasCompPtr->species()[1 - vapourIndex] << " W = " << evap.Wg
        << endl;
}

auto updateGasComposition = [&]()
{
    if (!gasCompPtr) return;
    PtrList<volScalarField>& Ys = gasCompPtr->Y();
    volScalarField Yc("Yc", max(min(Yv, scalar(1)), scalar(0)));
    Ys[vapourIndex] == Yc;
    Ys[1 - vapourIndex] == 1 - Yc;
};
updateGasComposition();
mixture.correctThermo();
mixture.correct();

// Sharp evaporation source (liquid side), kg/m3/s, written for post-processing
volScalarField mDot
(
    IOobject("mDot", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
    mesh,
    dimensionedScalar(dimDensity/dimTime, Zero)
);

// Smeared gas-side and liquid-side sources (Hardt-Wondra), kg/m3/s
volScalarField psiG
(
    IOobject("psiG", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mesh,
    dimensionedScalar(dimDensity/dimTime, Zero),
    fvPatchFieldBase::zeroGradientType()
);
volScalarField psiL("psiL", psiG);

// Volumetric dilatation from phase change [1/s]
volScalarField::Internal divPC
(
    IOobject("divPC", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimless/dimTime, Zero)
);
// Liquid volume-fraction sink rate [1/s] (positive = evaporation)
volScalarField::Internal alphaSink("alphaSink", divPC);
// Vapour and enthalpy carried by the smeared gas source
volScalarField::Internal YsPsiG("YsPsiG", psiG());
volScalarField::Internal TsPsiG("TsPsiG", psiG()*dimensionedScalar(dimTemperature, Zero));
// Latent heat sink [W/m3]
volScalarField::Internal QL
(
    IOobject("QL", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimPower/dimVolume, Zero)
);
// Implicit interface coupling for Yv in gas cells next to the interface
volScalarField::Internal YcG
(
    IOobject("YcG", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimDensity/dimTime, Zero)
);
volScalarField::Internal YcYsG("YcYsG", YcG);
// 1 on faces separating liquid (alpha1 > 0.5) and gas cells, else 0
surfaceScalarField interfaceFace
(
    IOobject("interfaceFace", runTime.timeName(), mesh),
    mesh,
    dimensionedScalar(dimless, Zero)
);
labelList liquidCells;
scalarList liquidYs;

// Storage fields with old-time levels for the energy and vapour equations
volScalarField rhoCp
(
    IOobject("rhoCp", runTime.timeName(), mesh),
    alpha1*rho1*mixture.thermo1().Cp() + alpha2*rho2*mixture.thermo2().Cp()
);
rhoCp.oldTime();

volScalarField alphaRho2
(
    IOobject("alphaRho2", runTime.timeName(), mesh),
    alpha2*rho2
);
alphaRho2.oldTime();

mesh.setFluxRequired(Yv.name());

// Drop holding (see holdDrop.H)
const dictionary holdDict(evapProperties.subOrEmptyDict("holdDrop"));
const bool holdDropActive = holdDict.getOrDefault<bool>("active", false);
const vector holdDir(normalised(holdDict.getOrDefault<vector>("direction", vector(1, 0, 0))));
const vector holdOrigin(holdDict.getOrDefault<vector>("origin", Zero));
const scalar holdTau = holdDict.getOrDefault<scalar>("tau", 1e-4);
scalar holdGI = holdDict.getOrDefault<scalar>("g0", 0);
scalar holdG = holdGI;
scalar holdXold = -GREAT;
scalar holdU = 0;
const vector gBase(g.value());
// mode force: hold the drop with a body force in a fixed stream (terminal-
// velocity frame). mode frame: the domain is the frame of the drop; the frame
// velocity Vf(t) follows the drop, the inlet air velocity is Uair - Vf and every
// cell feels the frame acceleration -dVf/dt (via g). Exact for any smooth Vf(t).
const word holdMode(holdDict.getOrDefault<word>("mode", "force"));
const bool holdFrame = (holdMode == "frame");
const scalar holdUair = holdDict.getOrDefault<scalar>("Uair", 0);
scalar holdVf = holdDict.getOrDefault<scalar>("Vf0", 0);
const label holdInlet =
    holdFrame
  ? mesh.boundaryMesh().findPatchID(holdDict.get<word>("inletPatch"))
  : -1;
if (holdFrame && holdInlet < 0)
{
    FatalErrorInFunction << "holdDrop: inletPatch not found" << exit(FatalError);
}

// Capillary time-step limit (capillaryDeltaT.H)
const scalar capillaryDtCoeff = evapProperties.getOrDefault<scalar>("capillaryDtCoeff", 1.0);
scalar sigmaDt = evapProperties.getOrDefault<scalar>("sigmaDt", -1);
if (sigmaDt < 0)
{
    sigmaDt = 0;
    if (mixture.found("sigma") && !mixture.isDict("sigma"))
    {
        sigmaDt = mixture.get<scalar>("sigma");
    }
    else
    {
        Info<< "capillaryDeltaT: sigma is not a constant; set sigmaDt in "
            << "evaporationProperties to enable the capillary time-step limit"
            << endl;
    }
}
// Cell size: smallest distance between centres of neighbouring cells,
// which also works on 1D/2D meshes with empty directions
scalarField hCell(mesh.nCells(), GREAT);
{
    const scalarField& dC = mesh.deltaCoeffs();
    forAll(mesh.neighbour(), facei)
    {
        const scalar d = 1.0/dC[facei];
        hCell[mesh.owner()[facei]] = min(hCell[mesh.owner()[facei]], d);
        hCell[mesh.neighbour()[facei]] = min(hCell[mesh.neighbour()[facei]], d);
    }
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;
        const scalarField& dCp = pp.deltaCoeffs();
        forAll(pp.faceCells(), i)
        {
            hCell[pp.faceCells()[i]] = min(hCell[pp.faceCells()[i]], 1.0/dCp[i]);
        }
    }
}
Info<< "Capillary time-step limit: sigma = " << sigmaDt
    << ", coefficient " << capillaryDtCoeff << endl;

// Surface tension (capillaryForce.H, ported from demInterFoam):
// curvature paraboloid|stock, surfaceForce potential|csf
evapCapillaryForce capillary(alpha1, evapProperties, sigmaDt);
const bool ownSurfaceTension =
    (capillary.curvature() == "paraboloid" && sigmaDt > 0);
auto surfaceTensionForce = [&]() -> tmp<surfaceScalarField>
{
    if (!ownSurfaceTension)
    {
        return mixture.surfaceTensionForce();
    }
    return capillary.force();
};
// alpha*mu, the part of the physical pressure carried outside p_rgh by the
// potential form (zero otherwise)
auto alphaMu = [&]() -> tmp<volScalarField>
{
    return capillary.alphaMu();
};
