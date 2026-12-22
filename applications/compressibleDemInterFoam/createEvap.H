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
const bool solveEnergy = evapProperties.getOrDefault<bool>("solveEnergy", true);
const bool pressureWork = evapProperties.getOrDefault<bool>("pressureWork", true);
// energyForm: conservative (rho*cp form, default) | original (stock compressibleInterFoam)
const word energyForm = evapProperties.getOrDefault<word>("energyForm", "conservative");
// kappaInterpolation: harmonic | linear
const word kappaInterp = evapProperties.getOrDefault<word>("kappaInterpolation", "harmonic");
// kappaMixing (cut cells): harmonic | arithmetic
const word kappaMixing = evapProperties.getOrDefault<word>("kappaMixing", "harmonic");
// Interface evaporation module (libdemModules interfaceEvaporation): reads
// its settings from evaporationProperties and owns the source fields
interfaceEvaporation phaseChangeModel(mesh, evapProperties);
// Radiation from hot surroundings (optional radiation subdictionary)
const surfaceRadiation radiation(mesh, evapProperties);
const bool evapActive = phaseChangeModel.evapActive;
evapCoeffs& evap = phaseChangeModel.evap;
const scalar pAmbient = phaseChangeModel.pAmbient;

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

// Bulk boiling of superheated liquid (optional boiling subdictionary;
// libdemModules bulkBoiling)
bulkBoiling boiling(mesh, evapProperties, evap, pAmbient);
if (boiling.active() && (!solveEnergy || !evapActive))
{
    FatalErrorInFunction
        << "boiling needs solveEnergy and evaporation true"
        << exit(FatalError);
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

volScalarField& mDot = phaseChangeModel.mDot;
volScalarField& psiG = phaseChangeModel.psiG;
volScalarField& psiL = phaseChangeModel.psiL;
volScalarField::Internal& divPC = phaseChangeModel.divPC;
volScalarField::Internal& alphaSink = phaseChangeModel.alphaSink;
volScalarField::Internal& YsPsiG = phaseChangeModel.YsPsiG;
volScalarField::Internal& TsPsiG = phaseChangeModel.TsPsiG;
volScalarField::Internal& QL = phaseChangeModel.QL;
volScalarField::Internal& YcG = phaseChangeModel.YcG;
volScalarField::Internal& YcYsG = phaseChangeModel.YcYsG;
surfaceScalarField& interfaceFace = phaseChangeModel.interfaceFace;
labelList& liquidCells = phaseChangeModel.liquidCells;
scalarList& liquidYs = phaseChangeModel.liquidYs;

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

// Moving frame / drop holding (libdemModules dropFrame, see holdDrop.H)
dropFrame holdFrame(mesh, evapProperties.subOrEmptyDict("holdDrop"), g.value());
const bool debugCapillaryNetForce =
    evapProperties.subOrEmptyDict("holdDrop").getOrDefault<bool>("logCapillaryNetForce", false);

// Capillary time-step limit (libdemModules capillaryTimeStep). sigma of
// the interface module (resolvedCouplingProperties sigma, else
// thermophysicalProperties sigma)
const capillaryTimeStep capillaryDt
(
    mesh,
    evapProperties.getOrDefault<scalar>("capillaryDtCoeff", 1.0),
    coupling.sigma()
);

// Surface tension: the interface module of libdemModules (demInterFoam's
// resolvedCoupling: curvature, surfaceForce, faceFraction, ... set in
// constant/resolvedCouplingProperties exactly as for demInterFoam)
auto surfaceTensionForce = [&]() -> tmp<surfaceScalarField>
{
    return coupling.surfaceTensionForce(alpha1);
};
// alpha*mu: the part of the physical pressure carried outside p_rgh by the
// potential form (muCap is zero for the other force forms)
auto alphaMu = [&]() -> tmp<volScalarField>
{
    return alpha1*coupling.capillaryPotential();
};
