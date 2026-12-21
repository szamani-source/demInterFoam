// ---- Optional modules: heat transfer, interface evaporation, moving frame
// (libdemModules). All off unless constant/evaporationProperties exists, so
// existing cases are unchanged. Settings as in compressibleDemInterFoam, plus
// the incompressible phase properties:
//     cpLiquid, cpGas [J/kg/K], kLiquid, kGas [W/m/K]
// Limitation (incompressible): the gas density does not follow temperature or
// vapour content; use compressibleDemInterFoam where that matters.
IOdictionary heatEvapProperties
(
    IOobject
    (
        "evaporationProperties",
        runTime.constant(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dictionary()
);
const bool heatEvapFile = heatEvapProperties.headerOk() || heatEvapProperties.size();
const bool solveEnergy =
    heatEvapFile && heatEvapProperties.getOrDefault<bool>("solveEnergy", true);
const bool evapActive =
    heatEvapFile && heatEvapProperties.getOrDefault<bool>("evaporation", true);
if (evapActive && !solveEnergy && heatEvapProperties.getOrDefault<bool>("latentHeat", true))
{
    FatalIOErrorInFunction(heatEvapProperties)
        << "latentHeat needs solveEnergy true (or set latentHeat false for"
        << " an isothermal run)" << exit(FatalIOError);
}
// With point (unresolved) particles the energy and vapour equations are
// written for the fluid volume (fluid fraction alphac, as the momentum and
// continuity equations); the particles exchange no heat (their heat
// capacity and conduction are neglected: thermal equilibrium with the fluid)
if ((solveEnergy || evapActive) && coupling.unresolvedEnabled())
{
    Info<< "Heat transfer/evaporation with point particles: fluid-fraction"
        << " form, particles "
        << (coupling.particleHeatActive()
            ? "exchange heat (particleHeatProperties)"
            : "thermally passive") << endl;
}
// Particle temperature module (constant/particleHeatProperties) needs the
// energy equation
if (coupling.particleHeatActive() && !solveEnergy)
{
    FatalErrorInFunction
        << "constant/particleHeatProperties needs the energy equation"
        << " (constant/evaporationProperties with solveEnergy true)"
        << exit(FatalError);
}

const dimensionedScalar cp1Heat
(
    "cpLiquid", dimSpecificHeatCapacity,
    solveEnergy
      ? heatEvapProperties.get<scalar>("cpLiquid")
      : heatEvapProperties.getOrDefault<scalar>("cpLiquid", 1)
);
const dimensionedScalar cp2Heat
(
    "cpGas", dimSpecificHeatCapacity,
    solveEnergy
      ? heatEvapProperties.get<scalar>("cpGas")
      : heatEvapProperties.getOrDefault<scalar>("cpGas", 1)
);
const dimensionedScalar k1Heat
(
    "kLiquid", dimPower/dimLength/dimTemperature,
    solveEnergy
      ? heatEvapProperties.get<scalar>("kLiquid")
      : heatEvapProperties.getOrDefault<scalar>("kLiquid", 1)
);
const dimensionedScalar k2Heat
(
    "kGas", dimPower/dimLength/dimTemperature,
    solveEnergy
      ? heatEvapProperties.get<scalar>("kGas")
      : heatEvapProperties.getOrDefault<scalar>("kGas", 1)
);
const word kappaInterp =
    heatEvapProperties.getOrDefault<word>("kappaInterpolation", "harmonic");
const word kappaMixing =
    heatEvapProperties.getOrDefault<word>("kappaMixing", "harmonic");

autoPtr<volScalarField> TPtr;
autoPtr<volScalarField> rhoCpPtr;
autoPtr<volScalarField> YvPtr;
autoPtr<volScalarField> alphaRho2Ptr;
autoPtr<interfaceEvaporation> phaseChangePtr;
if (solveEnergy || evapActive)
{
    Info<< "Heat transfer module: reading T"
        << (solveEnergy ? "" : " (held fixed: solveEnergy false)") << endl;
    TPtr.reset
    (
        new volScalarField
        (
            IOobject("T", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
            mesh
        )
    );
    rhoCpPtr.reset
    (
        new volScalarField
        (
            IOobject("rhoCp", runTime.timeName(), mesh),
            alpha1*rho1*cp1Heat + alpha2*rho2*cp2Heat
        )
    );
    rhoCpPtr().oldTime();
}
if (evapActive)
{
    Info<< "Evaporation module: reading Yv" << endl;
    YvPtr.reset
    (
        new volScalarField
        (
            IOobject("Yv", runTime.timeName(), mesh, IOobject::MUST_READ, IOobject::AUTO_WRITE),
            mesh
        )
    );
    mesh.setFluxRequired("Yv");
    alphaRho2Ptr.reset
    (
        new volScalarField(IOobject("alphaRho2", runTime.timeName(), mesh), alpha2*rho2)
    );
    alphaRho2Ptr().oldTime();
    phaseChangePtr.reset(new interfaceEvaporation(mesh, heatEvapProperties));
}

// Moving frame / drop holding
dropFrame holdFrame(mesh, heatEvapProperties.subOrEmptyDict("holdDrop"), g.value());

// Capillary time-step limit (libdemModules capillaryTimeStep, Brackbill 1992):
//     dt < C sqrt(rho_avg h^3/(2 pi sigma)) over interface cells.
// Off by default (C = 0) so validated demInterFoam cases are unchanged; set
// capillaryDtCoeff (e.g. 1) in constant/resolvedCouplingProperties (or in
// evaporationProperties, which takes precedence) for small drops, fine
// meshes or slow/static interfaces.
const scalar capillaryDtCoeff = heatEvapProperties.getOrDefault<scalar>
(
    "capillaryDtCoeff",
    IOdictionary
    (
        IOobject
        (
            "resolvedCouplingProperties",
            runTime.constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE,
            IOobject::NO_REGISTER
        )
    ).getOrDefault<scalar>("capillaryDtCoeff", 0)
);
const capillaryTimeStep capillaryDt(mesh, capillaryDtCoeff, coupling.sigma());

// Radiation from hot surroundings (optional radiation subdictionary of
// evaporationProperties; libdemModules surfaceRadiation)
const surfaceRadiation radiation(mesh, heatEvapProperties);
if (radiation.active() && !solveEnergy)
{
    FatalErrorInFunction
        << "radiation needs solveEnergy true" << exit(FatalError);
}

// Bulk boiling of superheated liquid (optional boiling subdictionary of
// evaporationProperties; libdemModules bulkBoiling)
autoPtr<bulkBoiling> boilingPtr;
if (evapActive)
{
    boilingPtr.reset
    (
        new bulkBoiling
        (
            mesh, heatEvapProperties, phaseChangePtr().evap,
            phaseChangePtr().pAmbient
        )
    );
    if (!boilingPtr().active())
    {
        boilingPtr.clear();
    }
    else if (!solveEnergy || coupling.unresolvedEnabled())
    {
        FatalErrorInFunction
            << "boiling needs solveEnergy true and no point (unresolved)"
            << " particles" << exit(FatalError);
    }
}
else if
(
    heatEvapProperties.found("boiling")
 && heatEvapProperties.subDict("boiling").getOrDefault<bool>("active", true)
)
{
    FatalErrorInFunction
        << "boiling needs the evaporation module (evaporation true)"
        << exit(FatalError);
}
