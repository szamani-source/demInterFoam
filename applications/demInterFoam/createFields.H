#include "createRDeltaT.H"

Info<< "Reading field p_rgh\n" << endl;
volScalarField p_rgh
(
    IOobject
    (
        "p_rgh",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

Info<< "Reading field U\n" << endl;
volVectorField U
(
    IOobject
    (
        "U",
        runTime.timeName(),
        mesh,
        IOobject::MUST_READ,
        IOobject::AUTO_WRITE
    ),
    mesh
);

#include "createPhi.H"


Info<< "Reading transportProperties\n" << endl;
immiscibleIncompressibleTwoPhaseMixture mixture(U, phi);

volScalarField& alpha1(mixture.alpha1());
volScalarField& alpha2(mixture.alpha2());

const dimensionedScalar& rho1 = mixture.rho1();
const dimensionedScalar& rho2 = mixture.rho2();


// Need to store rho for ddt(rho, U)
volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT
    ),
    alpha1*rho1 + alpha2*rho2
);
rho.oldTime();


// Mass flux
surfaceScalarField rhoPhi
(
    IOobject
    (
        "rhoPhi",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::NO_WRITE
    ),
    fvc::interpolate(rho)*phi
);

typedef incompressibleInterPhaseTransportModel
    <
        immiscibleIncompressibleTwoPhaseMixture
    > transportModelType;

autoPtr<transportModelType> turbulence
(
    new transportModelType
    (
        rho, U, phi, rhoPhi, mixture
    )
);

#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"


volScalarField p
(
    IOobject
    (
        "p",
        runTime.timeName(),
        mesh,
        IOobject::NO_READ,
        IOobject::AUTO_WRITE
    ),
    p_rgh + rho*gh
);

label pRefCell = 0;
scalar pRefValue = 0.0;
setRefCell
(
    p,
    p_rgh,
    pimple.dict(),
    pRefCell,
    pRefValue
);

if (p_rgh.needReference())
{
    p += dimensionedScalar
    (
        "p",
        p.dimensions(),
        pRefValue - getRefCellValue(p, pRefCell)
    );
    p_rgh = p - rho*gh;
}

mesh.setFluxRequired(p_rgh.name());
mesh.setFluxRequired(alpha1.name());

#include "createMRF.H"
#include "createFvOptions.H"


// --- DEM cloud and resolved coupling
volScalarField mu
(
    IOobject("mu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mixture.mu()
);

Info<< "Constructing kinematicCloud" << endl;
basicKinematicCollidingCloud kinematicCloud
(
    "kinematicCloud",
    rho,
    U,
    mu,
    g
);

resolvedCoupling coupling(mesh, kinematicCloud, rho, g);

// Interface advection: MULES (default, interFoam) or geometric isoAdvector.
// Selected in system/fvSolution: solvers { alpha.water { isoAdvector yes; } }
const bool useIsoAdvector =
    mesh.solverDict(alpha1.name()).getOrDefault<bool>("isoAdvector", false);
Info<< "Interface advection: "
    << (useIsoAdvector ? "isoAdvector (geometric VoF)" : "MULES") << nl << endl;
// Periodic planes and the PLIC-RDF reconstruction: OpenFOAM's plicRDF
// (zoneDistribute::getCyclicPatches) only transforms neighbours across
// cyclicPolyPatch, so a periodic plane split between processors
// (processorCyclic) is reconstructed with untransformed neighbour
// positions. plicRDFperiodic (this solver) uses minimum images instead.
{
    const word recon
    (
        mesh.solverDict(alpha1.name()).getOrDefault<word>
        (
            "reconstructionScheme", "isoAlpha"
        )
    );
    bool hasProcCyc = false, hasCyc = false;
    for (const polyPatch& pp : mesh.boundaryMesh())
    {
        if (isA<processorCyclicPolyPatch>(pp)) hasProcCyc = true;
        else if (isA<cyclicPolyPatch>(pp)) hasCyc = true;
    }
    Pstream::reduceOr(hasProcCyc);
    Pstream::reduceOr(hasCyc);
    if (useIsoAdvector && recon == "plicRDF" && hasProcCyc)
    {
        FatalErrorInFunction
            << "reconstructionScheme plicRDF with a periodic (cyclic) plane"
            << " split between processors (processorCyclic) gives wrong"
            << " interfaces at that plane in OpenFOAM v2606. Use"
            << " reconstructionScheme plicRDFperiodic, or keep the cyclic"
            << " patches on one processor (decomposeParDict constraint"
            << " preservePatches)." << exit(FatalError);
    }
    if (useIsoAdvector && recon == "plicRDF" && hasCyc)
    {
        Info<< "Note: cyclic patches with plicRDF; plicRDFperiodic is the"
            << " decomposition-independent variant" << nl << endl;
    }
}
isoAdvection advector(alpha1, phi, U);
coupling.setAdvectionFluxes(advector.alphaPhi(), phi);

// Fluid-fraction face values (unresolved / point-particle coupling)
surfaceScalarField alphacf("alphacf", fvc::interpolate(coupling.alphac()));
