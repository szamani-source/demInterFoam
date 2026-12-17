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

Info<< "Constructing twoPhaseMixtureThermo\n" << endl;
twoPhaseMixtureThermo mixture(U, phi);


volScalarField& alpha1(mixture.alpha1());
volScalarField& alpha2(mixture.alpha2());

Info<< "Reading thermophysical properties\n" << endl;

const volScalarField& rho1 = mixture.thermo1().rho();
const volScalarField& rho2 = mixture.thermo2().rho();

volScalarField rho
(
    IOobject
    (
        "rho",
        runTime.timeName(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::AUTO_WRITE
    ),
    alpha1*rho1 + alpha2*rho2
);


dimensionedScalar pMin
(
    "pMin",
    dimPressure,
    mixture
);

mesh.setFluxRequired(p_rgh.name());
mesh.setFluxRequired(alpha1.name());


#include "readGravitationalAcceleration.H"
#include "readhRef.H"
#include "gh.H"

// Optional reference pressure, constant/pRef (as in OpenFOAM's buoyant
// solvers): p_rgh is then a gauge pressure and
//     p = p_rgh + rho gh + alpha mu + pRef.
// Carrying the atmospheric level (1e5 Pa) inside p_rgh loses about five
// digits in every pressure difference the solver forms (a settling resolved
// sphere drifted sideways by 1% of its fall). Without the file pRef = 0 and
// p_rgh is absolute, as before.
const uniformDimensionedScalarField pRef
(
    IOobject
    (
        "pRef",
        runTime.constant(),
        mesh,
        IOobject::READ_IF_PRESENT,
        IOobject::NO_WRITE
    ),
    dimensionedScalar(dimPressure, Zero)
);
Info<< "Reference pressure pRef = " << pRef.value() << endl;


// Mass flux
// Initialisation does not matter because rhoPhi is reset after the
// alpha1 solution before it is used in the U equation.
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

volScalarField dgdt(alpha1*fvc::div(phi));

#include "createAlphaFluxes.H"

Foam::isoAdvection advector(alpha1,phi,U);
// Construct compressible turbulence model
compressibleInterPhaseTransportModel turbulence
(
    rho,
    U,
    phi,
    rhoPhi,
    alphaPhi10,
    mixture
);

#include "createK.H"

#include "createMRF.H"
#include "createFvOptions.H"
// Interface treatment and particles: libdemModules (shared with demInterFoam)
{
    const word recon
    (
        mesh.solverDict(alpha1.name()).getOrDefault<word>
        (
            "reconstructionScheme", "isoAlpha"
        )
    );
    bool hasProcCyc = false;
    for (const polyPatch& pp : mesh.boundaryMesh())
    {
        if (isA<processorCyclicPolyPatch>(pp)) hasProcCyc = true;
    }
    Pstream::reduceOr(hasProcCyc);
    if (recon == "plicRDF" && hasProcCyc)
    {
        FatalErrorInFunction
            << "reconstructionScheme plicRDF with a periodic (cyclic) plane"
            << " split between processors (processorCyclic) gives wrong"
            << " interfaces at that plane in OpenFOAM v2606. Use"
            << " reconstructionScheme plicRDFperiodic, or keep the cyclic"
            << " patches on one processor (preservePatches)." << exit(FatalError);
    }
}
volScalarField mu
(
    IOobject("mu", runTime.timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
    mixture.mu()
);
Info<< "Constructing kinematicCloud" << endl;
basicKinematicCollidingCloud kinematicCloud("kinematicCloud", rho, U, mu, g);
resolvedCoupling coupling(mesh, kinematicCloud, rho, g);

// Fluid-fraction face values (unresolved / point-particle coupling)
surfaceScalarField alphacf("alphacf", fvc::interpolate(coupling.alphac()));
coupling.setAdvectionFluxes(advector.alphaPhi(), phi);

#include "createEvap.H"
