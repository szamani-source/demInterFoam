#include "surfaceRadiation.H"
#include "fvc.H"
#include "fvm.H"
#include "physicoChemicalConstants.H"

Foam::surfaceRadiation::surfaceRadiation
(
    const fvMesh& mesh,
    const dictionary& parentDict
)
:
    mesh_(mesh),
    active_(false),
    emissivity_(0),
    Tw_(0),
    power_(0)
{
    const dictionary* dPtr = parentDict.findDict("radiation");
    if (dPtr)
    {
        active_ = dPtr->getOrDefault<bool>("active", true);
        emissivity_ = dPtr->getOrDefault<scalar>("emissivity", 0.95);
        Tw_ = dPtr->get<scalar>("Tsurroundings");
    }
    if (active_)
    {
        Info<< "surfaceRadiation: emissivity " << emissivity_
            << " Tsurroundings " << Tw_ << " K" << endl;
    }
}


Foam::tmp<Foam::fvScalarMatrix> Foam::surfaceRadiation::source
(
    const volScalarField& phi,
    const volScalarField& T
) const
{
    const scalar sigmaSB = 5.670374419e-8;
    const volScalarField::Internal a
    (
        "radArea", 2*phi()*mag(fvc::grad(phi))()
    );
    const scalarField& Tc = T.primitiveField();
    volScalarField::Internal Su
    (
        IOobject("radSu", mesh_.time().timeName(), mesh_),
        mesh_, dimensionedScalar(dimPower/dimVolume, Zero)
    );
    volScalarField::Internal Sp
    (
        IOobject("radSp", mesh_.time().timeName(), mesh_),
        mesh_, dimensionedScalar(dimPower/dimVolume/dimTemperature, Zero)
    );
    const scalar Tw4 = pow4(Tw_);
    scalar P = 0;
    forAll(Su, celli)
    {
        const scalar c = emissivity_*sigmaSB*a[celli];
        const scalar T3 = pow3(Tc[celli]);
        Su[celli] = c*(Tw4 + 3*T3*Tc[celli]);
        Sp[celli] = 4*c*T3;
        P += c*(Tw4 - T3*Tc[celli])*mesh_.V()[celli];
    }
    power_ = returnReduce(P, sumOp<scalar>());
    return fvm::Su(Su, T) - fvm::Sp(Sp, T);
}
