#include "suspensionModel.H"
#include "fvm.H"
#include "fvc.H"
#include "zeroGradientFvPatchFields.H"
#include "cyclicFvPatchFields.H"

namespace
{
Foam::wordList cPatchTypes(const Foam::volScalarField& a)
{
    using namespace Foam;
    wordList t(a.boundaryField().size(), zeroGradientFvPatchScalarField::typeName);
    forAll(a.boundaryField(), patchi)
    {
        if (a.boundaryField()[patchi].coupled()
         || polyPatch::constraintType(a.mesh().boundaryMesh()[patchi].type()))
        {
            t[patchi] = a.boundaryField()[patchi].type();
        }
    }
    return t;
}
}


Foam::suspensionModel::suspensionModel
(
    const fvMesh& mesh,
    const volScalarField& alpha1
)
:
    mesh_(mesh),
    dict_
    (
        IOdictionary
        (
            IOobject
            (
                "suspensionProperties", mesh.time().constant(), mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE
            )
        )
    ),
    cMax_(dict_.getOrDefault<scalar>("cMax", 0.6)),
    c0_(dict_.getOrDefault<scalar>("c0", 0.1)),
    u0_(dict_.getOrDefault<vector>("u0", vector::zero)),
    nRZ_(dict_.getOrDefault<scalar>("nRZ", 4.65)),
    D0_(dict_.getOrDefault<scalar>("D0", 1e-7)),
    beta_(dict_.getOrDefault<scalar>("beta", 3)),
    packEps_(dict_.getOrDefault<scalar>("packEps", 0.01)),
    viscosity_(dict_.getOrDefault<bool>("viscosity", true)),
    etaIntr_(dict_.getOrDefault<scalar>("etaIntr", 2.5)),
    muCap_(dict_.getOrDefault<scalar>("muCap", 1e3)),
    alphaMin_(dict_.getOrDefault<scalar>("alphaMin", 1e-3)),
    nIter_(dict_.getOrDefault<label>("nIter", 2)),
    cS_
    (
        IOobject
        (
            "cS", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        cPatchTypes(alpha1)
    ),
    muExtra_
    (
        IOobject
        (
            "muSuspension", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimDynamicViscosity, Zero),
        cPatchTypes(alpha1)
    )
{
    IOobject cIO
    (
        "cS", mesh.time().timeName(), mesh,
        IOobject::MUST_READ, IOobject::AUTO_WRITE
    );
    if (cIO.typeHeaderOk<volScalarField>(true))
    {
        cS_ = volScalarField(cIO, mesh);
        Info<< "suspension: read cS" << endl;
    }
    else
    {
        forAll(cS_, celli)
        {
            cS_[celli] = (alpha1[celli] > alphaMin_) ? c0_ : 0;
        }
        cS_.correctBoundaryConditions();
        Info<< "suspension: initial c " << c0_ << " in the liquid" << endl;
    }
    cS_.oldTime();
    Info<< "suspension (continuum): cMax " << cMax_ << " u0 " << u0_
        << " nRZ " << nRZ_ << " D0 " << D0_ << " viscosity " << viscosity_
        << endl;
}


void Foam::suspensionModel::correct
(
    const volScalarField& alpha1,
    const surfaceScalarField& alphaPhi,
    const scalar muL
)
{
    const scalarField& V = mesh_.V();
    const scalarField& a = alpha1.primitiveField();
    const scalarField& a0 = alpha1.oldTime().primitiveField();

    // Cells that hold liquid in this step (before or after it)
    volScalarField wet
    (
        IOobject("suspensionWet", mesh_.time().timeName(), mesh_),
        mesh_, dimensionedScalar(dimless, Zero), cPatchTypes(alpha1)
    );
    forAll(wet, celli)
    {
        wet[celli] = (max(a[celli], a0[celli]) > alphaMin_) ? 1 : 0;
    }
    wet.correctBoundaryConditions();
    // Face mask: both sides wet (coupled faces through patchNeighbourField)
    surfaceScalarField wetf("wetf", fvc::interpolate(wet));
    {
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        forAll(own, facei)
        {
            wetf[facei] = min(wet[own[facei]], wet[nei[facei]]);
        }
        forAll(wetf.boundaryField(), patchi)
        {
            fvsPatchScalarField& pw = wetf.boundaryFieldRef()[patchi];
            const fvPatchScalarField& pwet = wet.boundaryField()[patchi];
            if (pwet.coupled())
            {
                const scalarField wi(pwet.patchInternalField());
                const scalarField wn(pwet.patchNeighbourField());
                pw = min(wi, wn);
            }
            else
            {
                pw = 0;   // no solids flux through walls / open boundaries
            }
        }
    }

    // Liquid fraction for the ddt (regularised in dry cells)
    volScalarField alphaR
    (
        IOobject("alphaR", mesh_.time().timeName(), mesh_),
        max(alpha1, dimensionedScalar(dimless, alphaMin_))
    );
    alphaR.oldTime() = max(alpha1.oldTime(), dimensionedScalar(dimless, alphaMin_));

    const scalar sOld = gSum(a0*cS_.oldTime().primitiveField()*V);

    const surfaceScalarField phiL("phiLS", alphaPhi*wetf);
    const vector u0dir = u0_;
    const surfaceScalarField phiU("phiU", (mesh_.Sf() & dimensionedVector(dimVelocity, u0dir)));

    for (label iter = 0; iter < nIter_; ++iter)
    {
        // Packing diffusivity and hindered settling from the current c
        volScalarField Dp
        (
            IOobject("Dp", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(sqr(dimLength)/dimTime, Zero),
            cPatchTypes(alpha1)
        );
        volScalarField hind
        (
            IOobject("hind", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimless, Zero), cPatchTypes(alpha1)
        );
        forAll(Dp, celli)
        {
            const scalar r = max(cS_[celli], 0.0)/cMax_;
            Dp[celli] = D0_*pow(r, beta_)/max(1 - r, packEps_);
            hind[celli] = pow(max(1 - cS_[celli], 0.0), nRZ_);
        }
        Dp.correctBoundaryConditions();
        hind.correctBoundaryConditions();
        const surfaceScalarField Df("Df", fvc::interpolate(Dp)*wetf);
        // Settling flux, Kynch form: hindrance of the donor cell (the one
        // the solids come from) times a block that closes the face as the
        // receiving cell reaches packing (as in the 1D Godunov reference);
        // a face-averaged hindrance starved the bed and left it graded
        surfaceScalarField phiS("phiSettle", phiU*wetf);
        {
            auto blk = [&](const scalar cr)
            {
                return min(max((cMax_ - cr)/cMax_*20, 0.0), 1.0);
            };
            const labelUList& own = mesh_.owner();
            const labelUList& nei = mesh_.neighbour();
            forAll(own, facei)
            {
                const bool down = phiS[facei] >= 0;   // owner -> neighbour
                const label d = down ? own[facei] : nei[facei];
                const label r = down ? nei[facei] : own[facei];
                phiS[facei] *= hind[d]*blk(cS_[r]);
            }
            forAll(phiS.boundaryField(), patchi)
            {
                fvsPatchScalarField& pf = phiS.boundaryFieldRef()[patchi];
                const fvPatchScalarField& pc = cS_.boundaryField()[patchi];
                if (!pc.coupled())
                {
                    pf = 0;
                    continue;
                }
                const scalarField ci(pc.patchInternalField());
                const scalarField cn(pc.patchNeighbourField());
                const scalarField hi(hind.boundaryField()[patchi].patchInternalField());
                const scalarField hn(hind.boundaryField()[patchi].patchNeighbourField());
                forAll(pf, i)
                {
                    const bool out = pf[i] >= 0;
                    pf[i] *= out ? hi[i]*blk(cn[i]) : hn[i]*blk(ci[i]);
                }
            }
        }

        fvScalarMatrix cEqn
        (
            fvm::ddt(alphaR, cS_)
          + fvm::div(phiL, cS_, "div(phiLS,cS)")
          + fvm::div(phiS, cS_, "div(phiSettle,cS)")
          - fvm::laplacian(Df, cS_, "laplacian(Df,cS)")
        );
        cEqn.solve();
    }
    // Dry cells hold no solids
    forAll(cS_, celli)
    {
        if (a[celli] < alphaMin_)
        {
            cS_[celli] = 0;
        }
        cS_[celli] = max(cS_[celli], 0.0);
    }
    cS_.correctBoundaryConditions();

    const scalar sNew = gSum(a*cS_.primitiveField()*V);
    Info<< "suspension: solids volume " << sNew << " (old " << sOld
        << ")  max c " << gMax(cS_.primitiveField()) << endl;

    if (viscosity_)
    {
        forAll(muExtra_, celli)
        {
            const scalar r = min(max(cS_[celli], 0.0)/cMax_, 1 - 1e-6);
            const scalar f = min(pow(1 - r, -etaIntr_*cMax_), muCap_);
            muExtra_[celli] = a[celli]*muL*(f - 1);
        }
        muExtra_.correctBoundaryConditions();
    }
}


Foam::tmp<Foam::fvVectorMatrix>
Foam::suspensionModel::divExtraStress(volVectorField& U) const
{
    if (!viscosity_)
    {
        return tmp<fvVectorMatrix>::New(U, dimForce);
    }
    return -fvm::laplacian
    (
        fvc::interpolate(muExtra_), U, "laplacian(muSuspension,U)"
    );
}
