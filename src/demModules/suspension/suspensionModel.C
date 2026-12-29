#include "suspensionModel.H"
#include "fvm.H"
#include "fvc.H"
#include "zeroGradientFvPatchFields.H"
#include "cyclicFvPatchFields.H"
#include "mathematicalConstants.H"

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
    DBrownian_(dict_.getOrDefault<scalar>("DBrownian", 0)),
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
    crust_ = dict_.getOrDefault<bool>("crust", false);
    cLock_ = dict_.getOrDefault<scalar>("cLock", 0.95);
    dCrust_ = dict_.getOrDefault<scalar>("dCrust", 3e-6);
    darcy_ = dict_.getOrDefault<bool>("darcy", true);
    crustMinSolids_ = dict_.getOrDefault<scalar>("crustMinSolids", 0);
    resuspendTraces_ = dict_.getOrDefault<bool>("resuspendTraces", false);
    holdCrustVolume_ = dict_.getOrDefault<bool>("holdCrustVolume", false);
    if (resuspendTraces_ && (!crust_ || crustMinSolids_ <= 0))
    {
        FatalIOErrorInFunction(dict_)
            << "resuspendTraces needs crust true and crustMinSolids > 0 "
            << "(the level below which deposited solids count as traces)"
            << exit(FatalIOError);
    }
    if (holdCrustVolume_ && !crust_)
    {
        FatalIOErrorInFunction(dict_)
            << "holdCrustVolume needs crust true" << exit(FatalIOError);
    }
    diffusionExponent_ = dict_.getOrDefault<scalar>("diffusionExponent", 1.5);
    knudsen_ = dict_.getOrDefault<bool>("knudsen", false);
    crustLimitedEvaporation_ =
        dict_.getOrDefault<bool>("crustLimitedEvaporation", false);
    molWeightVapour_ = dict_.getOrDefault<scalar>("molWeightVapour", 18.015);
    dPore_ = dict_.getOrDefault<scalar>("dPore", 0);
    waterLimit_ = dict_.getOrDefault<bool>("waterLimit", false);
    waterRamp_ = dict_.getOrDefault<scalar>("waterRamp", 0.02);
    if (waterLimit_ && !crust_)
    {
        FatalIOErrorInFunction(dict_)
            << "waterLimit needs crust true (dried solids go to sCrust)"
            << exit(FatalIOError);
    }
    suction_ = dict_.getOrDefault<bool>("capillarySuction", false);
    suctionSigma_ = dict_.getOrDefault<scalar>("suctionSigma", 0.072);
    suctionTheta_ = dict_.getOrDefault<scalar>("suctionContactAngle", 0);
    suctionScale_ = dict_.getOrDefault<scalar>("suctionScale", 1);
    suctionCoverage_ = dict_.getOrDefault<scalar>("suctionCoverage", 0.9);
    suctionMinSolids_ = dict_.getOrDefault<scalar>("suctionMinSolids", 0.1);
    suctionSolids_ = dict_.getOrDefault<word>("suctionSolids", "carry");
    if (suctionSolids_ != "carry" && suctionSolids_ != "stay")
    {
        FatalIOErrorInFunction(dict_)
            << "suctionSolids " << suctionSolids_ << ": use carry or stay"
            << exit(FatalIOError);
    }
    voidCentreAuto_ = true;
    if (crust_)
    {
        IOobject sIO
        (
            "sCrust", mesh.time().timeName(), mesh,
            IOobject::MUST_READ, IOobject::AUTO_WRITE
        );
        if (sIO.typeHeaderOk<volScalarField>(true))
        {
            sCrustPtr_.reset(new volScalarField(sIO, mesh));
        }
        else
        {
            sIO.readOpt(IOobject::NO_READ);
            sCrustPtr_.reset
            (
                new volScalarField
                (
                    sIO, mesh, dimensionedScalar(dimless, Zero),
                    cPatchTypes(alpha1)
                )
            );
        }
        Info<< "suspension: crust on, cLock " << cLock_ << " dCrust "
            << dCrust_ << " darcy " << darcy_ << " diffusionExponent "
            << diffusionExponent_ << endl;
        if (knudsen_ || crustLimitedEvaporation_)
        {
            knudsenFactorPtr_.reset
            (
                new volScalarField("crustKnudsenFactor", sCrustPtr_())
            );
            knudsenFactorPtr_.ref() = dimensionedScalar(dimless, 1);
            poreFactorPtr_.reset
            (
                new volScalarField("crustPoreFactor", sCrustPtr_())
            );
            poreFactorPtr_.ref() = dimensionedScalar(dimless, 1);
            Info<< "suspension: crust drying physics, knudsen " << knudsen_
                << " (M " << molWeightVapour_ << ", dPore " << dPore_
                << "), crustLimitedEvaporation " << crustLimitedEvaporation_
                << endl;
        }
        if (waterLimit_)
        {
            waterFactorPtr_.reset
            (
                new volScalarField("waterFactor", sCrustPtr_())
            );
            waterFactorPtr_.ref() = dimensionedScalar(dimless, 1);
            Info<< "suspension: water limit on (evaporation stops at the "
                << "solids volume), waterRamp " << waterRamp_ << endl;
        }
        if (suction_)
        {
            suctionStatePtr_.reset
            (
                new IOdictionary
                (
                    IOobject
                    (
                        "capillarySuction", mesh.time().timeName(), "uniform",
                        mesh, IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE
                    ),
                    dictionary()
                )
            );
            IOdictionary& st = suctionStatePtr_.ref();
            if (!st.found("on"))
            {
                st.add("on", false);
                st.add("centre", vector::zero);
                st.add("drainedVolume", scalar(0));
            }
            if (dict_.found("voidCentre"))
            {
                ITstream& is = dict_.lookup("voidCentre");
                if (is.peek().isWord())
                {
                    voidCentreAuto_ = (is.peek().wordToken() == "auto");
                }
                else
                {
                    voidCentreAuto_ = false;
                    st.set("centre", dict_.get<vector>("voidCentre"));
                }
            }
            Info<< "suspension: capillary suction, sigma " << suctionSigma_
                << " contact angle " << suctionTheta_ << " scale "
                << suctionScale_ << " coverage " << suctionCoverage_
                << " solids " << suctionSolids_ << " void centre "
                << (voidCentreAuto_ ? word("auto") : word("given"))
                << " (state: on " << st.get<bool>("on") << ", centre "
                << st.get<vector>("centre") << ", drained "
                << st.get<scalar>("drainedVolume") << ")" << endl;
        }
    }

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
        << " nRZ " << nRZ_ << " D0 " << D0_ << " DBrownian " << DBrownian_
        << " viscosity " << viscosity_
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
        // Crust cells: no solids in or out (filtered by the crust)
        if (crustCell(celli))
        {
            wet[celli] = 0;
        }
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

    scalar sOld = gSum(a0*cS_.oldTime().primitiveField()*V);
    if (crust_) sOld += gSum(sCrustPtr_().primitiveField()*V);

    // Traces of a cell that holds liquid again go back into suspension
    // (volume per cell volume and step; at most 0.1 is added to c)
    autoPtr<volScalarField::Internal> releasePtr;
    if (resuspendTraces_)
    {
        releasePtr.reset
        (
            new volScalarField::Internal
            (
                IOobject("traceRelease", mesh_.time().timeName(), mesh_),
                mesh_, dimensionedScalar(dimless/dimTime, Zero)
            )
        );
        scalarField& sC = sCrustPtr_().primitiveFieldRef();
        const scalar dt = mesh_.time().deltaTValue();
        forAll(sC, celli)
        {
            if
            (
                sC[celli] > 0 && !crustCell(celli)
             && a[celli] >= max(10*sC[celli], alphaMin_)
            )
            {
                releasePtr()[celli] = sC[celli]/dt;
                sC[celli] = 0;
            }
        }
    }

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
            Dp[celli] = DBrownian_ + D0_*pow(r, beta_)/max(1 - r, packEps_);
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
        if (releasePtr)
        {
            cEqn -= releasePtr();
        }
        cEqn.solve();
    }
    // Crust: lock packed cells at the surface or next to the crust, and
    // deposit the solids of cells that dry out
    label nLocked = 0;
    if (crust_)
    {
        volScalarField& sC = sCrustPtr_.ref();
        // Neighbour state on every face (coupled faces included)
        volScalarField dryOrCrust
        (
            IOobject("dryOrCrust", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimless, Zero), cPatchTypes(alpha1)
        );
        forAll(dryOrCrust, celli)
        {
            dryOrCrust[celli] =
                (a[celli] < 0.5 || crustCell(celli)) ? 1 : 0;
        }
        dryOrCrust.correctBoundaryConditions();
        boolList touches(mesh_.nCells(), false);
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        forAll(own, facei)
        {
            if (dryOrCrust[nei[facei]] > 0.5) touches[own[facei]] = true;
            if (dryOrCrust[own[facei]] > 0.5) touches[nei[facei]] = true;
        }
        forAll(dryOrCrust.boundaryField(), patchi)
        {
            const fvPatchScalarField& pd = dryOrCrust.boundaryField()[patchi];
            if (!pd.coupled()) continue;
            const scalarField dn(pd.patchNeighbourField());
            const labelUList& fc = mesh_.boundary()[patchi].faceCells();
            forAll(fc, i)
            {
                if (dn[i] > 0.5) touches[fc[i]] = true;
            }
        }
        forAll(cS_, celli)
        {
            if (crustCell(celli)) continue;
            if
            (
                a[celli] >= 0.5 && cS_[celli] >= cLock_*cMax_
             && touches[celli]
            )
            {
                sC[celli] += a[celli]*cS_[celli];
                cS_[celli] = 0;
                ++nLocked;
            }
            else if (a[celli] < alphaMin_ && cS_[celli] > 0)
            {
                // Drying cell: its solids stay where they are
                sC[celli] += max(a[celli], 0.0)*cS_[celli];
            }
        }
        sC.correctBoundaryConditions();
        reduce(nLocked, sumOp<label>());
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

    scalar sNew = gSum(a*cS_.primitiveField()*V);
    if (crust_)
    {
        const scalar sCr = gSum(sCrustPtr_().primitiveField()*V);
        sNew += sCr;
        Info<< "suspension: crust solids " << sCr << ", "
            << nLocked << " cells locked this step" << endl;
    }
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
    tmp<fvVectorMatrix> tM(new fvVectorMatrix(U, dimForce));
    if (viscosity_)
    {
        tM.ref() -= fvm::laplacian
        (
            fvc::interpolate(muExtra_), U, "laplacian(muSuspension,U)"
        );
    }
    if (crust_ && darcy_ && mesh_.foundObject<volScalarField>("mu"))
    {
        // Kozeny-Carman drag of the fixed crust
        const volScalarField& mu = mesh_.lookupObject<volScalarField>("mu");
        const tmp<volScalarField> tsC(crustSolids());
        const volScalarField& sC = tsC();
        const scalar sMin = crustMinSolids_*cLock_*cMax_;
        volScalarField::Internal beta
        (
            IOobject("crustDrag", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimDensity/dimTime, Zero)
        );
        forAll(beta, celli)
        {
            // Traces left by the receding surface are not a porous matrix
            if (sC[celli] < sMin) continue;
            const scalar s = min(max(sC[celli], 0.0), 0.9);
            beta[celli] =
                180*mu[celli]*sqr(s)/(sqr(dCrust_)*pow3(1 - s));
        }
        tM.ref() += fvm::Sp(beta, U);
    }
    return tM;
}


void Foam::suspensionModel::updatePoreFactors
(
    const volScalarField& T,
    const volScalarField& D
)
{
    if (!crust_ || !poreFactorPtr_) return;

    const scalar R = 8314.462618;   // J/(kmol K)
    const scalar pi = constant::mathematical::pi;
    const tmp<volScalarField> tsC(crustSolids());
    const volScalarField& sC = tsC();
    volScalarField& fK = knudsenFactorPtr_.ref();
    volScalarField& fP = poreFactorPtr_.ref();
    const scalar sMin = crustMinSolids_*cLock_*cMax_;
    forAll(fK, celli)
    {
        const scalar s =
            sC[celli] < sMin ? 0.0 : min(max(sC[celli], 0.0), 0.99);
        scalar k = 1;
        if (knudsen_ && s > SMALL)
        {
            const scalar dp =
                dPore_ > 0 ? dPore_ : (2.0/3.0)*(1 - s)/s*dCrust_;
            const scalar DK =
                dp/3*Foam::sqrt(8*R*max(T[celli], 1.0)/(pi*molWeightVapour_));
            k = 1/(1 + D[celli]/max(DK, VSMALL));
        }
        fK[celli] = k;
        fP[celli] = (s > SMALL ? pow(1 - s, diffusionExponent_) : 1.0)*k;
    }
    fK.correctBoundaryConditions();
    fP.correctBoundaryConditions();
}


Foam::tmp<Foam::scalarField> Foam::suspensionModel::residualFraction
(
    const volScalarField& alpha1
) const
{
    auto tr = tmp<scalarField>::New(mesh_.nCells(), Zero);
    scalarField& r = tr.ref();
    forAll(r, celli)
    {
        if (crustCell(celli))
        {
            // crust: its solids volume (water limit), else nothing
            if (waterLimit_)
            {
                r[celli] = min(sCrustPtr_()[celli], max(alpha1[celli], 0.0));
            }
            continue;
        }
        r[celli] =
            max(alpha1[celli], 0.0)*min(max(cS_[celli], 0.0)/cMax_, 1.0);
    }
    return tr;
}


void Foam::suspensionModel::concentrate
(
    const label celli,
    const scalar a0,
    const scalar a1
)
{
    if (crustCell(celli)) return;
    if (a1 > SMALL)
    {
        cS_[celli] = min(cS_[celli]*a0/a1, cMax_);
    }
}


Foam::scalar Foam::suspensionModel::capillarySuction
(
    volScalarField& alpha1,
    const scalar muL,
    const scalarField& evapRate,
    volScalarField* Tptr,
    const scalar rhoCp1,
    const scalar rhoCp2
)
{
    if (!suctionActive()) return 0;

    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    scalarField& a = alpha1.primitiveFieldRef();
    const volScalarField& sC = sCrustPtr_();
    // Crust cells for suction: enough solids to form a porous matrix (the
    // thin deposits left by cells that dried out do not count)
    const scalar sMin = suctionMinSolids_*cLock_*cMax_;
    IOdictionary& st = suctionStatePtr_.ref();
    const scalar dt = mesh_.time().deltaTValue();
    const scalar pi = constant::mathematical::pi;

    // Interface faces (alpha crosses 0.5), counted once (coupled faces from
    // the liquid side): covered when a crust cell is on either side (the
    // meniscus may have receded into the crust: liquid core cell against a
    // drained crust cell). Acrust is the meniscus area of the crust
    alpha1.correctBoundaryConditions();
    scalar Acrust = 0, Aall = 0, Vcrust = 0, sVcrust = 0;
    // Liquid cells of the free (crust-less) part of the interface
    boolList freeL(mesh_.nCells(), false);
    {
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        const scalarField& magSf = mesh_.magSf();
        forAll(own, facei)
        {
            const label o = own[facei], n = nei[facei];
            if ((a[o] > 0.5) == (a[n] > 0.5)) continue;
            Aall += magSf[facei];
            if (sC[o] > sMin || sC[n] > sMin)
            {
                Acrust += magSf[facei];
            }
            else
            {
                freeL[(a[o] > 0.5) ? o : n] = true;
            }
        }
        forAll(alpha1.boundaryField(), patchi)
        {
            const fvPatchScalarField& pa = alpha1.boundaryField()[patchi];
            if (!pa.coupled()) continue;
            const scalarField aN(pa.patchNeighbourField());
            const scalarField sN
            (
                sC.boundaryField()[patchi].patchNeighbourField()
            );
            const labelUList& fc = mesh_.boundary()[patchi].faceCells();
            const scalarField& mSf = mesh_.boundary()[patchi].magSf();
            forAll(fc, i)
            {
                const label c = fc[i];
                if (a[c] > 0.5 && aN[i] <= 0.5)
                {
                    Aall += mSf[i];
                    if (sC[c] > sMin || sN[i] > sMin)
                    {
                        Acrust += mSf[i];
                    }
                    else
                    {
                        freeL[c] = true;
                    }
                }
            }
        }
    }
    {
        // Permeability from the solids the fluid sees (crust plus any
        // solute precipitate)
        const tmp<volScalarField> tsF(crustSolids());
        const scalarField& sF = tsF().primitiveField();
        forAll(a, celli)
        {
            if (sC[celli] > sMin)
            {
                Vcrust += V[celli];
                sVcrust += sF[celli]*V[celli];
            }
        }
    }
    reduce(Acrust, sumOp<scalar>());
    reduce(Aall, sumOp<scalar>());
    reduce(Vcrust, sumOp<scalar>());
    reduce(sVcrust, sumOp<scalar>());
    const scalar coverage = Acrust/max(Aall, VSMALL);

    // Open crust: the free part of the surface feeds the crust (it
    // recedes). Closed crust (coverage reached once, latched): the core
    // drains from the void centre
    if (Vcrust <= 0) return 0;
    bool on = st.get<bool>("on");
    if (!on && coverage >= suctionCoverage_)
    {
        on = true;
        st.set("on", true);
        if (voidCentreAuto_)
        {
            // Centroid of the core liquid (non-crust, alpha >= 0.5),
            // projected onto the symmetry planes that cut the core
            // (quarter or octant domains)
            vector xc(Zero);
            scalar vc = 0;
            forAll(a, celli)
            {
                if (sC[celli] <= 0 && a[celli] >= 0.5)
                {
                    xc += a[celli]*V[celli]*C[celli];
                    vc += a[celli]*V[celli];
                }
            }
            reduce(xc, sumOp<vector>());
            reduce(vc, sumOp<scalar>());
            xc /= max(vc, VSMALL);
            forAll(mesh_.boundaryMesh(), patchi)
            {
                const polyPatch& pp = mesh_.boundaryMesh()[patchi];
                const word& t = pp.type();
                if (t != "symmetryPlane" && t != "symmetry") continue;
                // Only planes that cut the core (far-field symmetry sides
                // of the domain do not)
                bool cuts = false;
                forAll(pp.faceCells(), i)
                {
                    const label c = pp.faceCells()[i];
                    if (sC[c] <= 0 && a[c] >= 0.5)
                    {
                        cuts = true;
                        break;
                    }
                }
                if (!returnReduceOr(cuts)) continue;
                vector nA = sum(pp.faceAreas());
                scalar mA = sum(mag(pp.faceAreas()));
                vector xA = sum(mag(pp.faceAreas())*pp.faceCentres());
                reduce(nA, sumOp<vector>());
                reduce(xA, sumOp<vector>());
                reduce(mA, sumOp<scalar>());
                if (mA <= 0 || mag(nA) <= SMALL) continue;
                const vector n = nA/mag(nA);
                const vector x0 = xA/mA;
                xc -= ((xc - x0) & n)*n;
            }
            st.set("centre", xc);
        }
        Info<< "capillarySuction: crust covers " << coverage
            << " of the interface: closed, the core drains from the void"
            << " centre " << st.get<vector>("centre") << endl;
    }
    const bool closed = on;

    const vector xv = st.get<vector>("centre");

    // Demand: the liquid volume that evaporation took out of each crust
    // cell in this step (evaporation module liquid sink, 1/s), at most what
    // brings the cell back to its saturated level alphaSat. Liquid that
    // leaves a crust cell by any other way is not replaced, so the suction
    // never pumps liquid through the crust
    const scalar satC = max(cLock_*cMax_, SMALL);
    scalarField deficit(mesh_.nCells(), Zero);
    scalar demand = 0;
    forAll(a, celli)
    {
        if (sC[celli] <= sMin || evapRate[celli] <= 0) continue;
        const scalar aSat = min(sC[celli]/satC, 1.0);
        deficit[celli] = min
        (
            evapRate[celli]*V[celli]*dt,
            max(aSat - a[celli], 0.0)*V[celli]
        );
        demand += deficit[celli];
    }
    reduce(demand, sumOp<scalar>());

    // Core supply, by distance from the void centre. A fluid (sol) cell,
    // c below the gel/lock level cLock cMax, drains as a suspension: its
    // solids are carried with the liquid and filtered at the inner face of
    // the crust (carry), so a clean void opens. A gel cell (or with
    // suctionSolids stay) drains its liquid only, down to packing c = cMax.
    const scalar cGel = cLock_*cMax_;
    const bool carry = (suctionSolids_ == "carry");
    const scalarField resid(residualFraction(alpha1));
    scalarField drainable(mesh_.nCells(), Zero);
    scalarField dist(mesh_.nCells(), GREAT);
    boolList carryCell(mesh_.nCells(), false);
    scalar supply = 0, rMax = 0;
    forAll(a, celli)
    {
        // Closed crust: the liquid in the pores of the gel/crust interior
        // (crust cells with no evaporation of their own) also feeds the
        // evaporating crust surface; it drains down to dry pores (a drop
        // that gelled as a whole has no fluid core)
        if
        (
            closed && sC[celli] > sMin && deficit[celli] <= 0
         && evapRate[celli] <= 0 && a[celli] > sC[celli] + alphaMin_
        )
        {
            // the VoF liquid fraction of a crust cell holds the solids
            // volume sCrust too: only the pore liquid above it drains
            drainable[celli] = (a[celli] - sC[celli])*V[celli];
            dist[celli] = mag(C[celli] - xv);
            supply += drainable[celli];
            rMax = max(rMax, dist[celli]);
            continue;
        }
        if (sC[celli] > 0 || a[celli] <= alphaMin_) continue;
        if (!closed && !freeL[celli]) continue;
        carryCell[celli] = closed && carry && cS_[celli] < cGel;
        drainable[celli] =
            carryCell[celli]
          ? a[celli]*V[celli]
          : max(a[celli] - resid[celli], 0.0)*V[celli];
        // open crust: the free-surface cells share the drain evenly
        dist[celli] = closed ? mag(C[celli] - xv) : 0;
        if (drainable[celli] > 0)
        {
            supply += drainable[celli];
            rMax = max(rMax, dist[celli]);
        }
    }
    reduce(supply, sumOp<scalar>());
    reduce(rMax, maxOp<scalar>());

    // Darcy capacity of the crust driven by the capillary pressure
    const scalar s = min(max(sVcrust/max(Vcrust, VSMALL), 1e-3), 0.9);
    const scalar k = sqr(dCrust_)*pow3(1 - s)/(180*sqr(s));
    const scalar dp = dPore_ > 0 ? dPore_ : (2.0/3.0)*(1 - s)/s*dCrust_;
    const scalar Pc =
        4*suctionSigma_*Foam::cos(suctionTheta_*pi/180)/max(dp, VSMALL);
    const scalar Qmax =
        suctionScale_*k*max(Pc, 0.0)*sqr(Acrust)
       /max(muL*max(Vcrust, VSMALL), VSMALL);

    const scalar transfer = min(min(demand, Qmax*dt), supply);
    scalar drained = 0;
    scalar Tsrc = 0;
    scalar rDrain = 0;
    if (transfer > VSMALL*max(supply, 1.0))
    {
        // Radius r such that the drainable volume within r is the transfer
        auto within = [&](const scalar r)
        {
            scalar v = 0;
            forAll(dist, celli)
            {
                if (dist[celli] < r) v += drainable[celli];
            }
            return returnReduce(v, sumOp<scalar>());
        };
        scalar rLo = 0, rHi = rMax*(1 + 1e-9) + VSMALL;
        scalar vLo = 0, vHi = supply;
        if (!closed) rHi = 1;   // all candidates at distance 0
        for
        (
            label it = 0;
            closed && it < 100 && rHi - rLo > 1e-9*rHi;
            ++it
        )
        {
            const scalar rm = 0.5*(rLo + rHi);
            const scalar vm = within(rm);
            if (vm >= transfer)
            {
                rHi = rm; vHi = vm;
            }
            else
            {
                rLo = rm; vLo = vm;
            }
        }
        const scalar fShell =
            (vHi - vLo > VSMALL) ? (transfer - vLo)/(vHi - vLo) : 1.0;
        rDrain = rHi;
        scalar TV = 0;
        scalar Sout = 0;
        scalarField Sremoved(mesh_.nCells(), Zero);
        boolList drainedCell(mesh_.nCells(), false);
        forAll(a, celli)
        {
            if (drainable[celli] <= 0 || dist[celli] >= rHi) continue;
            const scalar dV =
                (dist[celli] < rLo ? 1.0 : fShell)*drainable[celli];
            if (dV <= 0) continue;
            const scalar a0 = a[celli];
            a[celli] = max(a0 - dV/V[celli], 0.0);
            if (carryCell[celli])
            {
                // c unchanged: the solids leave with the suspension
                Sremoved[celli] = max(cS_[celli], 0.0)*dV;
                Sout += Sremoved[celli];
                if (a[celli] <= alphaMin_) cS_[celli] = 0;
            }
            else
            {
                concentrate(celli, a0, a[celli]);
            }
            drainedCell[celli] = true;
            drained += dV;
            if (Tptr) TV += dV*(*Tptr)[celli];
        }
        reduce(drained, sumOp<scalar>());
        reduce(TV, sumOp<scalar>());
        reduce(Sout, sumOp<scalar>());
        Tsrc = TV/max(drained, VSMALL);

        if (Sout > 0)
        {
            // Filter the carried solids at the inner face of the crust:
            // liquid core cells (not drained now) with a crust face
            // neighbour take them up to packing; any rest is deposited
            // where it came from (as for a cell that dries out)
            volScalarField isCrust
            (
                IOobject("suctionCrust", mesh_.time().timeName(), mesh_),
                mesh_, dimensionedScalar(dimless, Zero), cPatchTypes(alpha1)
            );
            forAll(isCrust, celli)
            {
                isCrust[celli] = sC[celli] > sMin ? 1 : 0;
            }
            isCrust.correctBoundaryConditions();
            boolList wall(mesh_.nCells(), false);
            const labelUList& own = mesh_.owner();
            const labelUList& nei = mesh_.neighbour();
            forAll(own, facei)
            {
                if (isCrust[nei[facei]] > 0.5) wall[own[facei]] = true;
                if (isCrust[own[facei]] > 0.5) wall[nei[facei]] = true;
            }
            forAll(isCrust.boundaryField(), patchi)
            {
                const fvPatchScalarField& pc = isCrust.boundaryField()[patchi];
                if (!pc.coupled()) continue;
                const scalarField cn(pc.patchNeighbourField());
                const labelUList& fc = mesh_.boundary()[patchi].faceCells();
                forAll(fc, i)
                {
                    if (cn[i] > 0.5) wall[fc[i]] = true;
                }
            }
            scalarField cap(mesh_.nCells(), Zero);
            scalar capTot = 0;
            forAll(a, celli)
            {
                if
                (
                    !wall[celli] || sC[celli] > sMin || drainedCell[celli]
                 || a[celli] < 0.5
                )
                {
                    continue;
                }
                cap[celli] = max(cMax_ - cS_[celli], 0.0)*a[celli]*V[celli];
                capTot += cap[celli];
            }
            reduce(capTot, sumOp<scalar>());
            const scalar fDep = min(Sout/max(capTot, VSMALL), 1.0);
            // (round-off must not mark cells as crust)
            scalar fBack = (Sout - fDep*capTot)/max(Sout, VSMALL);
            if (fBack < 1e-9) fBack = 0;
            volScalarField& sCr = sCrustPtr_.ref();
            forAll(a, celli)
            {
                if (cap[celli] > 0)
                {
                    cS_[celli] += fDep*cap[celli]/(a[celli]*V[celli]);
                }
                if (Sremoved[celli] > 0 && fBack > 0)
                {
                    sCr[celli] += fBack*Sremoved[celli]/V[celli];
                }
            }
            sCr.correctBoundaryConditions();
            Info<< "capillarySuction: solids carried to the crust "
                << fDep*capTot << " (left in the void " << fBack*Sout
                << ")" << endl;
        }

        // Refill the crust in proportion to the deficits
        const scalar f = drained/max(demand, VSMALL);
        forAll(a, celli)
        {
            if (deficit[celli] <= 0) continue;
            const scalar da = f*deficit[celli]/V[celli];
            if (Tptr)
            {
                // Liquid at Tsrc replaces gas at the cell temperature
                scalar& Tc = (*Tptr)[celli];
                const scalar c0 = a[celli]*rhoCp1 + (1 - a[celli])*rhoCp2;
                const scalar c1 = c0 + (rhoCp1 - rhoCp2)*da;
                Tc = (c0*Tc + (rhoCp1*Tsrc - rhoCp2*Tc)*da)/max(c1, VSMALL);
            }
            a[celli] += da;
        }
        alpha1.correctBoundaryConditions();
        cS_.correctBoundaryConditions();
        if (Tptr) Tptr->correctBoundaryConditions();
        st.set("drainedVolume", st.get<scalar>("drainedVolume") + drained);
    }

    Info<< "capillarySuction: " << (closed ? "closed" : "open")
        << " coverage " << coverage << " demand " << demand
        << " capacity " << Qmax*dt << " core supply " << supply
        << " transferred " << drained << " (void radius " << rDrain
        << ", total drained " << st.get<scalar>("drainedVolume")
        << ") Pc " << Pc << " k " << k << " crust s " << s << endl;

    return drained;
}


Foam::tmp<Foam::volScalarField> Foam::suspensionModel::crustSolids() const
{
    if (!extraSolidsPtr_)
    {
        return tmp<volScalarField>(sCrustPtr_());
    }
    return tmp<volScalarField>::New
    (
        "crustSolids", sCrustPtr_() + *extraSolidsPtr_
    );
}


void Foam::suspensionModel::updateWaterFactor(const volScalarField& alpha1)
{
    if (!waterLimit()) return;

    // The VoF liquid fraction of a suspension cell holds its solids volume
    // alpha c, that of a crust cell its crust solids: the water is the rest.
    // A cell whose water is used up keeps its solids volume (dry cake,
    // gas-filled pores) and stops evaporating
    const scalarField& a = alpha1.primitiveField();
    volScalarField& sC = sCrustPtr_.ref();
    volScalarField& wf = waterFactorPtr_.ref();
    const tmp<volScalarField> tsF(crustSolids());
    const scalarField& sF = tsF().primitiveField();
    label nDried = 0;
    forAll(a, celli)
    {
        const scalar ai = max(a[celli], 0.0);
        const scalar solids = sF[celli] + ai*max(cS_[celli], 0.0);
        const scalar w = ai - solids;
        const scalar f =
            ai > VSMALL ? min(max(w/(waterRamp_*ai), 0.0), 1.0) : 0.0;
        wf[celli] = f;
        if (f <= 0 && cS_[celli] > 0 && ai > alphaMin_)
        {
            // a dried film with less than a crust's solids stays mobile, or
            // films at a moving surface would add up to a false crust
            if (resuspendTraces_ && solids <= crustMinSolids_*cLock_*cMax_)
            {
                continue;
            }
            // dried suspension cell: its solids stay where they are
            sC[celli] += ai*cS_[celli];
            cS_[celli] = 0;
            ++nDried;
        }
    }
    sC.correctBoundaryConditions();
    cS_.correctBoundaryConditions();
    wf.correctBoundaryConditions();
    reduce(nDried, sumOp<label>());
    if (nDried) Info<< "suspension: " << nDried << " cells dried" << endl;
}


void Foam::suspensionModel::holdCrustVolume
(
    volScalarField& alpha1,
    surfaceScalarField& alphaPhi,
    surfaceScalarField& rhoPhi,
    const dimensionedScalar& dRho
) const
{
    if (!holdCrustVolume_) return;

    const scalar dt = mesh_.time().deltaTValue();
    const scalarField& V = mesh_.V();
    const scalarField& sC = sCrustPtr_().primitiveField();
    const scalarField& a0 = alpha1.oldTime().primitiveField();
    scalarField& a = alpha1.primitiveFieldRef();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();

    // Lowest liquid fraction of each cell: the solids volume of a cell with
    // immobile solids (never above what it held before the step), and for
    // the others no undershoot beyond that of the advection itself
    scalarField floorA(a.size());
    forAll(a, celli)
    {
        floorA[celli] =
            crustCell(celli)
          ? min(sC[celli], max(a0[celli], 0.0))
          : min(a[celli], 0.0);
    }

    scalar kept = 0;
    for (label pass = 0; pass < 10; ++pass)
    {
        scalarField out(a.size(), Zero);
        forAll(own, facei)
        {
            const scalar F = alphaPhi[facei];
            out[F > 0 ? own[facei] : nei[facei]] += mag(F);
        }
        forAll(alphaPhi.boundaryField(), patchi)
        {
            const fvsPatchScalarField& pF = alphaPhi.boundaryField()[patchi];
            const labelUList& fc = mesh_.boundary()[patchi].faceCells();
            forAll(pF, i) out[fc[i]] += max(pF[i], 0.0);
        }

        // Share of the outflow that each cell holds back
        volScalarField hold
        (
            IOobject("crustHold", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimless, Zero), cPatchTypes(alpha1)
        );
        scalar need = 0;
        forAll(a, celli)
        {
            const scalar lack = floorA[celli] - a[celli];
            if (lack > 1e-12 && out[celli] > VSMALL)
            {
                hold[celli] = min(lack*V[celli]/(dt*out[celli]), 1.0);
                need += hold[celli]*out[celli]*dt;
            }
        }
        reduce(need, sumOp<scalar>());
        if (need <= 0) break;
        kept += need;
        hold.correctBoundaryConditions();

        // Held-back flux: donor and receiver see the same change
        forAll(own, facei)
        {
            const scalar F = alphaPhi[facei];
            const scalar dF = -F*hold[F > 0 ? own[facei] : nei[facei]];
            if (dF == 0) continue;
            alphaPhi[facei] += dF;
            rhoPhi[facei] += dRho.value()*dF;
            a[own[facei]] -= dF*dt/V[own[facei]];
            a[nei[facei]] += dF*dt/V[nei[facei]];
        }
        forAll(alphaPhi.boundaryField(), patchi)
        {
            fvsPatchScalarField& pF = alphaPhi.boundaryFieldRef()[patchi];
            fvsPatchScalarField& pR = rhoPhi.boundaryFieldRef()[patchi];
            const fvPatchScalarField& ph = hold.boundaryField()[patchi];
            const labelUList& fc = mesh_.boundary()[patchi].faceCells();
            const scalarField hi(ph.patchInternalField());
            const scalarField hn
            (
                ph.coupled()
              ? ph.patchNeighbourField()()
              : scalarField(fc.size(), Zero)
            );
            forAll(pF, i)
            {
                const scalar dF = -pF[i]*(pF[i] > 0 ? hi[i] : hn[i]);
                if (dF == 0) continue;
                pF[i] += dF;
                pR[i] += dRho.value()*dF;
                a[fc[i]] -= dF*dt/V[fc[i]];
            }
        }
    }
    alpha1.correctBoundaryConditions();

    scalar lack = 0;
    forAll(a, celli)
    {
        if (sC[celli] > 0) lack += max(sC[celli] - a[celli], 0.0)*V[celli];
    }
    reduce(lack, sumOp<scalar>());
    Info<< "suspension: crust held back " << kept
        << ", crust solids not covered by alpha " << lack << endl;
}
