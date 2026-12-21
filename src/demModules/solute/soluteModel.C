#include "soluteModel.H"
#include "fvm.H"
#include "fvc.H"
#include "zeroGradientFvPatchFields.H"

namespace
{
Foam::wordList wPatchTypes(const Foam::volScalarField& a)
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

//- Cells of a field that have a face neighbour (coupled faces included)
//  with flag > 0.5
Foam::boolList touchesFlag(const Foam::volScalarField& flag)
{
    using namespace Foam;
    const fvMesh& mesh = flag.mesh();
    boolList touches(mesh.nCells(), false);
    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    forAll(own, facei)
    {
        if (flag[nei[facei]] > 0.5) touches[own[facei]] = true;
        if (flag[own[facei]] > 0.5) touches[nei[facei]] = true;
    }
    forAll(flag.boundaryField(), patchi)
    {
        const fvPatchScalarField& pf = flag.boundaryField()[patchi];
        if (!pf.coupled()) continue;
        const scalarField fn(pf.patchNeighbourField());
        const labelUList& fc = mesh.boundary()[patchi].faceCells();
        forAll(fc, i)
        {
            if (fn[i] > 0.5) touches[fc[i]] = true;
        }
    }
    return touches;
}
}


Foam::soluteModel::soluteModel
(
    const fvMesh& mesh,
    const volScalarField& alpha1,
    const scalar rhoLiquid
)
:
    mesh_(mesh),
    dict_
    (
        IOdictionary
        (
            IOobject
            (
                "soluteProperties", mesh.time().constant(), mesh,
                IOobject::MUST_READ, IOobject::NO_WRITE
            )
        )
    ),
    rhoL_(rhoLiquid),
    D_(dict_.getOrDefault<scalar>("D", 1e-9)),
    w0_(dict_.getOrDefault<scalar>("w0", 0.05)),
    alphaMin_(dict_.getOrDefault<scalar>("alphaMin", 1e-3)),
    transport_(dict_.getOrDefault<bool>("transport", true)),
    hwCorrection_(dict_.getOrDefault<bool>("hardtWondraCorrection", true)),
    activity_(dict_.getOrDefault<word>("activity", "none")),
    Ms_(dict_.getOrDefault<scalar>("molWeightSolute", 58.44)),
    Mw_(dict_.getOrDefault<scalar>("molWeightSolvent", 18.015)),
    vantHoff_(dict_.getOrDefault<scalar>("vantHoff", 1)),
    norrishK_(dict_.getOrDefault<scalar>("norrishK", 0)),
    activityValue_(dict_.getOrDefault<scalar>("activityValue", 1)),
    activityTable_(),
    precipitation_(dict_.getOrDefault<bool>("precipitation", false)),
    wSat0_(dict_.getOrDefault<scalar>("wSat", 0.264)),
    dWSatdT_(dict_.getOrDefault<scalar>("dWSatdT", 0)),
    TSat0_(dict_.getOrDefault<scalar>("TSat0", 298.15)),
    supersaturation_(dict_.getOrDefault<scalar>("supersaturation", 1)),
    nucleation_(dict_.getOrDefault<word>("nucleation", "surface")),
    rhoCrystal_(dict_.getOrDefault<scalar>("rhoCrystal", 2165)),
    precipitationTime_(dict_.getOrDefault<scalar>("precipitationTime", 0)),
    sGrowthMin_(dict_.getOrDefault<scalar>("sGrowthMin", 1e-3)),
    TName_(dict_.getOrDefault<word>("TName", "T")),
    w_
    (
        IOobject
        (
            "wSolute", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        wPatchTypes(alpha1)
    ),
    sSolute_
    (
        IOobject
        (
            "sSolute", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        wPatchTypes(alpha1)
    ),
    aw_
    (
        IOobject
        (
            "waterActivity", mesh.time().timeName(), mesh,
            IOobject::NO_READ, IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, 1),
        wPatchTypes(alpha1)
    )
{
    if
    (
        activity_ != "none" && activity_ != "raoult" && activity_ != "norrish"
     && activity_ != "constant" && activity_ != "table"
    )
    {
        FatalIOErrorInFunction(dict_)
            << "activity " << activity_ << " unknown (none raoult norrish "
            << "constant table)" << exit(FatalIOError);
    }
    if (nucleation_ != "surface" && nucleation_ != "anywhere")
    {
        FatalIOErrorInFunction(dict_)
            << "nucleation " << nucleation_ << " unknown (surface anywhere)"
            << exit(FatalIOError);
    }
    if (activity_ == "table")
    {
        dict_.readEntry("activityTable", activityTable_);
        if (activityTable_.size() < 2)
        {
            FatalIOErrorInFunction(dict_)
                << "activityTable needs at least two (w a_w) points"
                << exit(FatalIOError);
        }
    }

    IOobject wIO
    (
        "wSolute", mesh.time().timeName(), mesh,
        IOobject::MUST_READ, IOobject::AUTO_WRITE
    );
    if (wIO.typeHeaderOk<volScalarField>(true))
    {
        w_ = volScalarField(wIO, mesh);
        Info<< "solute: read wSolute" << endl;
    }
    else
    {
        forAll(w_, celli)
        {
            w_[celli] = (alpha1[celli] > alphaMin_) ? w0_ : 0;
        }
        w_.correctBoundaryConditions();
        Info<< "solute: initial w " << w0_ << " in the liquid" << endl;
    }
    w_.oldTime();

    IOobject sIO
    (
        "sSolute", mesh.time().timeName(), mesh,
        IOobject::MUST_READ, IOobject::AUTO_WRITE
    );
    if (sIO.typeHeaderOk<volScalarField>(true))
    {
        sSolute_ = volScalarField(sIO, mesh);
        Info<< "solute: read sSolute" << endl;
    }

    forAll(aw_, celli)
    {
        aw_[celli] = (alpha1[celli] > alphaMin_) ? activityOf(w_[celli]) : 1;
    }
    aw_.correctBoundaryConditions();

    if (Pstream::master())
    {
        mkDir(mesh.time().globalPath()/"postProcessing"/"solute");
        logPtr_.reset
        (
            new OFstream
            (
                mesh.time().globalPath()/"postProcessing"/"solute"
               /("solute_" + mesh.time().timeName() + ".dat")
            )
        );
        logPtr_()
            << "# time dissolved[kg] precipitate[kg] total[kg] wMean wSurf"
            << " wMax liquidVolume[m3] nPrecipitateCells(s>=sGrowthMin)"
            << " precipitatedThisStep(cells)" << nl;
        logPtr_().precision(12);
    }

    Info<< "solute module: D " << D_ << " transport " << transport_
        << " activity " << activity_;
    if (activity_ == "raoult" || activity_ == "norrish")
    {
        Info<< " (Ms " << Ms_ << " Mw " << Mw_ << " i " << vantHoff_
            << " K " << norrishK_ << ")";
    }
    Info<< " precipitation " << precipitation_;
    if (precipitation_)
    {
        Info<< " (wSat " << wSat0_ << " dWSatdT " << dWSatdT_
            << " S_crit " << supersaturation_ << " nucleation "
            << nucleation_ << " rhoCrystal " << rhoCrystal_
            << " time " << precipitationTime_ << " sGrowthMin "
            << sGrowthMin_ << ")";
    }
    Info<< endl;
}


Foam::scalar Foam::soluteModel::activityOf(const scalar w) const
{
    const scalar wc = min(max(w, 0.0), 1.0);
    if (activity_ == "none")
    {
        return 1;
    }
    if (activity_ == "constant")
    {
        return activityValue_;
    }
    if (activity_ == "table")
    {
        const label n = activityTable_.size();
        if (wc <= activityTable_[0].first()) return activityTable_[0].second();
        if (wc >= activityTable_[n-1].first()) return activityTable_[n-1].second();
        for (label i = 1; i < n; ++i)
        {
            if (wc <= activityTable_[i].first())
            {
                const scalar w0 = activityTable_[i-1].first();
                const scalar w1 = activityTable_[i].first();
                const scalar f = (wc - w0)/max(w1 - w0, VSMALL);
                return
                    (1 - f)*activityTable_[i-1].second()
                  + f*activityTable_[i].second();
            }
        }
        return activityTable_[n-1].second();
    }
    // Raoult / Norrish: mole fraction of water (i ions per formula unit)
    const scalar nw = (1 - wc)/Mw_;
    const scalar ns = vantHoff_*wc/Ms_;
    const scalar xw = nw/max(nw + ns, VSMALL);
    if (activity_ == "norrish")
    {
        return xw*Foam::exp(-norrishK_*sqr(1 - xw));
    }
    return xw;
}


Foam::scalar Foam::soluteModel::wSat(const label celli) const
{
    if (dWSatdT_ != 0 && mesh_.foundObject<volScalarField>(TName_))
    {
        const volScalarField& T = mesh_.lookupObject<volScalarField>(TName_);
        return max(wSat0_ + dWSatdT_*(T[celli] - TSat0_), SMALL);
    }
    return wSat0_;
}


void Foam::soluteModel::correct
(
    const volScalarField& alpha1,
    const surfaceScalarField& alphaPhi,
    const interfaceEvaporation* evapPtr
)
{
    const scalarField& a = alpha1.primitiveField();
    const scalarField& a0 = alpha1.oldTime().primitiveField();

    if (transport_)
    {
        // Cells that hold liquid in this step (before or after it)
        volScalarField wet
        (
            IOobject("soluteWet", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimless, Zero), wPatchTypes(alpha1)
        );
        forAll(wet, celli)
        {
            wet[celli] = (max(a[celli], a0[celli]) > alphaMin_) ? 1 : 0;
        }
        wet.correctBoundaryConditions();

        // Face mask: both sides wet (coupled faces: patchNeighbourField)
        surfaceScalarField wetf("soluteWetf", fvc::interpolate(wet));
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
                    pw = 0;   // no solute through walls / open boundaries
                }
            }
        }

        // Liquid fraction for the ddt (regularised in dry cells)
        volScalarField alphaR
        (
            IOobject("soluteAlphaR", mesh_.time().timeName(), mesh_),
            max(alpha1, dimensionedScalar(dimless, alphaMin_))
        );
        alphaR.oldTime() =
            max(alpha1.oldTime(), dimensionedScalar(dimless, alphaMin_));

        surfaceScalarField phiL("phiLSolute", alphaPhi*wetf);

        // Hardt-Wondra drift correction (see header)
        if
        (
            hwCorrection_ && evapPtr && evapPtr->evapActive
         && evapPtr->liquidSink == "HardtWondra"
        )
        {
            volScalarField psi
            (
                IOobject("soluteDriftPotential", mesh_.time().timeName(), mesh_),
                mesh_, dimensionedScalar(sqr(dimLength)/dimTime, Zero),
                wPatchTypes(alpha1)
            );
            volScalarField::Internal rhs
            (
                IOobject("soluteDriftSource", mesh_.time().timeName(), mesh_),
                (evapPtr->mDot() - evapPtr->psiL())
               /dimensionedScalar(dimDensity, rhoL_)
            );
            // Regularisation: tiny in the liquid (pure Neumann problem),
            // decoupling elsewhere
            volScalarField::Internal reg
            (
                IOobject("soluteDriftReg", mesh_.time().timeName(), mesh_),
                mesh_, dimensionedScalar(dimless/dimArea, Zero)
            );
            const scalarField& V = mesh_.V();
            forAll(reg, celli)
            {
                const scalar l2 = 1/Foam::pow(V[celli], 2.0/3.0);
                reg[celli] = (wet[celli] > 0.5) ? 1e-8*l2 : l2;
                if (wet[celli] < 0.5) rhs[celli] = 0;
            }
            fvScalarMatrix psiEqn
            (
                fvm::laplacian(wetf, psi, "laplacian(DSolute,wSolute)")
              - fvm::Sp(reg, psi)
             ==
                rhs
            );
            psiEqn.solve(mesh_.solverDict("soluteDrift"));
            phiL -= wetf*fvc::snGrad(psi)*mesh_.magSf();
        }

        const surfaceScalarField Df
        (
            "DSolute",
            wetf*dimensionedScalar(sqr(dimLength)/dimTime, D_)
        );

        fvScalarMatrix wEqn
        (
            fvm::ddt(alphaR, w_)
          + fvm::div(phiL, w_, "div(phiLSolute,wSolute)")
          - fvm::laplacian(Df, w_, "laplacian(DSolute,wSolute)")
        );
        // explicit solver entry: the compressible core calls this inside its
        // final PIMPLE iteration (no wSoluteFinal entry needed)
        wEqn.solve(mesh_.solverDict(w_.name()));

        // Dry residue: solute of cells that dried out (alpha < alphaMin)
        // stays there as solid (no solute lost)
        forAll(w_, celli)
        {
            if (a[celli] < alphaMin_)
            {
                if (w_[celli] > 0)
                {
                    sSolute_[celli] +=
                        rhoL_*alphaR[celli]*w_[celli]/rhoCrystal_;
                }
                w_[celli] = 0;
            }
        }
    }

    // Precipitation
    label nPrec = 0;
    if (precipitation_)
    {
        // Surface (alpha < 0.5) and precipitate neighbours
        volScalarField flag
        (
            IOobject("soluteFlag", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimless, Zero), wPatchTypes(alpha1)
        );
        forAll(flag, celli)
        {
            flag[celli] = (a[celli] < 0.5) ? 1 : 0;
        }
        flag.correctBoundaryConditions();
        const boolList touchesSurface(touchesFlag(flag));
        forAll(flag, celli)
        {
            flag[celli] = (sSolute_[celli] >= sGrowthMin_) ? 1 : 0;
        }
        flag.correctBoundaryConditions();
        const boolList touchesCrystal(touchesFlag(flag));

        const scalar dt = mesh_.time().deltaTValue();
        const scalar f =
            precipitationTime_ > 0
          ? 1 - Foam::exp(-dt/precipitationTime_)
          : 1.0;

        forAll(w_, celli)
        {
            if (a[celli] < alphaMin_) continue;
            const scalar ws = wSat(celli);
            if (w_[celli] <= ws) continue;
            const bool grows = sSolute_[celli] > 0 || touchesCrystal[celli];
            const bool nucleates =
                w_[celli] >= supersaturation_*ws
             && (nucleation_ == "anywhere" || touchesSurface[celli]);
            if (!grows && !nucleates) continue;
            const scalar dw = f*(w_[celli] - ws);
            sSolute_[celli] += rhoL_*a[celli]*dw/rhoCrystal_;
            w_[celli] -= dw;
            ++nPrec;
        }
        reduce(nPrec, sumOp<label>());
    }

    forAll(w_, celli)
    {
        w_[celli] = max(w_[celli], 0.0);
    }
    w_.correctBoundaryConditions();
    sSolute_.correctBoundaryConditions();

    forAll(aw_, celli)
    {
        aw_[celli] = (a[celli] > alphaMin_) ? activityOf(w_[celli]) : 1;
    }
    aw_.correctBoundaryConditions();

    writeLog(alpha1, nPrec);
}


void Foam::soluteModel::writeLog
(
    const volScalarField& alpha1,
    label nPrecipitated
)
{
    const scalarField& V = mesh_.V();
    const scalarField& a = alpha1.primitiveField();
    const scalarField& w = w_.primitiveField();
    const scalarField& s = sSolute_.primitiveField();

    const scalar mDiss = rhoL_*gSum(a*w*V);
    const scalar mPrec = rhoCrystal_*gSum(s*V);
    const scalar Vliq = gSum(a*V);

    // Surface cells: liquid cells (alpha > 0.5) with a face neighbour below
    // alpha 0.5
    volScalarField flag
    (
        IOobject("soluteFlagLog", mesh_.time().timeName(), mesh_),
        mesh_, dimensionedScalar(dimless, Zero), wPatchTypes(alpha1)
    );
    forAll(flag, celli)
    {
        flag[celli] = (a[celli] <= 0.5) ? 1 : 0;
    }
    flag.correctBoundaryConditions();
    const boolList surf(touchesFlag(flag));
    scalar wsV = 0, sV = 0;
    label nCr = 0;
    forAll(w, celli)
    {
        if (a[celli] > 0.5 && surf[celli])
        {
            wsV += w[celli]*V[celli];
            sV += V[celli];
        }
        if (s[celli] >= sGrowthMin_) ++nCr;
    }
    reduce(wsV, sumOp<scalar>());
    reduce(sV, sumOp<scalar>());
    reduce(nCr, sumOp<label>());
    const scalar wMean = mDiss/max(rhoL_*Vliq, VSMALL);
    const scalar wSurf = wsV/max(sV, VSMALL);
    const scalar wMax = gMax(w);

    Info<< "solute: dissolved " << mDiss << " kg, precipitate " << mPrec
        << " kg, total " << mDiss + mPrec << " kg, w mean " << wMean
        << " surface " << wSurf << " max " << wMax << ", "
        << nCr << " precipitate cells" << endl;

    if (logPtr_)
    {
        logPtr_()
            << mesh_.time().value() << ' ' << mDiss << ' ' << mPrec << ' '
            << mDiss + mPrec << ' ' << wMean << ' ' << wSurf << ' '
            << wMax << ' ' << Vliq << ' ' << nCr << ' ' << nPrecipitated
            << nl;
        logPtr_().flush();
    }
}
