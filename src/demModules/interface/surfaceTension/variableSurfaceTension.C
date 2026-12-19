/*---------------------------------------------------------------------------*\
    demInterFoam - shared modules (libdemModules)
    Variable surface tension and Marangoni stress, see variableSurfaceTension.H
\*---------------------------------------------------------------------------*/

#include "variableSurfaceTension.H"
#include "syncTools.H"

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

Foam::variableSurfaceTension::variableSurfaceTension
(
    const fvMesh& mesh,
    const dictionary& dict,
    scalar sigmaCase
)
:
    mesh_(mesh),
    model_(dict.getOrDefault<word>("model", "linear")),
    sigma0_(dict.getOrDefault<scalar>("sigma0", sigmaCase)),
    T0_(dict.getOrDefault<scalar>("T0", 298.15)),
    dSigmadT_(dict.getOrDefault<scalar>("dSigmadT", 0)),
    sigmaTScale_(dict.getOrDefault<scalar>("sigmaTScale", 1)),
    marangoni_(dict.getOrDefault<bool>("marangoni", true)),
    marangoniForm_(dict.getOrDefault<word>("marangoniForm", "cell")),
    removeNetForce_
    (
        dict.getOrDefault<word>("marangoniNetForce", "keep") == "remove"
    ),
    marangoniStart_(dict.getOrDefault<scalar>("marangoniStart", 0)),
    marangoniRamp_(dict.getOrDefault<scalar>("marangoniRamp", 0)),
    variableNormal_
    (
        dict.getOrDefault<word>("normalForce", "variable") == "variable"
    ),
    surfaceTemperature_
    (
        dict.getOrDefault<word>("surfaceTemperature", "liquid")
    ),
    alphaLiquid_(dict.getOrDefault<scalar>("alphaLiquid", 0.99)),
    nLayers_(dict.getOrDefault<label>("nLayers", 3)),
    nSmooth_(dict.getOrDefault<label>("nSmooth", 8)),
    liquidDepth_(dict.getOrDefault<label>("liquidDepth", 0)),
    TName_(dict.getOrDefault<word>("TName", "T")),
    soluteField_(dict.getOrDefault<word>("soluteField", "none")),
    dSigmadC_(dict.getOrDefault<scalar>("dSigmadC", 0)),
    c0_(dict.getOrDefault<scalar>("c0", 0)),
    sigmaMin_(dict.getOrDefault<scalar>("sigmaMin", 0)),
    sigma_
    (
        IOobject
        (
            "sigmaST",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            dict.getOrDefault<bool>("writeFields", true)
          ? IOobject::AUTO_WRITE
          : IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimMass/sqr(dimTime), sigma0_),
        fvPatchFieldBase::zeroGradientType()
    ),
    timeIndex_(-1)
{
    if (model_ != "constant" && model_ != "linear" && model_ != "water")
    {
        FatalIOErrorInFunction(dict)
            << "Unknown surface tension model " << model_
            << " (constant | linear | water)" << exit(FatalIOError);
    }
    if (marangoniForm_ != "cell" && marangoniForm_ != "face")
    {
        FatalIOErrorInFunction(dict)
            << "marangoniForm " << marangoniForm_ << " (cell | face)"
            << exit(FatalIOError);
    }
    if (surfaceTemperature_ != "liquid" && surfaceTemperature_ != "cell")
    {
        FatalIOErrorInFunction(dict)
            << "surfaceTemperature " << surfaceTemperature_
            << " (liquid | cell)" << exit(FatalIOError);
    }
    {
        const word nf(dict.getOrDefault<word>("normalForce", "variable"));
        if (nf != "variable" && nf != "reference")
        {
            FatalIOErrorInFunction(dict)
                << "normalForce " << nf << " (variable | reference)"
                << exit(FatalIOError);
        }
    }
    if (model_ == "linear" && !dict.found("dSigmadT"))
    {
        FatalIOErrorInFunction(dict)
            << "model linear needs dSigmadT" << exit(FatalIOError);
    }
    if (model_ != "constant" && !dict.found("T0"))
    {
        FatalIOErrorInFunction(dict)
            << "T0 (temperature at which sigma = sigma0) is required"
            << exit(FatalIOError);
    }

    const scalar dT = 0.01;
    Info<< "Surface tension module (constant/surfaceTensionProperties): model "
        << model_ << ", sigma0 " << sigma0_ << " N/m at T0 " << T0_
        << " K, dsigma/dT " << sigmaTScale_*(g(T0_ + dT) - g(T0_ - dT))/(2*dT)
        << " N/m/K (sigmaTScale " << sigmaTScale_ << ")"
        << ", Marangoni stress " << (marangoni() ? "on" : "off")
        << ", normal force sigma "
        << (variableNormal_ ? "local" : "sigma0 (reference)")
        << ", surface temperature " << surfaceTemperature_
        << (surfaceTemperature_ == "liquid"
            ? (
                  " (liquidDepth " + Foam::name(liquidDepth_)
                + ", nSmooth " + Foam::name(nSmooth_) + ")"
              ).c_str()
            : "")
        << ", Marangoni form " << marangoniForm_
        << (removeNetForce_ ? ", net Marangoni force removed" : "");
    if (marangoniStart_ > 0 || marangoniRamp_ > 0)
    {
        Info<< ", Marangoni stress from t = " << marangoniStart_
            << " s, ramp " << marangoniRamp_ << " s";
    }
    if (soluteField_ != "none")
    {
        Info<< ", solutal: " << soluteField_ << " dsigma/dc " << dSigmadC_;
    }
    Info<< endl;
}


Foam::autoPtr<Foam::variableSurfaceTension> Foam::variableSurfaceTension::New
(
    const fvMesh& mesh,
    scalar sigmaCase
)
{
    IOobject io
    (
        "surfaceTensionProperties",
        mesh.time().constant(),
        mesh,
        IOobject::MUST_READ,
        IOobject::NO_WRITE,
        IOobject::NO_REGISTER
    );
    if (!io.typeHeaderOk<IOdictionary>(true))
    {
        return nullptr;
    }
    const IOdictionary d(io);
    if (!d.getOrDefault<bool>("active", true))
    {
        return nullptr;
    }
    return autoPtr<variableSurfaceTension>
    (
        new variableSurfaceTension(mesh, d, sigmaCase)
    );
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalar Foam::variableSurfaceTension::g(const scalar T) const
{
    if (model_ == "linear")
    {
        return dSigmadT_*T;
    }
    if (model_ == "water")
    {
        // IAPWS (1994) release on the surface tension of ordinary water
        const scalar tau = max(1 - T/647.096, 0.0);
        return 235.8e-3*Foam::pow(tau, 1.256)*(1 - 0.625*tau);
    }
    return 0;
}


Foam::scalar Foam::variableSurfaceTension::sigma
(
    const scalar T,
    const scalar c
) const
{
    scalar s = sigma0_;
    if (model_ != "constant")
    {
        s += sigmaTScale_*(g(T) - g(T0_));
    }
    if (soluteField_ != "none")
    {
        s += dSigmadC_*(c - c0_);
    }
    return variableNormal_ ? max(s, sigmaMin_) : s;
}


Foam::tmp<Foam::volScalarField> Foam::variableSurfaceTension::surfaceValue
(
    const volScalarField& f,
    const volScalarField& alpha1
) const
{
    tmp<volScalarField> tfs(new volScalarField(f.name() + "Surface", f));
    if (surfaceTemperature_ == "cell")
    {
        return tfs;
    }

    // Liquid-side value extended across the interface: each layer takes the
    // mean of its known point neighbours (as the capillary potential
    // extension in resolvedCoupling), point sums synchronised over
    // processor and cyclic points
    scalarField& v = tfs.ref().primitiveFieldRef();
    boolList known(mesh_.nCells(), false);
    forAll(known, celli)
    {
        known[celli] = (alpha1[celli] >= alphaLiquid_);
    }
    const labelListList& cellPoints = mesh_.cellPoints();
    const labelListList& pointCells = mesh_.pointCells();
    // Skip liquidDepth layers of liquid next to non-liquid cells
    for (label layer = 0; layer < liquidDepth_; ++layer)
    {
        scalarField pU(mesh_.nPoints(), Zero);
        forAll(pointCells, pi)
        {
            for (const label cj : pointCells[pi])
            {
                if (!known[cj]) { pU[pi] = 1; break; }
            }
        }
        syncTools::syncPointList(mesh_, pU, maxEqOp<scalar>(), scalar(0));
        boolList newKnown(known);
        forAll(known, celli)
        {
            if (!known[celli]) continue;
            for (const label pi : cellPoints[celli])
            {
                if (pU[pi] > 0.5) { newKnown[celli] = false; break; }
            }
        }
        known = newKnown;
    }
    for (label layer = 0; layer < nLayers_ + liquidDepth_; ++layer)
    {
        scalarField pS(mesh_.nPoints(), Zero), pN(mesh_.nPoints(), Zero);
        forAll(pointCells, pi)
        {
            for (const label cj : pointCells[pi])
            {
                if (known[cj])
                {
                    pS[pi] += v[cj];
                    pN[pi] += 1;
                }
            }
        }
        syncTools::syncPointList(mesh_, pS, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh_, pN, plusEqOp<scalar>(), scalar(0));
        boolList newKnown(known);
        scalarField newV(v);
        forAll(v, celli)
        {
            if (known[celli]) continue;
            scalar s = 0, n = 0;
            for (const label pi : cellPoints[celli])
            {
                s += pS[pi];
                n += pN[pi];
            }
            if (n > 0.5)
            {
                newV[celli] = s/n;
                newKnown[celli] = true;
            }
        }
        v = newV;
        known = newKnown;
    }
    // Smoothing passes over the band (known cells): mean over the point
    // neighbours that are in the band
    for (label pass = 0; pass < nSmooth_; ++pass)
    {
        scalarField pS(mesh_.nPoints(), Zero), pN(mesh_.nPoints(), Zero);
        forAll(pointCells, pi)
        {
            for (const label cj : pointCells[pi])
            {
                if (known[cj])
                {
                    pS[pi] += v[cj];
                    pN[pi] += 1;
                }
            }
        }
        syncTools::syncPointList(mesh_, pS, plusEqOp<scalar>(), scalar(0));
        syncTools::syncPointList(mesh_, pN, plusEqOp<scalar>(), scalar(0));
        scalarField newV(v);
        forAll(v, celli)
        {
            if (!known[celli]) continue;
            scalar s = 0, n = 0;
            for (const label pi : cellPoints[celli])
            {
                s += pS[pi];
                n += pN[pi];
            }
            if (n > 0.5)
            {
                newV[celli] = s/n;
            }
        }
        v = newV;
    }
    tfs.ref().correctBoundaryConditions();
    return tfs;
}


void Foam::variableSurfaceTension::correct(const volScalarField& alpha1) const
{
    if (timeIndex_ == mesh_.time().timeIndex())
    {
        return;
    }
    timeIndex_ = mesh_.time().timeIndex();

    if (model_ == "constant" && soluteField_ == "none")
    {
        return;
    }

    scalarField& s = sigma_.primitiveFieldRef();
    s = sigma0_;
    if (model_ != "constant")
    {
        if (!mesh_.foundObject<volScalarField>(TName_))
        {
            FatalErrorInFunction
                << "surfaceTensionProperties: temperature field " << TName_
                << " not found (demInterFoam needs constant/"
                << "evaporationProperties with solveEnergy true)"
                << exit(FatalError);
        }
        const volScalarField Ts
        (
            surfaceValue(mesh_.lookupObject<volScalarField>(TName_), alpha1)
        );
        forAll(s, celli)
        {
            s[celli] += sigmaTScale_*(g(Ts[celli]) - g(T0_));
        }
    }
    if (soluteField_ != "none")
    {
        const volScalarField cs
        (
            surfaceValue(mesh_.lookupObject<volScalarField>(soluteField_), alpha1)
        );
        forAll(s, celli)
        {
            s[celli] += dSigmadC_*(cs[celli] - c0_);
        }
    }
    // Floor only where sigma itself enters the normal force: with
    // normalForce reference only grad(sigma) matters, and in scaled cases
    // (sigmaTScale >> 1, small sigma0) sigma0 + scale*(g(T) - g(T0)) goes
    // negative a fraction of a kelvin from T0; a floor would erase the
    // gradient there
    if (variableNormal_)
    {
        s = max(s, sigmaMin_);
    }
    sigma_.correctBoundaryConditions();
}


Foam::scalar Foam::variableSurfaceTension::marangoniFactor() const
{
    const scalar t = mesh_.time().value();
    if (t < marangoniStart_) return 0;
    if (marangoniRamp_ <= 0) return 1;
    return min((t - marangoniStart_)/marangoniRamp_, scalar(1));
}


Foam::tmp<Foam::surfaceScalarField>
Foam::variableSurfaceTension::marangoniForce
(
    const volScalarField& alpha1,
    const surfaceVectorField& nHatf,
    const surfaceVectorField& gradAlphaf
) const
{
    const volVectorField gS(fvc::grad(sigma_));
    if (marangoniForm_ == "cell")
    {
        // Cell force (I - n n).grad(sigma) |grad(alpha)|, interpolated and
        // projected on the face normal
        const volVectorField gA(fvc::grad(alpha1, "nHat"));
        const volScalarField magGA(mag(gA));
        const dimensionedScalar small
        (
            "small", magGA.dimensions(),
            1e-8/Foam::cbrt(gAverage(mesh_.V().field()))
        );
        const volVectorField nc(gA/(magGA + small));
        const volVectorField fM((gS - nc*(nc & gS))*magGA);
        tmp<surfaceScalarField> tF
        (
            marangoniFactor()*(fvc::interpolate(fM) & mesh_.Sf())/mesh_.magSf()
        );
        tF.ref().rename("marangoniForce");
        return tF;
    }

    // Face form: compact snGrad for S.grad(sigma), interpolated cell
    // gradient for the normal part that is removed
    const surfaceVectorField gSf(fvc::interpolate(gS));
    tmp<surfaceScalarField> tF
    (
        (
            fvc::snGrad(sigma_)
          - ((mesh_.Sf()/mesh_.magSf()) & nHatf)*(nHatf & gSf)
        )*mag(gradAlphaf)*marangoniFactor()
    );
    tF.ref().rename("marangoniForce");
    return tF;
}


// ************************************************************************* //
