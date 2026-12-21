#include "bulkBoiling.H"

Foam::scalar Foam::bulkBoiling::Tsat(const evapCoeffs& evap, const scalar p)
{
    scalar lo = 273.15, hi = 647.0;
    for (label it = 0; it < 200 && hi - lo > 1e-10; ++it)
    {
        const scalar m = 0.5*(lo + hi);
        if (evap.pSat(m) < p) lo = m; else hi = m;
    }
    return 0.5*(lo + hi);
}


Foam::bulkBoiling::bulkBoiling
(
    const fvMesh& mesh,
    const dictionary& evapDict,
    const evapCoeffs& evap,
    const scalar pAmbient
)
:
    mesh_(mesh),
    active_(false),
    pBoil_(pAmbient),
    superheat_(0),
    alphaMin_(0.5),
    Tb_(373.15),
    mDot_(0),
    dVliq_(0),
    mTotal_(0)
{
    const dictionary* dp = evapDict.findDict("boiling");
    if (dp)
    {
        active_ = dp->getOrDefault<bool>("active", true);
        pBoil_ = dp->getOrDefault<scalar>("pressure", pAmbient);
        superheat_ = dp->getOrDefault<scalar>("superheat", 0);
        alphaMin_ = dp->getOrDefault<scalar>("alphaMin", 0.5);
    }
    if (active_)
    {
        Tb_ = Tsat(evap, pBoil_) + superheat_;
        Info<< "bulkBoiling: on, p " << pBoil_ << " Pa, T_sat "
            << Tb_ - superheat_ << " K, superheat " << superheat_
            << " K, L(T_b) " << evap.L(Tb_) << " J/kg, alphaMin "
            << alphaMin_ << endl;
    }
}


Foam::scalar Foam::bulkBoiling::correct
(
    volScalarField& alpha1,
    volScalarField& T,
    const scalarField& rhoCp1,
    const scalarField& rhoCp2,
    const scalarField& rho1,
    const evapCoeffs& evap,
    const scalarField* residual,
    scalarField* dAlpha
)
{
    mDot_ = 0;
    dVliq_ = 0;
    if (dAlpha) *dAlpha = 0;
    if (!active_) return 0;

    const scalarField& V = mesh_.V();
    scalarField& a = alpha1.primitiveFieldRef();
    scalarField& Tc = T.primitiveFieldRef();
    const scalar L = evap.L(Tb_);
    scalar m = 0, dV = 0, Tmax = -GREAT;
    label nCells = 0;
    forAll(a, celli)
    {
        Tmax = max(Tmax, Tc[celli]);
        if (a[celli] < alphaMin_ || Tc[celli] <= Tb_) continue;
        const scalar aB =
            a[celli] - (residual ? max((*residual)[celli], 0.0) : 0.0);
        if (aB <= 0) continue;
        const scalar dT = Tc[celli] - Tb_;
        const scalar c0 = a[celli]*rhoCp1[celli] + (1 - a[celli])*rhoCp2[celli];
        const scalar dc = rhoCp1[celli] - rhoCp2[celli];
        // Mass that brings the cell to T_b, at most its boilable liquid
        scalar mi =
            c0*V[celli]*dT/max(L + dc*dT/max(rho1[celli], VSMALL), SMALL);
        mi = min(mi, aB*rho1[celli]*V[celli]);
        if (mi <= 0) continue;
        const scalar da = mi/(rho1[celli]*V[celli]);
        // Energy: c1 T1 = c0 T0 - m L - (rhoCp1 - rhoCp2) da T0
        const scalar c1 = c0 - dc*da;
        Tc[celli] = (c0*Tc[celli] - mi*L/V[celli] - dc*da*Tc[celli])
            /max(c1, VSMALL);
        a[celli] -= da;
        if (dAlpha) (*dAlpha)[celli] = -da;
        m += mi;
        dV += da*V[celli];
        ++nCells;
    }
    reduce(m, sumOp<scalar>());
    reduce(dV, sumOp<scalar>());
    reduce(nCells, sumOp<label>());
    reduce(Tmax, maxOp<scalar>());
    alpha1.correctBoundaryConditions();
    T.correctBoundaryConditions();
    const scalar dt = mesh_.time().deltaTValue();
    mDot_ = m/max(dt, VSMALL);
    dVliq_ = dV;
    mTotal_ += m;
    Info<< "Boiling: mDot = " << mDot_ << " kg/s  cells " << nCells
        << "  boiled mass " << m << " total " << mTotal_ << "  T_b " << Tb_
        << "  T max " << Tmax << endl;
    return m;
}
