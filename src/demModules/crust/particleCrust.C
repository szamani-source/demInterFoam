/*---------------------------------------------------------------------------*\
    demInterFoam - crust / locking module for point particles
    (see particleCrust.H)
\*---------------------------------------------------------------------------*/

#include "particleCrust.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "fvcGrad.H"
#include "mathematicalConstants.H"
#include <unordered_map>
#include <algorithm>
#include <cmath>
#include <array>

// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

bool Foam::particleCrust::present(const fvMesh& mesh)
{
    IOobject io
    (
        "crustProperties", mesh.time().constant(), mesh,
        IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
    );
    return io.typeHeaderOk<IOdictionary>(true);
}


Foam::particleCrust::particleCrust(const fvMesh& mesh)
:
    mesh_(mesh),
    dict_
    (
        IOobject
        (
            "crustProperties", mesh.time().constant(), mesh,
            IOobject::MUST_READ, IOobject::NO_WRITE
        )
    ),
    criterion_(dict_.getOrDefault<word>("criterion", "coverage")),
    zLock_(dict_.getOrDefault<label>("zLock", criterion_ == "coverage" ? 3 : 4)),
    contactTol_(dict_.getOrDefault<scalar>("contactTol", 0.02)),
    phiLock_(dict_.getOrDefault<scalar>("phiLock", 0.55)),
    coverageLock_(dict_.getOrDefault<scalar>("coverageLock", 0.8)),
    nLockSteps_(dict_.getOrDefault<label>("nLockSteps", 5)),
    lockFraction_(dict_.getOrDefault<scalar>("lockFraction", 0.5)),
    centre_(dict_.getOrDefault<point>("centre", point::zero)),
    diffusionExponent_(dict_.getOrDefault<scalar>("diffusionExponent", 1)),
    writeInterval_(max(dict_.getOrDefault<label>("writeInterval", 10), 1)),
    fDomain_(1),
    jammed_(false),
    jamSteps_(0),
    coverage_(0),
    tLock_(-1),
    RLock_(-1),
    nCalls_(0)
{
    if
    (
        criterion_ != "coverage" && criterion_ != "contacts"
     && criterion_ != "solidsFraction"
    )
    {
        FatalIOErrorInFunction(dict_)
            << "criterion " << criterion_
            << ": expected coverage, contacts or solidsFraction"
            << exit(FatalIOError);
    }

    // Symmetry planes (non-processor patches have the same index on every
    // processor; a patch may have no faces on some of them)
    const polyBoundaryMesh& pbm = mesh.boundaryMesh();
    const label nP = pbm.nNonProcessor();
    const scalar Lref = mag(mesh.bounds().span());
    label nThrough = 0;
    for (label patchi = 0; patchi < nP; ++patchi)
    {
        const polyPatch& pp = pbm[patchi];
        const bool isSym =
            isA<symmetryPlanePolyPatch>(pp) || isA<symmetryPolyPatch>(pp);
        vector sumSf(Zero);
        vector sumCA(Zero);
        scalar sumA = 0;
        if (isSym)
        {
            forAll(pp, i)
            {
                const vector& Sf = pp.faceAreas()[i];
                sumSf += Sf;
                sumCA += mag(Sf)*pp.faceCentres()[i];
                sumA += mag(Sf);
            }
        }
        reduce(sumSf, sumOp<vector>());
        reduce(sumCA, sumOp<vector>());
        reduce(sumA, sumOp<scalar>());
        if (!isSym || sumA < VSMALL) continue;
        const vector n(sumSf/max(mag(sumSf), VSMALL));
        const point p0(sumCA/sumA);
        symP_.append(p0);
        symN_.append(n);
        if (mag((centre_ - p0) & n) < 1e-6*Lref)
        {
            ++nThrough;
        }
    }
    fDomain_ = Foam::pow(0.5, scalar(nThrough));

    Info<< "Crust module (constant/crustProperties): criterion "
        << criterion_ << ", coverageLock " << coverageLock_
        << ", zLock " << zLock_ << ", contactTol "
        << contactTol_ << ", phiLock " << phiLock_ << ", nLockSteps "
        << nLockSteps_ << ", centre " << centre_ << ", domain fraction "
        << fDomain_ << ", diffusionExponent " << diffusionExponent_ << endl;

    if (Pstream::master())
    {
        const fileName dir
        (
            mesh.time().globalPath()/"postProcessing"/"crust"
        );
        mkDir(dir);
        os_.reset
        (
            new OFstream(dir/word("crust_" + mesh.time().timeName() + ".dat"))
        );
        os_()
            << "# t nLocked nTotal fLocked rLockedMean rCrustIn rCrustOut"
            << " porosity rFront Vliquid Rliquid tLock RLock coverage"
            << " nSurface" << nl
            << "# radii from centre " << centre_ << ", domain fraction "
            << fDomain_ << nl;
    }
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::particleCrust::contacts
(
    const List<point>& x,
    const scalarList& d,
    const periodicImages& periodic,
    List<DynamicList<label>>& nbr,
    labelList& nMirror
) const
{
    const label np = x.size();
    nbr.setSize(np);
    for (auto& l : nbr) l.clear();
    nMirror.setSize(np);
    nMirror = 0;
    if (np == 0) return;

    scalar dMax = 0;
    for (const scalar di : d) dMax = max(dMax, di);
    const scalar bin = dMax*(1 + contactTol_);

    // Uniform bin grid
    auto cellOf = [&](const point& p)
    {
        return std::array<long, 3>
        {
            long(std::floor(p.x()/bin)),
            long(std::floor(p.y()/bin)),
            long(std::floor(p.z()/bin))
        };
    };
    auto hashOf = [](long i, long j, long k)
    {
        return (i*73856093L) ^ (j*19349663L) ^ (k*83492791L);
    };
    std::unordered_multimap<long, label> grid;
    grid.reserve(2*np);
    for (label i = 0; i < np; ++i)
    {
        const auto c = cellOf(x[i]);
        grid.emplace(hashOf(c[0], c[1], c[2]), i);
    }

    // Images to search: the point itself and its periodic shifts
    List<vector> shifts(1, Zero);
    for (const vector& s : periodic.shifts()) shifts.append(s);

    for (label i = 0; i < np; ++i)
    {
        const scalar Ri = 0.5*d[i];
        for (const vector& sh : shifts)
        {
            const point xi(x[i] + sh);
            const auto c = cellOf(xi);
            for (long a = -1; a <= 1; ++a)
            for (long b = -1; b <= 1; ++b)
            for (long e = -1; e <= 1; ++e)
            {
                const auto range =
                    grid.equal_range(hashOf(c[0] + a, c[1] + b, c[2] + e));
                for (auto it = range.first; it != range.second; ++it)
                {
                    const label j = it->second;
                    if (j == i) continue;
                    const scalar reach = (Ri + 0.5*d[j])*(1 + contactTol_);
                    if (magSqr(x[j] - xi) < sqr(reach))
                    {
                        bool dup = false;
                        for (const label q : nbr[i]) if (q == j) dup = true;
                        if (!dup) nbr[i].append(j);
                    }
                }
            }
        }
        // Mirror image across a symmetry plane
        forAll(symP_, s)
        {
            const scalar dist = mag((x[i] - symP_[s]) & symN_[s]);
            if (2*dist < 2*Ri*(1 + contactTol_))
            {
                ++nMirror[i];
            }
        }
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::label Foam::particleCrust::update
(
    const labelList& procId,
    const labelList& id,
    const List<point>& x,
    const scalarList& d,
    const boolList& atSurface,
    const scalarList& solids,
    const periodicImages& periodic,
    boolList& locked
)
{
    ++nCalls_;
    const label np = x.size();
    List<DynamicList<label>> nbr;
    labelList nMirror;
    contacts(x, d, periodic, nbr, nMirror);

    label nNew = 0;

    // Surface coverage: projected area of the particles cut by the liquid
    // surface (and of locked particles) over the area of the sphere through
    // their centres, within the domain
    {
        scalar A = 0, rS = 0;
        label nS = 0;
        for (label i = 0; i < np; ++i)
        {
            if (!atSurface[i]) continue;
            A += constant::mathematical::pi*sqr(0.5*d[i]);
            rS += mag(x[i] - centre_);
            ++nS;
        }
        nSurface_ = nS;
        coverage_ = 0;
        if (nS > 0)
        {
            rS /= nS;
            coverage_ =
                A/(fDomain_*4*constant::mathematical::pi*max(sqr(rS), VSMALL));
        }
    }

    if (criterion_ == "coverage")
    {
        // The skin is jammed once its coverage has stayed above
        // coverageLock for nLockSteps steps (random close packing of
        // frictional discs: ~0.77-0.84). From then on: surface particles
        // with a contact lock, and the network below them locks through
        // particles with at least zLock contacts.
        for (label i = 0; i < np; ++i)
        {
            if (locked[i]) jammed_ = true;   // restart with locks
        }
        if (!jammed_)
        {
            jamSteps_ = (coverage_ >= coverageLock_) ? jamSteps_ + 1 : 0;
            if (jamSteps_ >= nLockSteps_)
            {
                jammed_ = true;
                Info<< "Crust: surface jammed, coverage " << coverage_
                    << " (" << nSurface_ << " surface particles)" << endl;
            }
        }
        if (!jammed_)
        {
            return 0;
        }
        for (label i = 0; i < np; ++i)
        {
            if
            (
                !locked[i] && atSurface[i]
             && nbr[i].size() + nMirror[i] >= 1
            )
            {
                locked[i] = true;
                ++nNew;
            }
        }
        bool changed = true;
        while (changed)
        {
            changed = false;
            for (label i = 0; i < np; ++i)
            {
                if (locked[i]) continue;
                if (nbr[i].size() + nMirror[i] < zLock_ && !atSurface[i])
                {
                    continue;
                }
                for (const label j : nbr[i])
                {
                    if (locked[j])
                    {
                        locked[i] = true;
                        ++nNew;
                        changed = true;
                        break;
                    }
                }
            }
        }
        return nNew;
    }

    // Jammed: enough contacts (or a dense enough neighbourhood)
    boolList jammed(np, false);
    for (label i = 0; i < np; ++i)
    {
        if (criterion_ == "contacts")
        {
            jammed[i] = (nbr[i].size() + nMirror[i] >= zLock_);
        }
        else
        {
            jammed[i] = (i < solids.size() && solids[i] >= phiLock_);
        }
    }

    // Persistence counters (keyed by parcel identity: the global list is
    // reordered when parcels change processor)
    HashTable<label, labelPair, labelPair::hasher> newCount;
    boolList ready(np, false);
    for (label i = 0; i < np; ++i)
    {
        if (locked[i] || !jammed[i]) continue;
        const labelPair key(procId[i], id[i]);
        const label c = jamCount_.lookup(key, 0) + 1;
        newCount.set(key, c);
        ready[i] = (c >= nLockSteps_);
    }
    jamCount_.transfer(newCount);

    // Lock: ready and on the surface, then through the jammed network
    for (label i = 0; i < np; ++i)
    {
        if (ready[i] && !locked[i] && atSurface[i])
        {
            locked[i] = true;
            ++nNew;
        }
    }
    bool changed = (nNew > 0);
    while (changed)
    {
        changed = false;
        for (label i = 0; i < np; ++i)
        {
            if (!ready[i] || locked[i]) continue;
            for (const label j : nbr[i])
            {
                if (locked[j])
                {
                    locked[i] = true;
                    ++nNew;
                    changed = true;
                    break;
                }
            }
        }
    }
    return nNew;
}


void Foam::particleCrust::write
(
    const List<point>& x,
    const scalarList& d,
    const boolList& locked,
    const volScalarField& alpha,
    const volScalarField& alphac
)
{
    const label np = x.size();
    const scalar pi = constant::mathematical::pi;

    // Locked particles: radii and solid volume (global lists)
    DynamicList<scalar> rIn, rOut;
    scalar rSum = 0, Vs = 0;
    label nL = 0;
    for (label i = 0; i < np; ++i)
    {
        if (!locked[i]) continue;
        const scalar r = mag(x[i] - centre_);
        rIn.append(r - 0.5*d[i]);
        rOut.append(r + 0.5*d[i]);
        rSum += r;
        Vs += pi/6*pow3(d[i]);
        ++nL;
    }
    const scalar fL = (np > 0) ? scalar(nL)/np : 0;
    scalar rMean = -1, rCi = -1, rCo = -1, poro = -1;
    if (nL > 0)
    {
        std::sort(rIn.begin(), rIn.end());
        std::sort(rOut.begin(), rOut.end());
        rMean = rSum/nL;
        rCi = rIn[label(0.1*(nL - 1) + 0.5)];
        rCo = rOut[label(0.9*(nL - 1) + 0.5)];
        const scalar Vshell =
            fDomain_*4.0/3.0*pi*(pow3(rCo) - pow3(max(rCi, 0.0)));
        poro = (Vshell > VSMALL) ? 1 - Vs/Vshell : -1;
    }
    // A restart from a time with locks already in place: the lock time is
    // in the earlier run's crust.dat, not this one's start time
    if (nCalls_ == 1 && nL > 0)
    {
        lockedAtStart_ = true;
    }
    if (!lockedAtStart_ && tLock_ < 0 && nL > 0 && fL >= lockFraction_)
    {
        tLock_ = mesh_.time().value();
        RLock_ = rCo;
        Info<< "Crust: locked at t = " << tLock_ << " s, outer radius "
            << RLock_ << " m (" << nL << " of " << np << " particles)"
            << endl;
    }

    if (nCalls_ % writeInterval_ != 0 && nCalls_ > 1)
    {
        return;
    }

    // Liquid: volume (pore space included) and the receding front
    const volVectorField gA(fvc::grad(alpha));
    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    scalar Vl = 0, wSum = 0, wr = 0;
    forAll(V, ci)
    {
        Vl += alpha[ci]*alphac[ci]*V[ci];
        const scalar w = mag(gA[ci])*V[ci];
        if (alpha[ci] > 1e-3 && alpha[ci] < 1 - 1e-3)
        {
            wSum += w;
            wr += w*mag(C[ci] - centre_);
        }
    }
    reduce(Vl, sumOp<scalar>());
    reduce(wSum, sumOp<scalar>());
    reduce(wr, sumOp<scalar>());
    const scalar rF = (wSum > VSMALL) ? wr/wSum : -1;
    const scalar Rl = Foam::cbrt(3*Vl/(4*pi*fDomain_));

    if (os_)
    {
        os_()
            << mesh_.time().value() << ' ' << nL << ' ' << np << ' ' << fL
            << ' ' << rMean << ' ' << rCi << ' ' << rCo << ' ' << poro
            << ' ' << rF << ' ' << Vl << ' ' << Rl << ' ' << tLock_ << ' '
            << RLock_ << ' ' << coverage_ << ' ' << nSurface_ << nl;
        os_().flush();
    }
}


// ************************************************************************* //
