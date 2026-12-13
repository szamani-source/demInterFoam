/*---------------------------------------------------------------------------*\
    demInterFoam - resolved CFD-DEM coupling for VOF flows (ESI OpenFOAM v2606)
\*---------------------------------------------------------------------------*/

#include "resolvedCoupling.H"
#include "fvcGrad.H"
#include "fvcDiv.H"
#include "fvcFlux.H"
#include "fvmLaplacian.H"
#include "zeroGradientFvPatchFields.H"
#include "fixedValueFvPatchFields.H"
#include "OFstream.H"
#include "mathematicalConstants.H"
#include "unitConversion.H"

// * * * * * * * * * * * * * * * * Constructor * * * * * * * * * * * * * * * //

Foam::resolvedCoupling::resolvedCoupling
(
    const fvMesh& mesh,
    basicKinematicCollidingCloud& cloud,
    const volScalarField& rho,
    const uniformDimensionedVectorField& g
)
:
    mesh_(mesh),
    cloud_(cloud),
    rho_(rho),
    g_(g),
    dict_
    (
        IOobject
        (
            "resolvedCouplingProperties",
            mesh.time().constant(),
            mesh,
            IOobject::MUST_READ,
            IOobject::NO_WRITE
        )
    ),
    theta_
    (
        Foam::degToRad(scalar(dict_.getOrDefault<scalar>("contactAngle", 90.0)))
    ),
    nSample_(dict_.getOrDefault<label>("nSample", 5)),
    nExtrapolation_(dict_.getOrDefault<label>("nExtrapolation", 2)),
    project_(dict_.getOrDefault<bool>("projection", true)),
    maxParticleCo_(dict_.getOrDefault<scalar>("maxParticleCo", 0.2)),
    hMin_(GREAT),
    lambda_
    (
        IOobject
        (
            "lambda",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::AUTO_WRITE
        ),
        mesh,
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    nSolid_
    (
        IOobject
        (
            "nSolid",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedVector(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    phiIB_
    (
        IOobject
        (
            "phiIB",
            mesh.time().timeName(),
            mesh,
            IOobject::NO_READ,
            IOobject::NO_WRITE
        ),
        mesh,
        dimensionedScalar(dimLength*dimLength/dimTime, Zero),
        [&]()
        {
            const volScalarField& p =
                mesh.lookupObject<volScalarField>("p_rgh");
            wordList types(p.boundaryField().size());
            forAll(types, patchi)
            {
                const auto& pp = p.boundaryField()[patchi];
                if (pp.fixesValue() || pp.type() == "totalPressure")
                {
                    types[patchi] = fixedValueFvPatchScalarField::typeName;
                }
                else if (pp.patch().coupled() || pp.constraintOverride())
                {
                    types[patchi] = pp.patch().type();
                }
                else
                {
                    types[patchi] = zeroGradientFvPatchScalarField::typeName;
                }
            }
            return types;
        }()
    ),
    owner_(mesh.nCells(), -1),
    cellRadius_(mesh.nCells(), Zero),
    cellBb_(mesh.nCells()),
    haveMomInt0_(false)
{
    const pointField& pts = mesh_.points();
    const cellList& cells = mesh_.cells();
    const faceList& faces = mesh_.faces();

    forAll(cells, celli)
    {
        const labelList cPts(cells[celli].labels(faces));
        boundBox bb(pts, cPts, false);
        cellBb_[celli] = bb;
        cellRadius_[celli] = 0.5*mag(bb.span());
        hMin_ = min(hMin_, cmptMin(bb.span()));
    }
    reduce(hMin_, minOp<scalar>());

    const_cast<fvMesh&>(mesh_).setFluxRequired(phiIB_.name());

    Info<< "resolvedCoupling: contactAngle = " << (theta_*180.0/constant::mathematical::pi)
        << " deg, nSample = " << nSample_
        << ", nExtrapolation = " << nExtrapolation_
        << ", projection = " << project_ << nl << endl;
}


// * * * * * * * * * * * * * Private Member Functions  * * * * * * * * * * * //

void Foam::resolvedCoupling::gatherParticles()
{
    // Pack local parcels: procId id x(3) U(3) omega(3) d mass = 13 values
    const label nv = 13;

    List<scalarList> all(Pstream::nProcs());
    scalarList& mine = all[Pstream::myProcNo()];
    mine.setSize(nv*cloud_.size());

    label i = 0;
    for (const auto& p : cloud_)
    {
        const point x(p.position());
        const vector om(p.omega());
        mine[i++] = p.origProc();
        mine[i++] = p.origId();
        mine[i++] = x.x();  mine[i++] = x.y();  mine[i++] = x.z();
        mine[i++] = p.U().x(); mine[i++] = p.U().y(); mine[i++] = p.U().z();
        mine[i++] = om.x(); mine[i++] = om.y(); mine[i++] = om.z();
        mine[i++] = p.d();
        mine[i++] = p.nParticle()*p.mass();
    }

    Pstream::allGatherList(all);

    DynamicList<particleInfo> parts;
    for (const scalarList& l : all)
    {
        for (label j = 0; j < l.size(); j += nv)
        {
            particleInfo pi;
            pi.procId = label(l[j] + 0.5);
            pi.id = label(l[j+1] + 0.5);
            pi.x = point(l[j+2], l[j+3], l[j+4]);
            pi.U = vector(l[j+5], l[j+6], l[j+7]);
            pi.omega = vector(l[j+8], l[j+9], l[j+10]);
            pi.d = l[j+11];
            pi.mass = l[j+12];
            parts.append(pi);
        }
    }

    particles_.transfer(parts);
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

void Foam::resolvedCoupling::moveParticles()
{
    const scalar dt = mesh_.time().deltaTValue();
    const vector g(g_.value());

    auto impulse = [&](const scalar frac)
    {
        for (auto& p : cloud_)
        {
            const scalar m = p.nParticle()*p.mass();
            vector F(m*g);
            vector T(Zero);

            const auto iter = forceIndex_.cfind(key(p.origProc(), p.origId()));
            if (iter.good())
            {
                F += force_[iter.val()];
                T += torque_[iter.val()];
            }

            p.U() += frac*dt*F/m;
            p.angularMomentum() += frac*dt*T/p.nParticle();
        }
    };

    // Full hydrodynamic + gravity kick, then the DEM leapfrog (contacts).
    // Keeps the stored particle velocity consistent at rest on a wall.
    impulse(1.0);
    cloud_.evolve();
}


void Foam::resolvedCoupling::updateSolidFraction()
{
    gatherParticles();

    const vectorField& C = mesh_.C();
    scalarField& lam = lambda_.primitiveFieldRef();
    vectorField& ns = nSolid_.primitiveFieldRef();

    lam = 0;
    ns = Zero;
    owner_ = -1;

    scalarField bestDist(mesh_.nCells(), GREAT);

    const label n = nSample_;

    forAll(particles_, k)
    {
        const particleInfo& pk = particles_[k];
        const scalar R = 0.5*pk.d;

        forAll(C, celli)
        {
            const vector dr(C[celli] - pk.x);
            const scalar dist = mag(dr);
            const scalar rc = cellRadius_[celli];

            // Band of two cell radii outside the surface is tagged as well,
            // so the normal is known for extrapolation and forcing
            if (dist - 2*rc > R)
            {
                continue;
            }

            scalar l = 0;
            if (dist + rc <= R)
            {
                l = 1;
            }
            else if (dist - rc < R)
            {
                const boundBox& bb = cellBb_[celli];
                const vector span(bb.span());
                label in = 0;
                for (label a = 0; a < n; ++a)
                {
                    for (label b = 0; b < n; ++b)
                    {
                        for (label c = 0; c < n; ++c)
                        {
                            const point s
                            (
                                bb.min()
                              + cmptMultiply
                                (
                                    span,
                                    vector
                                    (
                                        (a + 0.5)/n,
                                        (b + 0.5)/n,
                                        (c + 0.5)/n
                                    )
                                )
                            );
                            if (magSqr(s - pk.x) <= R*R)
                            {
                                ++in;
                            }
                        }
                    }
                }
                l = scalar(in)/scalar(n*n*n);
            }

            lam[celli] = min(lam[celli] + l, scalar(1));

            const scalar surfDist = mag(dist - R);
            if (surfDist < bestDist[celli])
            {
                bestDist[celli] = surfDist;
                owner_[celli] = k;
                ns[celli] = (dist > SMALL ? dr/dist : vector(0, 0, 1));
            }
        }
    }

    lambda_.correctBoundaryConditions();
    nSolid_.correctBoundaryConditions();
}


void Foam::resolvedCoupling::extrapolateAlpha(volScalarField& alpha1)
{
    if (particles_.empty())
    {
        return;
    }

    const scalarField& lam = lambda_.primitiveField();
    const vectorField& ns = nSolid_.primitiveField();
    const vectorField& C = mesh_.C();
    const labelUList& own = mesh_.owner();
    const labelUList& nei = mesh_.neighbour();
    const vectorField& Sf = mesh_.Sf().primitiveField();
    const cellList& cells = mesh_.cells();

    // Solid cells ordered from the surface inwards (largest distance from the
    // particle centre first) so one Gauss-Seidel sweep propagates values
    DynamicList<label> solid;
    DynamicList<scalar> key;
    forAll(lam, celli)
    {
        if (lam[celli] >= 0.5 && owner_[celli] >= 0)
        {
            solid.append(celli);
            key.append(-mag(C[celli] - particles_[owner_[celli]].x));
        }
    }

    if (returnReduceAnd(solid.empty()))
    {
        return;
    }

    labelList order(sortedOrder(key));

    const scalar sinT = Foam::sin(theta_);
    const scalar cosT = Foam::cos(theta_);

    for (label pass = 0; pass < nExtrapolation_; ++pass)
    {
        const volVectorField gradAlpha(fvc::grad(alpha1));
        scalarField& a = alpha1.primitiveFieldRef();

        for (const label oi : order)
        {
            const label celli = solid[oi];
            const vector& n = ns[celli];

            // Extrapolation direction: lies in the virtual interface, which
            // meets the surface at theta (through the liquid, alpha1 = 1)
            //   m = -cos(theta) n + sin(theta) t   (unit normal towards liquid)
            //   e =  sin(theta) n + cos(theta) t   (e . m = 0, e . n > 0)
            vector e(n);
            const vector m(gradAlpha[celli]);
            const vector mt(m - (m & n)*n);
            const scalar h = 2*cellRadius_[celli];
            if (mag(mt) > 0.01/h)
            {
                const vector t(mt/mag(mt));
                e = sinT*n + cosT*t;
            }

            scalar sw = 0, sa = 0;
            for (const label facei : cells[celli])
            {
                if (facei >= mesh_.nInternalFaces())
                {
                    continue;
                }
                const bool isOwn = (own[facei] == celli);
                const label nb = isOwn ? nei[facei] : own[facei];
                const vector s(isOwn ? Sf[facei] : -Sf[facei]);
                const scalar w = (e & s);
                if (w > 0)
                {
                    sw += w;
                    sa += w*a[nb];
                }
            }

            if (sw > VSMALL)
            {
                a[celli] = sa/sw;
            }
        }

        alpha1.correctBoundaryConditions();
    }
}


void Foam::resolvedCoupling::correctVelocity
(
    volVectorField& U,
    surfaceScalarField& phi,
    volScalarField& p_rgh
)
{
    const label np = particles_.size();
    const scalar dt = mesh_.time().deltaTValue();
    const vector g(g_.value());

    List<vector> Fibm(np, Zero), Tibm(np, Zero);
    List<vector> Fb(np, Zero), Tb(np, Zero);
    List<vector> M(np, Zero), L(np, Zero);

    const scalarField& lam = lambda_.primitiveField();
    const scalarField& rho = rho_.primitiveField();
    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    vectorField& Uc = U.primitiveFieldRef();

    forAll(lam, celli)
    {
        const scalar l = lam[celli];
        const label k = owner_[celli];
        if (l <= 0 || k < 0)
        {
            continue;
        }

        const particleInfo& pk = particles_[k];
        const vector r(C[celli] - pk.x);
        const vector Ut(pk.U + (pk.omega ^ r));
        const scalar mc = l*rho[celli]*V[celli];

        const vector f(mc*(Uc[celli] - Ut)/dt);
        Fibm[k] += f;
        Tibm[k] += (r ^ f);

        Fb[k] -= mc*g;
        Tb[k] -= (r ^ (mc*g));

        M[k] += mc*Ut;
        L[k] += (r ^ (mc*Ut));

        Uc[celli] = (1 - l)*Uc[celli] + l*Ut;
    }

    U.correctBoundaryConditions();

    Pstream::listReduce(Fibm, sumOp<vector>());
    Pstream::listReduce(Tibm, sumOp<vector>());
    Pstream::listReduce(Fb, sumOp<vector>());
    Pstream::listReduce(Tb, sumOp<vector>());
    Pstream::listReduce(M, sumOp<vector>());
    Pstream::listReduce(L, sumOp<vector>());

    // Internal-fluid inertia uses the momentum of the previous step for the
    // same particle (matched by id; zero for new particles)
    List<vector> Fin(np, Zero), Tin(np, Zero);
    if (haveMomInt0_)
    {
        forAll(particles_, k)
        {
            const auto iter =
                forceIndex_.cfind
                (
                    key(particles_[k].procId, particles_[k].id)
                );
            if (iter.good() && iter.val() < momInt0_.size())
            {
                Fin[k] = (M[k] - momInt0_[iter.val()])/dt;
                Tin[k] = (L[k] - angMomInt0_[iter.val()])/dt;
            }
        }
    }

    force_.setSize(np);
    torque_.setSize(np);
    forceIndex_.clear();
    forAll(particles_, k)
    {
        force_[k] = Fibm[k] + Fb[k] + Fin[k];
        torque_[k] = Tibm[k] + Tb[k] + Tin[k];
        forceIndex_.set(key(particles_[k].procId, particles_[k].id), k);
    }
    momInt0_ = M;
    angMomInt0_ = L;
    haveMomInt0_ = true;

    // Projection: restore a divergence-free flux after the forcing
    phi = fvc::flux(U);
    if (project_)
    {
        phiIB_.storePrevIter();
        fvScalarMatrix phiIBEqn
        (
            fvm::laplacian(phiIB_) == fvc::div(phi)
        );
        if (phiIB_.needReference())
        {
            phiIBEqn.setReference(0, 0);
        }
        phiIBEqn.solve(mesh_.solver("phiIB"));

        phi -= phiIBEqn.flux();
        U -= fvc::grad(phiIB_);
        U.correctBoundaryConditions();
    }

    // Log
    static autoPtr<OFstream> osPtr;
    if (Pstream::master() && !osPtr)
    {
        mkDir(mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling");
        osPtr.reset
        (
            new OFstream
            (
                mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling"
               /"particles.dat"
            )
        );
        osPtr()
            << "# t procId id x y z Ux Uy Uz Fx Fy Fz "
            << "FibmZ FbuoyZ FinertZ Tx Ty Tz wx wy wz" << nl;
    }
    if (Pstream::master())
    {
        OFstream& os = osPtr();
        forAll(particles_, k)
        {
            const particleInfo& pk = particles_[k];
            os  << mesh_.time().value() << ' ' << pk.procId << ' ' << pk.id
                << ' ' << pk.x.x() << ' ' << pk.x.y() << ' ' << pk.x.z()
                << ' ' << pk.U.x() << ' ' << pk.U.y() << ' ' << pk.U.z()
                << ' ' << force_[k].x() << ' ' << force_[k].y()
                << ' ' << force_[k].z()
                << ' ' << Fibm[k].z() << ' ' << Fb[k].z() << ' ' << Fin[k].z()
                << ' ' << torque_[k].x() << ' ' << torque_[k].y()
                << ' ' << torque_[k].z()
                << ' ' << pk.omega.x() << ' ' << pk.omega.y()
                << ' ' << pk.omega.z() << nl;
        }
        os.flush();
    }
}


Foam::scalar Foam::resolvedCoupling::maxDeltaT() const
{
    scalar Umax = SMALL;
    for (const auto& p : cloud_)
    {
        Umax = max(Umax, mag(p.U()));
    }
    reduce(Umax, maxOp<scalar>());
    return maxParticleCo_*hMin_/Umax;
}


void Foam::resolvedCoupling::info() const
{
    forAll(particles_, k)
    {
        Info<< "resolvedCoupling: particle " << k
            << " x = " << particles_[k].x
            << " U = " << particles_[k].U
            << " F = " << (k < force_.size() ? force_[k] : vector::zero)
            << nl;
    }
}


// ************************************************************************* //
