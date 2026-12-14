/*---------------------------------------------------------------------------*\
    demInterFoam - mesh-independent DEM contact for resolved spheres

Class
    Foam::SphereContact

Description
    Collision model for (large) spheres in a resolved CFD-DEM simulation.
    OpenFOAM's PairCollision builds cell-based interaction lists whose cost
    grows like (interaction distance / cell size)^3 per cell, which is
    prohibitive when particles span many cells. This model instead uses:
      - particle-particle: uniform bin grid of cell size d_max (O(N);
        thousands of particles);
      - optional contactPatches: non-wall patches (e.g. an inlet) that
        particles also collide with;
      - particle-wall: nearest wall face from an octree of wall faces.
    Contact law: linear spring-dashpot in the normal direction (stiffness
    kn, restitution e), Coulomb-limited viscous tangential friction (mu),
    with torque. Sub-cycling only when a contact is possible.

    Dictionary (in kinematicCloudProperties, subModels):
        collisionModel  sphereContact;
        sphereContactCoeffs
        {
            kn                      1e4;   // [N/m]
            e                       0.9;
            mu                      0.3;
            collisionResolutionSteps 20;
        }

    Limitations (v0.1): contacts between parcels on different processors
    are not detected; one nearest wall contact per particle.

\*---------------------------------------------------------------------------*/

#ifndef SphereContact_H
#define SphereContact_H

#include "CollisionModel.H"
#include "indexedOctree.H"
#include "treeDataFace.H"
#include <unordered_map>
#include <vector>
#include <cmath>
#include "Random.H"

namespace Foam
{

template<class CloudType>
class SphereContact
:
    public CollisionModel<CloudType>
{
    // Private data

        scalar kn_;
        scalar e_;
        scalar mu_;
        label nSteps_;
        scalar etaFactor_;

        labelList wallFaces_;
        autoPtr<indexedOctree<treeDataFace>> treePtr_;

    // Private Member Functions

        void buildTree()
        {
            const polyMesh& mesh = this->owner().mesh();
            DynamicList<label> faces;
            const wordList extra
            (
                this->coeffDict().template getOrDefault<wordList>
                (
                    "contactPatches", wordList()
                )
            );
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (isA<wallPolyPatch>(pp) || extra.found(pp.name()))
                {
                    forAll(pp, i)
                    {
                        faces.append(pp.start() + i);
                    }
                }
            }
            wallFaces_.transfer(faces);

            treeBoundBox bb(mesh.points());
            bb.inflate(1e-4);

            treePtr_.reset
            (
                new indexedOctree<treeDataFace>
                (
                    treeDataFace(true, mesh, wallFaces_),
                    bb,
                    8,
                    10,
                    3.0
                )
            );
        }

        //- Call f(p1, p2) for every pair closer than R1 + R2 + extra,
        //  using a uniform bin grid (O(N) for uniform sizes)
        template<class PType, class F>
        static void forNearPairs
        (
            std::vector<PType*>& ps,
            const scalar extraMax,
            F&& f
        )
        {
            const label n = ps.size();
            if (n < 2) return;
            scalar dMax = 0;
            for (const PType* p : ps) dMax = max(dMax, p->d());
            const scalar cs = max(dMax + extraMax, SMALL);
            auto keyOf = [cs](const vector& x, long& i, long& j, long& k)
            {
                i = long(std::floor(x.x()/cs));
                j = long(std::floor(x.y()/cs));
                k = long(std::floor(x.z()/cs));
            };
            auto hashOf = [](long i, long j, long k)
            {
                return (i*73856093L) ^ (j*19349663L) ^ (k*83492791L);
            };
            std::unordered_map<long, std::vector<label>> bins;
            bins.reserve(2*n);
            std::vector<long> I(n), J(n), K(n);
            for (label a = 0; a < n; ++a)
            {
                keyOf(ps[a]->position(), I[a], J[a], K[a]);
                bins[hashOf(I[a], J[a], K[a])].push_back(a);
            }
            for (label a = 0; a < n; ++a)
            {
                for (long di = -1; di <= 1; ++di)
                for (long dj = -1; dj <= 1; ++dj)
                for (long dk = -1; dk <= 1; ++dk)
                {
                    auto it = bins.find(hashOf(I[a] + di, J[a] + dj, K[a] + dk));
                    if (it == bins.end()) continue;
                    for (const label b : it->second)
                    {
                        // Hash collisions: check the true bin indices
                        if
                        (
                            b <= a
                         || I[b] != I[a] + di || J[b] != J[a] + dj
                         || K[b] != K[a] + dk
                        )
                        {
                            continue;
                        }
                        f(*ps[a], *ps[b]);
                    }
                }
            }
        }

        scalar eta(const scalar mEff) const
        {
            return etaFactor_*2.0*Foam::sqrt(mEff*kn_);
        }

        //- Contact force on body 1 (and torques on 1 and 2)
        void contact
        (
            const vector& n,        // unit normal from 1 to 2
            const scalar overlap,
            const scalar R1,
            const scalar R2,
            const vector& U1,
            const vector& U2,
            const vector& w1,
            const vector& w2,
            const scalar mEff,
            vector& F1,
            vector& T1,
            vector& T2
        ) const
        {
            // Velocity of 1 relative to 2 at the contact point
            const vector vRel
            (
                (U1 + (w1 ^ (R1*n))) - (U2 + (w2 ^ (-R2*n)))
            );
            const scalar vn = (vRel & n);
            const vector vt(vRel - vn*n);

            const scalar et = eta(mEff);
            scalar Fn = kn_*overlap + et*vn;    // repulsive magnitude
            Fn = max(Fn, scalar(0));

            vector Ft(Zero);
            const scalar mvt = mag(vt);
            if (mvt > VSMALL)
            {
                Ft = -min(mu_*Fn, et*mvt)*vt/mvt;
            }

            F1 = -Fn*n + Ft;
            T1 = ((R1*n) ^ Ft);
            T2 = ((-R2*n) ^ (-Ft));
        }

public:

    TypeName("sphereContact");

    SphereContact(const dictionary& dict, CloudType& owner)
    :
        CollisionModel<CloudType>(dict, owner, typeName),
        kn_(this->coeffDict().template get<scalar>("kn")),
        e_(this->coeffDict().template getOrDefault<scalar>("e", 0.9)),
        mu_(this->coeffDict().template getOrDefault<scalar>("mu", 0.3)),
        nSteps_
        (
            this->coeffDict().template getOrDefault<label>
            (
                "collisionResolutionSteps", 20
            )
        ),
        etaFactor_(0)
    {
        const scalar le = Foam::log(max(e_, scalar(1e-6)));
        etaFactor_ = -le/Foam::sqrt(sqr(constant::mathematical::pi) + sqr(le));
        buildTree();
    }

    SphereContact(const SphereContact<CloudType>& cm)
    :
        CollisionModel<CloudType>(cm),
        kn_(cm.kn_),
        e_(cm.e_),
        mu_(cm.mu_),
        nSteps_(cm.nSteps_),
        etaFactor_(cm.etaFactor_)
    {
        buildTree();
    }

    virtual autoPtr<CollisionModel<CloudType>> clone() const
    {
        return autoPtr<CollisionModel<CloudType>>
        (
            new SphereContact<CloudType>(*this)
        );
    }

    virtual ~SphereContact() = default;

    virtual bool active() const
    {
        return true;
    }

    virtual bool controlsWallInteraction() const
    {
        return true;
    }

    //- Sub-cycles: resolve the contact time when any contact is possible
    virtual label nSubCycles() const
    {
        const scalar dt = this->owner().db().time().deltaTValue();
        bool possible = false;
        scalar mMin = GREAT;

        for (const auto& p : this->owner())
        {
            mMin = min(mMin, p.mass());
        }

        // Proximity check (travel within the step + 10% radius margin)
        scalar uMax = 0;
        std::vector<const typename CloudType::parcelType*> ps;
        for (const auto& p : this->owner())
        {
            ps.push_back(&p);
            uMax = max(uMax, mag(p.U()));
        }
        for (const auto* p1 : ps)
        {
            if (possible) break;
            const scalar R1 = 0.5*p1->d();
            const scalar reach1 = mag(p1->U())*dt + 0.1*R1;
            if (treePtr_.valid())
            {
                const pointIndexHit hit =
                    treePtr_->findNearest(p1->position(), sqr(R1 + reach1));
                if (hit.hit())
                {
                    possible = true;
                }
            }
        }
        if (!possible)
        {
            scalar dMax = 0;
            for (const auto* p : ps) dMax = max(dMax, p->d());
            forNearPairs
            (
                ps, 2*uMax*dt + 0.1*dMax,
                [&](const auto& p1, const auto& p2)
                {
                    const scalar reach =
                        (mag(p1.U()) + mag(p2.U()))*dt + 0.1*0.5*p1.d();
                    if
                    (
                        mag(p1.position() - p2.position())
                      < 0.5*(p1.d() + p2.d()) + reach
                    )
                    {
                        possible = true;
                    }
                }
            );
        }

        possible = returnReduceOr(possible);
        reduce(mMin, minOp<scalar>());

        if (!possible)
        {
            return 1;
        }

        const scalar tc =
            constant::mathematical::pi*Foam::sqrt(0.5*mMin/kn_);
        return max(1, label(std::ceil(dt/(tc/nSteps_))));
    }

    virtual void collide()
    {
        auto& cloud = this->owner();

        for (auto& p : cloud)
        {
            p.f() = Zero;
            p.torque() = Zero;
        }

        // Particle-particle (bin grid)
        std::vector<typename CloudType::parcelType*> ps;
        for (auto& p : cloud) ps.push_back(&p);
        forNearPairs
        (
            ps, 0,
            [&](auto& p1, auto& p2)
            {
                const scalar R1 = 0.5*p1.d();
                const scalar R2 = 0.5*p2.d();
                const vector dx(p2.position() - p1.position());
                const scalar dist = mag(dx);
                const scalar overlap = R1 + R2 - dist;
                if (overlap <= 0 || dist < VSMALL)
                {
                    return;
                }
                const vector n(dx/dist);
                const scalar m1 = p1.mass(), m2 = p2.mass();
                vector F1, T1, T2;
                contact
                (
                    n, overlap, R1, R2, p1.U(), p2.U(),
                    p1.omega(), p2.omega(), m1*m2/(m1 + m2), F1, T1, T2
                );
                p1.f() += F1;
                p2.f() -= F1;
                p1.torque() += T1;
                p2.torque() += T2;
            }
        );

        // Particle-wall
        if (treePtr_.valid())
        {
            for (auto& p : cloud)
            {
                const scalar R = 0.5*p.d();
                const pointIndexHit hit =
                    treePtr_->findNearest(p.position(), sqr(R));
                if (!hit.hit())
                {
                    continue;
                }
                const vector dx(hit.point() - p.position());
                const scalar dist = mag(dx);
                if (dist < VSMALL || dist >= R)
                {
                    continue;
                }
                const vector n(dx/dist);
                vector F1, T1, T2;
                contact
                (
                    n, R - dist, R, GREAT, p.U(), Zero,
                    p.omega(), Zero, p.mass(), F1, T1, T2
                );
                // Wall lever arm is R (contact point on the sphere surface)
                T1 = ((R*n) ^ (F1 - (F1 & n)*n));
                p.f() += F1;
                p.torque() += T1;
            }
        }
    }
};

} // End namespace Foam

#endif
