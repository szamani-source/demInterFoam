/*---------------------------------------------------------------------------*\
    demInterFoam - mesh-independent DEM contact for resolved spheres

Class
    Foam::SphereContact

Description
    Collision model for (large) spheres in a resolved CFD-DEM simulation.
    OpenFOAM's PairCollision builds cell-based interaction lists whose cost
    grows like (interaction distance / cell size)^3 per cell, which is
    prohibitive when particles span many cells. This model instead uses:
      - particle-particle: direct pair search over the parcels (O(N^2),
        fine for up to a few hundred resolved particles);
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
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (isA<wallPolyPatch>(pp))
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

        const auto& cloud = this->owner();
        for (const auto& p : cloud)
        {
            mMin = min(mMin, p.mass());
        }

        // Proximity check (travel within the step + 10% radius margin)
        for (const auto& p1 : cloud)
        {
            const scalar R1 = 0.5*p1.d();
            const scalar reach1 = mag(p1.U())*dt + 0.1*R1;

            if (treePtr_.valid())
            {
                const pointIndexHit hit =
                    treePtr_->findNearest(p1.position(), sqr(R1 + reach1));
                if (hit.hit())
                {
                    possible = true;
                    break;
                }
            }

            for (const auto& p2 : cloud)
            {
                if (&p2 <= &p1)
                {
                    continue;
                }
                const scalar R2 = 0.5*p2.d();
                const scalar reach = reach1 + mag(p2.U())*dt;
                if (mag(p1.position() - p2.position()) < R1 + R2 + reach)
                {
                    possible = true;
                    break;
                }
            }
            if (possible)
            {
                break;
            }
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

        // Particle-particle
        for (auto& p1 : cloud)
        {
            for (auto& p2 : cloud)
            {
                if (&p2 <= &p1)
                {
                    continue;
                }
                const scalar R1 = 0.5*p1.d();
                const scalar R2 = 0.5*p2.d();
                const vector dx(p2.position() - p1.position());
                const scalar dist = mag(dx);
                const scalar overlap = R1 + R2 - dist;
                if (overlap <= 0 || dist < VSMALL)
                {
                    continue;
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
        }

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
