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

    Parallel: parcels within reach of a processor boundary are sent to all
    processors as referred (ghost) copies, as OpenFOAM's InteractionLists /
    PairCollision do (Foundation and ESI lines alike): each processor
    evaluates its real parcels against local and referred parcels and keeps
    the force on its real parcel only (the owner of the other parcel does
    the mirror evaluation). The contact law has no tangential history, so
    no collision records need to travel. Wall faces of the whole mesh are
    gathered into one triangulated surface, so a parcel near a processor
    boundary also feels wall faces owned by the neighbour.

    Cyclic (translational) patches, in serial and as processorCyclic in
    parallel: parcels within reach of a cyclic face are also referred as
    periodic images (shifted by each combination of the periods, see
    periodicImages.H), so contacts across the periodic plane are found.
    A parcel never interacts with its own image (origProc/origId).

    Limitations: one nearest wall contact per particle; rotational cyclics
    are not referred.

\*---------------------------------------------------------------------------*/

#ifndef SphereContact_H
#define SphereContact_H

#include "CollisionModel.H"
#include "indexedOctree.H"
#include "treeDataFace.H"
#include <unordered_map>
#include <algorithm>
#include <vector>
#include <cmath>
#include "Random.H"
#include "processorPolyPatch.H"
#include "triSurface.H"
#include "triSurfaceSearch.H"
#include "globalIndex.H"
#include "cyclicPolyPatch.H"
#include "periodicImages.H"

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

        //- Particle-particle contacts (false: walls only, e.g. with the
        //  MP-PIC packing stress taking their place). Default true
        bool particleContacts_;

        //- Wall (and contactPatches) faces of the whole mesh, triangulated
        autoPtr<triSurface> wallSurf_;
        autoPtr<triSurfaceSearch> wallSearch_;

        //- Local coupled (processor and cyclic) faces, for referring parcels
        labelList procFaces_;

        //- Periodic images of the mesh (empty without cyclics)
        periodicImages periodic_;
        autoPtr<indexedOctree<treeDataFace>> procTreePtr_;

        //- Referred (ghost) parcel from another processor
        struct Ghost
        {
            point x;
            vector U;
            vector w;
            scalar d;
            scalar m;
            label proc;     // origProc of the real parcel
            label id;       // origId of the real parcel
            bool fixed;     // inactive parcel (locked in a crust)
        };

    // Private Member Functions

        void buildTree()
        {
            const polyMesh& mesh = this->owner().mesh();
            const wordList extra
            (
                this->coeffDict().template getOrDefault<wordList>
                (
                    "contactPatches", wordList()
                )
            );

            // Wall faces fan-triangulated, gathered from all processors
            DynamicList<point> pts;
            DynamicList<labelledTri> tris;
            DynamicList<label> pf;
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (isA<processorPolyPatch>(pp) || isA<cyclicPolyPatch>(pp))
                {
                    forAll(pp, i) pf.append(pp.start() + i);
                    continue;
                }
                if (!(isA<wallPolyPatch>(pp) || extra.found(pp.name())))
                {
                    continue;
                }
                forAll(pp, i)
                {
                    const face& f = pp[i];
                    const label p0 = pts.size();
                    for (const label pi : f) pts.append(mesh.points()[pi]);
                    for (label k = 1; k + 1 < f.size(); ++k)
                    {
                        tris.append(labelledTri(p0, p0 + k, p0 + k + 1, 0));
                    }
                }
            }
            procFaces_.transfer(pf);

            List<pointField> allPts(Pstream::nProcs());
            List<List<labelledTri>> allTris(Pstream::nProcs());
            allPts[Pstream::myProcNo()] = pts;
            allTris[Pstream::myProcNo()] = tris;
            Pstream::allGatherList(allPts);
            Pstream::allGatherList(allTris);
            DynamicList<point> gp;
            DynamicList<labelledTri> gt;
            forAll(allPts, proci)
            {
                const label off = gp.size();
                gp.append(allPts[proci]);
                for (labelledTri t : allTris[proci])
                {
                    t[0] += off; t[1] += off; t[2] += off;
                    gt.append(t);
                }
            }
            wallSearch_.clear();
            wallSurf_.reset(new triSurface(List<labelledTri>(gt), pointField(gp)));
            wallSearch_.reset(new triSurfaceSearch(wallSurf_()));

            procTreePtr_.clear();
            if (procFaces_.size())
            {
                treeBoundBox bb(mesh.points());
                bb.inflate(1e-4);
                procTreePtr_.reset
                (
                    new indexedOctree<treeDataFace>
                    (
                        treeDataFace(true, mesh, procFaces_), bb, 8, 10, 3.0
                    )
                );
            }
        }

        //- Nearest wall point within sqrt(r2) of x
        pointIndexHit nearestWall(const point& x, const scalar r2) const
        {
            if (!wallSearch_ || !wallSurf_().size())
            {
                return pointIndexHit();
            }
            return wallSearch_().tree().findNearest(x, r2);
        }

        //- Referred copies of the parcels that are within 'reach' of a
        //  processor or cyclic face: unshifted copies from the other
        //  processors, plus periodic images (all processors, this one
        //  included) shifted by each period combination (collective call)
        std::vector<Ghost> gatherGhosts(const scalar reach) const
        {
            std::vector<Ghost> out;
            if (!Pstream::parRun() && !periodic_.active())
            {
                return out;
            }
            DynamicList<scalar> mine;
            for (const auto& p : this->owner())
            {
                if (!procTreePtr_) break;
                const pointIndexHit h =
                    procTreePtr_->findNearest(p.position(), sqr(reach));
                if (!h.hit()) continue;
                const vector om(p.omega());
                mine.append(p.position().x()); mine.append(p.position().y());
                mine.append(p.position().z());
                mine.append(p.U().x()); mine.append(p.U().y()); mine.append(p.U().z());
                mine.append(om.x()); mine.append(om.y()); mine.append(om.z());
                mine.append(p.d()); mine.append(p.mass());
                mine.append(scalar(p.origProc())); mine.append(scalar(p.origId()));
                mine.append(p.active() ? 0 : 1);
            }
            List<scalarList> all(Pstream::nProcs());
            all[Pstream::myProcNo()] = mine;
            Pstream::allGatherList(all);
            const label nS = 14;
            forAll(all, proci)
            {
                const scalarList& l = all[proci];
                for (label j = 0; j + nS - 1 < l.size(); j += nS)
                {
                    Ghost g;
                    g.x = point(l[j], l[j+1], l[j+2]);
                    g.U = vector(l[j+3], l[j+4], l[j+5]);
                    g.w = vector(l[j+6], l[j+7], l[j+8]);
                    g.d = l[j+9];
                    g.m = l[j+10];
                    g.proc = label(std::lround(l[j+11]));
                    g.id = label(std::lround(l[j+12]));
                    g.fixed = (l[j+13] > 0.5);
                    if (proci != Pstream::myProcNo())
                    {
                        out.push_back(g);
                    }
                    for (const vector& sh : periodic_.shifts())
                    {
                        Ghost gi(g);
                        gi.x += sh;
                        out.push_back(gi);
                    }
                }
            }
            return out;
        }

        //- Calls f(p, ghost) for every real parcel p within
        //  0.5*(d_p + d_g) + extra of a ghost
        template<class PType, class F>
        static void forGhostPairs
        (
            std::vector<PType*>& ps,
            const std::vector<Ghost>& gs,
            const scalar extra,
            F&& f
        )
        {
            if (gs.empty() || ps.empty()) return;
            // Bin the ghosts (cell size: largest contact distance) so each
            // parcel only checks ghosts in its 27 neighbouring bins; the
            // candidates are visited in their original order, so forces sum
            // exactly as in the all-pairs loop
            scalar dMax = 0;
            for (const PType* p : ps) dMax = max(dMax, p->d());
            for (const Ghost& g : gs) dMax = max(dMax, g.d);
            const scalar cs = max(dMax + extra, SMALL);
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
            const label ng = gs.size();
            std::unordered_map<long, std::vector<label>> bins;
            bins.reserve(2*ng);
            std::vector<long> I(ng), J(ng), K(ng);
            for (label b = 0; b < ng; ++b)
            {
                keyOf(gs[b].x, I[b], J[b], K[b]);
                bins[hashOf(I[b], J[b], K[b])].push_back(b);
            }
            std::vector<label> cand;
            for (PType* p : ps)
            {
                long i, j, k;
                keyOf(p->position(), i, j, k);
                cand.clear();
                for (long di = -1; di <= 1; ++di)
                for (long dj = -1; dj <= 1; ++dj)
                for (long dk = -1; dk <= 1; ++dk)
                {
                    auto it = bins.find(hashOf(i + di, j + dj, k + dk));
                    if (it == bins.end()) continue;
                    for (const label b : it->second)
                    {
                        if
                        (
                            I[b] == i + di && J[b] == j + dj && K[b] == k + dk
                        )
                        {
                            cand.push_back(b);
                        }
                    }
                }
                std::sort(cand.begin(), cand.end());
                for (const label b : cand)
                {
                    const Ghost& g = gs[b];
                    if (g.proc == p->origProc() && g.id == p->origId())
                    {
                        continue;   // own periodic image
                    }
                    const scalar r = 0.5*(p->d() + g.d) + extra;
                    if (magSqr(g.x - p->position()) < r*r)
                    {
                        f(*p, g);
                    }
                }
            }
        }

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
        etaFactor_(0),
        particleContacts_
        (
            this->coeffDict().template getOrDefault<bool>
            (
                "particleContacts", true
            )
        ),
        periodic_(owner.mesh())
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
        etaFactor_(cm.etaFactor_),
        particleContacts_(cm.particleContacts_),
        periodic_(cm.owner().mesh())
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
            if (!p.active()) continue;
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
            if (!p1->active()) continue;
            const scalar R1 = 0.5*p1->d();
            const scalar reach1 = mag(p1->U())*dt + 0.1*R1;
            if (nearestWall(p1->position(), sqr(R1 + reach1)).hit())
            {
                possible = true;
            }
        }
        if (!possible && particleContacts_)
        {
            scalar dMax = 0;
            for (const auto* p : ps) dMax = max(dMax, p->d());
            forNearPairs
            (
                ps, 2*uMax*dt + 0.1*dMax,
                [&](const auto& p1, const auto& p2)
                {
                    if (!p1.active() && !p2.active()) return;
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

        // Referred parcels near processor boundaries (collective)
        if (particleContacts_)
        {
            scalar dMax = 0;
            for (const auto* p : ps) dMax = max(dMax, p->d());
            reduce(dMax, maxOp<scalar>());
            reduce(uMax, maxOp<scalar>());
            const scalar extra = 2*uMax*dt + 0.1*dMax;
            const std::vector<Ghost> gs = gatherGhosts(dMax + extra);
            std::vector<const typename CloudType::parcelType*> cps(ps);
            forGhostPairs
            (
                cps, gs, extra,
                [&](const auto& p, const Ghost& g)
                {
                    if (p.active() || !g.fixed) possible = true;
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
        if (particleContacts_)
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
                // Inactive parcels (locked in a crust) are fixed bodies
                const bool fix1 = !p1.active(), fix2 = !p2.active();
                if (fix1 && fix2) return;
                const vector n(dx/dist);
                const scalar m1 = p1.mass(), m2 = p2.mass();
                const scalar mEff =
                    fix1 ? m2 : (fix2 ? m1 : m1*m2/(m1 + m2));
                vector F1, T1, T2;
                contact
                (
                    n, overlap, R1, R2, p1.U(), p2.U(),
                    p1.omega(), p2.omega(), mEff, F1, T1, T2
                );
                p1.f() += F1;
                p2.f() -= F1;
                p1.torque() += T1;
                p2.torque() += T2;
            }
        );

        // Real-referred pairs: force on the real parcel only
        if (particleContacts_)
        {
            scalar dMax = 0;
            for (const auto* p : ps) dMax = max(dMax, p->d());
            reduce(dMax, maxOp<scalar>());
            const std::vector<Ghost> gs = gatherGhosts(dMax);
            forGhostPairs
            (
                ps, gs, 0,
                [&](auto& p1, const Ghost& g)
                {
                    const scalar R1 = 0.5*p1.d();
                    const scalar R2 = 0.5*g.d;
                    const vector dx(g.x - p1.position());
                    const scalar dist = mag(dx);
                    const scalar overlap = R1 + R2 - dist;
                    if (overlap <= 0 || dist < VSMALL)
                    {
                        return;
                    }
                    if (!p1.active() && g.fixed) return;
                    const vector n(dx/dist);
                    const scalar m1 = p1.mass(), m2 = g.m;
                    const scalar mEff =
                        !p1.active() ? m2 : (g.fixed ? m1 : m1*m2/(m1 + m2));
                    vector F1, T1, T2;
                    contact
                    (
                        n, overlap, R1, R2, p1.U(), g.U,
                        p1.omega(), g.w, mEff, F1, T1, T2
                    );
                    p1.f() += F1;
                    p1.torque() += T1;
                }
            );
        }

        // Particle-wall (wall faces of the whole mesh)
        {
            for (auto& p : cloud)
            {
                const scalar R = 0.5*p.d();
                const pointIndexHit hit = nearestWall(p.position(), sqr(R));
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

        // Inactive parcels (locked in a crust) do not move
        for (auto& p : cloud)
        {
            if (!p.active())
            {
                p.f() = Zero;
                p.torque() = Zero;
                p.U() = Zero;
                p.angularMomentum() = Zero;
            }
        }
    }
};

} // End namespace Foam

#endif
