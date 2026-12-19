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

    Symmetry planes (symmetryImages true, default false): parcels within
    reach of a symmetryPlane patch are also referred as mirror images (each
    combination of the planes, so octant corners get all 7 images), with
    mirrored velocity and angular velocity. A parcel does interact with its
    own image, so a symmetry plane acts on the particles exactly as the
    missing half (or octant) of the domain would. Without it, symmetry
    planes only stop parcel centres (particles can overlap their images).

    Limitations: one nearest wall contact per particle; rotational cyclics
    are not referred.

    Liquid-phase (short-range) forces, milestone M2: optional sub-dictionary
    liquidForces in sphereContactCoeffs (absent = off, results unchanged).
    The medium of a pair is liquid when the mean liquid fraction (alphaField)
    of the two particle cells is >= 0.5, else gas. Gap h = |x2 - x1| - R1 - R2
    (h = 0 in contact), Rs = R1 R2/(R1 + R2); walls use Rs = R.
      - lubrication (liquid): normal squeeze film beyond the isolated-particle
        drag (Brenner 1961 leading order, cut off smoothly at hCut):
            F_n = -6 pi mu Rs^2 (1/h - 1/hCut) v_n,   h >= hMin
        tangential (Kim & Karrila 1991, equal spheres):
            F_t = -6 pi mu (2 Rs) 4/15 ln(hCut/h) v_t
        applied as a pairwise damper c/(1 + c dt/m*) (stable for any
        sub-step); the sub-step is limited so that c dt/m* <= dampingCourant
        (default 0.1), which keeps the drag-limited approach speed within
        ~10%: the cloud integrates the sub-step with its starting velocity,
        so c dt/m* ~ 1 would halve the effective resistance.
      - vanDerWaals: F = A Rs/(6 h^2) attractive, h >= hMinVdW (Hamaker
        constant of the medium: hamakerLiquid or hamakerGas); constant at
        contact (DMT-like adhesion).
      - doubleLayer (liquid; DLVO with vanDerWaals): constant-potential
        weak-overlap repulsion for like surfaces (Hogg-Healy-Fuerstenau,
        Derjaguin approximation):
            F = 2 pi eps0 epsR kappa Rs psi^2 e^(-kappa h)/(1 + e^(-kappa h))
      - liquidBridge (gas medium, both particles still wet, liquid fraction
        > bridgeAlphaMin): pendular bridge (Rabinovich et al. 2005, sphere
        radius 2 Rs), volume Vb = bridgeVolume x the smaller particle volume,
        rupture at h = (1 + theta/2) Vb^1/3 (Lian et al. 1993):
            F = 2 pi (2 Rs) sigma cos(theta)/(1 + h/(2 d)),
            d = h/2 (sqrt(1 + 2 Vb/(pi 2 Rs h^2)) - 1)
        (bridgeModel rabinovich, default), or the toroidal approximation at
        fixed volume (bridgeModel toroidal, recommended: see
        toroidalBridge()). Checked against the exact Young-Laplace bridge
        (cases/particleM2/bridge_yl.py): the default overestimates the
        contact force by 10-85%; rupture gap within 0-12%.
    Example:
        liquidForces
        {
            alphaField      alpha.water;
            lubrication     true;  muLiquid 1e-3;  lubricationMinGap 0.01;
            lubricationCutoff 0.5;           // hMin, hCut in units of Rs
            vanDerWaals     true;  hamakerLiquid 0.8e-20; hamakerGas 6.5e-20;
            vdwMinGap 4e-10;  vdwCutoff 1;   // hMinVdW [m], cutoff [Rs]
            doubleLayer     true;  debyeLength 1e-8; surfacePotential 0.05;
            relativePermittivity 78.5;  doubleLayerCutoff 6;  // Debye lengths
            liquidBridge    true;  sigma 0.072; bridgeContactAngle 30;
            bridgeVolume 0.01;  bridgeAlphaMin 1e-3;
            bridgeModel     toroidal;        // default rabinovich
        }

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
#include "symmetryPlanePolyPatch.H"
#include "periodicImages.H"
#include "PstreamBuffers.H"
#include "treeBoundBox.H"
#include "volFields.H"
#include "unitConversion.H"
#include "constants.H"
#include "contactDrag.H"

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

        //- Bounding box of every processor's mesh (all processors), for
        //  the neighbour-only ghost exchange
        List<treeBoundBox> procBb_;

        //- Global largest diameter of the current step, set by
        //  nSubCycles() and reused by the collide() calls of its sub-steps
        //  (saves two global reductions per sub-step)
        mutable scalar dMaxStep_ = -1;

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
            scalar a;       // liquid fraction at the parcel (liquidForces)
            bool mirror = false;  // symmetry-plane image (may be its own)
        };

        //- Symmetry-plane mirror images (symmetryImages)
        bool symImages_ = false;
        //- Reflections: every non-empty combination of the symmetry planes
        //  (point on the plane, unit normal) applied in order
        List<List<Pair<vector>>> reflections_;

        //- Liquid-phase short-range forces (liquidForces sub-dictionary)
        struct LiquidForces
        {
            bool active = false;
            word alphaName = "alpha.water";
            bool lub = false;
            scalar muL = 1e-3, lubMin = 0.01, lubCut = 0.5, dampCo = 0.1;
            bool vdw = false;
            scalar AL = 0, AG = 0, vdwMin = 4e-10, vdwCut = 1;
            bool edl = false;
            scalar debye = 1e-8, psi = 0, epsR = 78.5, edlCut = 6;
            bool bridge = false;
            scalar sigma = 0.072, cosTh = 1, theta = 0, Vfrac = 0.01,
                bridgeAlphaMin = 1e-3;
            bool toroidal = false;      // bridgeModel toroidal
        };
        LiquidForces lf_;

        //- Sub-cycles of the current step (for the implicit lubrication)
        mutable label nSub_;
        bool debugLF_ = false;

        //- Largest beta dt_s/m of the drag in the sub-steps (contactDrag)
        scalar dampCo_;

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
                if (symImages_ && isA<symmetryPlanePolyPatch>(pp))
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

            // Mesh bounds of every processor (the mesh does not move)
            procBb_.setSize(Pstream::nProcs());
            procBb_[Pstream::myProcNo()] =
                mesh.nPoints() ? treeBoundBox(mesh.points()) : treeBoundBox();
            Pstream::allGatherList(procBb_);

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

        //- Symmetry planes of the mesh (all processors) and their
        //  combinations
        void buildReflections()
        {
            reflections_.clear();
            if (!symImages_) return;
            const polyMesh& mesh = this->owner().mesh();
            List<Pair<vector>> planes;
            for (const polyPatch& pp : mesh.boundaryMesh())
            {
                if (!isA<symmetryPlanePolyPatch>(pp)) continue;
                // Plane from the area-weighted patch normal and centre
                // (the patch may be empty on this processor)
                vector Sa(Zero), Ca(Zero);
                scalar A = 0;
                forAll(pp, i)
                {
                    Sa += pp.faceAreas()[i];
                    Ca += mag(pp.faceAreas()[i])*pp.faceCentres()[i];
                    A += mag(pp.faceAreas()[i]);
                }
                reduce(Sa, sumOp<vector>());
                reduce(Ca, sumOp<vector>());
                reduce(A, sumOp<scalar>());
                if (A <= VSMALL) continue;
                planes.append(Pair<vector>(Ca/A, Sa/mag(Sa)));
            }
            const label n = planes.size();
            for (label mask = 1; mask < (1 << n); ++mask)
            {
                List<Pair<vector>> r;
                for (label i = 0; i < n; ++i)
                {
                    if (mask & (1 << i)) r.append(planes[i]);
                }
                reflections_.append(r);
            }
            Info<< "sphereContact: symmetryImages with " << n
                << " symmetry plane(s), " << reflections_.size()
                << " image(s) per parcel" << endl;
        }

        //- Mirror a ghost through one combination of symmetry planes
        static Ghost reflect(const Ghost& g, const List<Pair<vector>>& r)
        {
            Ghost m(g);
            for (const Pair<vector>& pl : r)
            {
                const vector& n = pl.second();
                m.x -= 2*((m.x - pl.first()) & n)*n;
                m.U -= 2*(m.U & n)*n;
                // angular velocity is a pseudovector: w' = -(R w)
                m.w = -(m.w - 2*(m.w & n)*n);
            }
            m.mirror = true;
            return m;
        }

        //- Images of a box: the box itself (identity) when withSelf, its
        //  periodic shifts and its mirror images (corner-wise bounds)
        List<treeBoundBox> boxImages
        (
            const treeBoundBox& bb,
            const bool withSelf
        ) const
        {
            DynamicList<treeBoundBox> out;
            if (withSelf) out.append(bb);
            for (const vector& sh : periodic_.shifts())
            {
                out.append(treeBoundBox(bb.min() + sh, bb.max() + sh));
            }
            for (const List<Pair<vector>>& r : reflections_)
            {
                const pointField c(bb.points());
                treeBoundBox m(boundBox::invertedBox);
                for (point x : c)
                {
                    for (const Pair<vector>& pl : r)
                    {
                        const vector& n = pl.second();
                        x -= 2*((x - pl.first()) & n)*n;
                    }
                    m.add(x);
                }
                out.append(m);
            }
            return List<treeBoundBox>(std::move(out));
        }

        //- True when a point (or one of its images) can be within 'reach'
        //  of processor q's mesh
        bool reaches
        (
            const point& x,
            const label q,
            const scalar reach
        ) const
        {
            treeBoundBox bb(procBb_[q]);
            if (!bb.good()) return false;
            bb.grow(1.01*reach + SMALL);
            if (q != Pstream::myProcNo() && bb.contains(x)) return true;
            for (const vector& sh : periodic_.shifts())
            {
                if (bb.contains(x + sh)) return true;
            }
            for (const List<Pair<vector>>& r : reflections_)
            {
                point m(x);
                for (const Pair<vector>& pl : r)
                {
                    const vector& n = pl.second();
                    m -= 2*((m - pl.first()) & n)*n;
                }
                if (bb.contains(m)) return true;
            }
            return false;
        }

        //- Processors whose mesh (or an image of it) comes within 'reach'
        //  of this processor's mesh, or the other way round: the same,
        //  symmetric answer on every processor (global boxes, global reach)
        labelList ghostNeighbours(const scalar reach) const
        {
            const label me = Pstream::myProcNo();
            auto near = [&](const label a, const label b)
            {
                if (!procBb_[a].good() || !procBb_[b].good()) return false;
                treeBoundBox bb(procBb_[b]);
                bb.grow(1.01*reach + SMALL);
                for (const treeBoundBox& ia : boxImages(procBb_[a], a != b))
                {
                    if (ia.overlaps(bb)) return true;
                }
                return false;
            };
            DynamicList<label> out;
            forAll(procBb_, q)
            {
                if (q != me && (near(me, q) || near(q, me))) out.append(q);
            }
            return labelList(std::move(out));
        }

        //- Referred copies of the parcels within 'reach' of a processor or
        //  cyclic face: unshifted copies from the other processors, plus
        //  periodic and mirror images (this processor's parcels included).
        //  Neighbour-only exchange: a parcel goes only to the processors
        //  whose mesh it (or one of its images) can reach, by point-to-point
        //  messages between neighbouring processors (no global gather).
        //  The ghosts that are dropped cannot touch any parcel of the
        //  receiver, and the kept ones arrive in the same order as with a
        //  global gather, so the forces are bit-identical to it.
        std::vector<Ghost> gatherGhosts(const scalar reach) const
        {
            std::vector<Ghost> out;
            if (!Pstream::parRun() && !periodic_.active() && !symImages_)
            {
                return out;
            }
            const label nS = 15;
            const label me = Pstream::myProcNo();
            const labelList nbrs
            (
                Pstream::parRun() ? ghostNeighbours(reach) : labelList()
            );
            DynamicList<scalar> mine;
            List<DynamicList<scalar>> send(Pstream::nProcs());
            for (const auto& p : this->owner())
            {
                if (!procTreePtr_) break;
                const pointIndexHit h =
                    procTreePtr_->findNearest(p.position(), sqr(reach));
                if (!h.hit()) continue;
                const vector om(p.omega());
                const label j0 = mine.size();
                mine.append(p.position().x()); mine.append(p.position().y());
                mine.append(p.position().z());
                mine.append(p.U().x()); mine.append(p.U().y()); mine.append(p.U().z());
                mine.append(om.x()); mine.append(om.y()); mine.append(om.z());
                mine.append(p.d()); mine.append(p.mass());
                mine.append(scalar(p.origProc())); mine.append(scalar(p.origId()));
                mine.append(p.active() ? 0 : 1);
                mine.append(alphaAt(p));
                for (const label q : nbrs)
                {
                    if (reaches(p.position(), q, reach))
                    {
                        for (label k = 0; k < nS; ++k)
                        {
                            send[q].append(mine[j0 + k]);
                        }
                    }
                }
            }

            List<scalarList> all(Pstream::nProcs());
            if (Pstream::parRun())
            {
                PstreamBuffers pBufs(UPstream::commsTypes::nonBlocking);
                for (const label q : nbrs)
                {
                    UOPstream os(q, pBufs);
                    os << scalarList(send[q]);
                }
                pBufs.finishedNeighbourSends(nbrs);
                for (const label q : nbrs)
                {
                    UIPstream is(q, pBufs);
                    is >> all[q];
                }
            }
            all[me] = mine;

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
                    g.a = l[j+14];
                    if (proci != me)
                    {
                        out.push_back(g);
                    }
                    for (const vector& sh : periodic_.shifts())
                    {
                        Ghost gi(g);
                        gi.x += sh;
                        out.push_back(gi);
                    }
                    for (const List<Pair<vector>>& r : reflections_)
                    {
                        out.push_back(reflect(g, r));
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
                    if
                    (
                        !g.mirror
                     && g.proc == p->origProc() && g.id == p->origId()
                    )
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

        //- Liquid fraction at a parcel (its cell; 1 without liquidForces)
        template<class PType>
        scalar alphaAt(const PType& p) const
        {
            if (!lf_.active) return 1;
            const polyMesh& mesh = this->owner().mesh();
            if (!mesh.foundObject<volScalarField>(lf_.alphaName)) return 1;
            const volScalarField& a =
                mesh.lookupObject<volScalarField>(lf_.alphaName);
            const label c = p.cell();
            return (c >= 0 && c < a.size()) ? a[c] : 1;
        }

        //- Largest interaction range of the liquid forces beyond contact,
        //  for particles of radius up to Rmax
        scalar liquidRange(const scalar Rmax) const
        {
            if (!lf_.active) return 0;
            scalar r = 0;
            const scalar Rs = 0.5*Rmax;     // R* of two equal spheres
            if (lf_.lub) r = max(r, lf_.lubCut*Rs);
            if (lf_.vdw) r = max(r, lf_.vdwCut*Rs);
            if (lf_.edl) r = max(r, lf_.edlCut*lf_.debye);
            if (lf_.bridge)
            {
                const scalar Vb =
                    lf_.Vfrac*constant::mathematical::pi/6*pow3(2*Rmax);
                r = max(r, (1 + 0.5*lf_.theta)*Foam::cbrt(Vb));
            }
            return r;
        }

        //- Pendular bridge between two equal spheres (radius Rb, gap h,
        //  volume Vb, contact angle th) in the toroidal approximation
        //  (meridian = circular arc; Lian et al. 1993, Willett et al. 2000):
        //  the half-filling angle phi follows from the fixed volume
        //  (bisection on the closed-form arc volume), the force from the
        //  gorge method F/sigma = pi y0 (1 + y0/r1). Within ~3% of the exact
        //  Young-Laplace force at contact and ~7% up to 0.8 of the rupture
        //  gap (cases/particleM2/bridge_yl.py), where the closed form of
        //  Rabinovich et al. (2005) without its filling-angle term
        //  overestimates the contact force by 10-85% (bridge volume
        //  0.1-5%, theta 10-50 deg). Returns 0 when no bridge fits.
        static scalar toroidalBridge
        (
            const scalar h,
            const scalar Rb,
            const scalar Vb,
            const scalar th
        )
        {
            const scalar pi = constant::mathematical::pi;
            const scalar s = 0.5*max(h, scalar(0));
            scalar y0 = 0, r1 = 0;
            auto vol = [&](const scalar phi)
            {
                r1 = (Rb*(1 - Foam::cos(phi)) + s)/Foam::cos(phi + th);
                y0 = Rb*Foam::sin(phi) - r1*(1 - Foam::sin(phi + th));
                const scalar a = y0 + r1;
                const scalar xc = s + Rb*(1 - Foam::cos(phi));
                const scalar x = min(xc, r1);
                const scalar I =
                    a*a*x
                  - a*(x*Foam::sqrt(max(r1*r1 - x*x, scalar(0)))
                     + r1*r1*Foam::asin(min(x/r1, scalar(1))))
                  + r1*r1*x - x*x*x/3;
                const scalar c = Rb*(1 - Foam::cos(phi));
                return 2*(pi*I - pi*c*c*(3*Rb - c)/3);
            };
            scalar lo = 1e-6;
            scalar hi = min(0.5*pi - th - 1e-6, scalar(1.4));
            if (hi <= lo || vol(hi) < Vb) return 0;
            for (label it = 0; it < 60; ++it)
            {
                const scalar mid = 0.5*(lo + hi);
                (vol(mid) < Vb ? lo : hi) = mid;
            }
            vol(0.5*(lo + hi));
            if (y0 <= 0 || r1 <= 0) return 0;
            return pi*y0*(1 + y0/r1);
        }

        //- Short-range liquid-phase force on body 1 (and torques on 1, 2)
        //  for a pair at gap h >= 0 (0 in contact); see the class notes
        void liquidForce
        (
            const vector& n,        // unit normal from 1 to 2
            const scalar h0,
            const scalar R1,
            const scalar R2,        // GREAT for a wall
            const vector& U1,
            const vector& U2,
            const vector& w1,
            const vector& w2,
            const scalar mEff,
            const scalar a1,
            const scalar a2,
            vector& F1,
            vector& T1,
            vector& T2
        ) const
        {
            F1 = Zero; T1 = Zero; T2 = Zero;
            const scalar pi = constant::mathematical::pi;
            const scalar Rs = (R2 >= GREAT) ? R1 : R1*R2/(R1 + R2);
            const scalar h = max(h0, scalar(0));
            const bool liquid = (0.5*(a1 + a2) >= 0.5);
            scalar Fn = 0;      // along n (positive: attraction of 1 to 2)

            if (liquid && lf_.lub)
            {
                const scalar hCut = lf_.lubCut*Rs;
                if (h < hCut)
                {
                    const scalar hl = max(h, lf_.lubMin*Rs);
                    const vector vRel
                    (
                        (U1 + (w1 ^ (R1*n)))
                      - (U2 + (w2 ^ (-min(R2, GREAT)*n)))
                    );
                    const scalar vn = (vRel & n);   // > 0: approaching
                    const vector vt(vRel - vn*n);
                    // Inside the cloud evolution the time step is already
                    // the collision sub-step
                    const scalar dtS =
                        this->owner().db().time().deltaTValue();
                    const scalar cn =
                        6*pi*lf_.muL*sqr(Rs)*(1.0/hl - 1.0/hCut);
                    const scalar ct =
                        6*pi*lf_.muL*(2*Rs)*4.0/15.0
                       *Foam::log(hCut/hl);
                    const scalar cnI = cn/(1 + cn*dtS/mEff);
                    const scalar ctI = ct/(1 + ct*dtS/mEff);
                    Fn -= cnI*vn;
                    const vector Ft(-ctI*vt);
                    F1 += Ft;
                    // Wall: lever arm R1 only
                    T1 += ((R1*n) ^ Ft);
                    if (R2 < GREAT) T2 += ((-R2*n) ^ (-Ft));
                }
            }
            if (lf_.vdw)
            {
                const scalar A = liquid ? lf_.AL : lf_.AG;
                if (h < lf_.vdwCut*Rs)
                {
                    const scalar hv = max(h, lf_.vdwMin);
                    Fn += A*Rs/(6*sqr(hv));
                }
            }
            if (liquid && lf_.edl && lf_.debye > 0)
            {
                if (h < lf_.edlCut*lf_.debye)
                {
                    const scalar kap = 1.0/lf_.debye;
                    const scalar e = Foam::exp(-kap*h);
                    Fn -=
                        2*pi*constant::electromagnetic::epsilon0.value()
                       *lf_.epsR*kap*Rs*sqr(lf_.psi)*e/(1 + e);
                }
            }
            if
            (
                !liquid && lf_.bridge
             && min(a1, a2) > lf_.bridgeAlphaMin
            )
            {
                const scalar Rb = 2*Rs;
                const scalar Rmin = (R2 >= GREAT) ? R1 : min(R1, R2);
                const scalar Vb = lf_.Vfrac*4.0/3.0*pi*pow3(Rmin);
                const scalar hRup = (1 + 0.5*lf_.theta)*Foam::cbrt(Vb);
                if (h < hRup)
                {
                    scalar Fb = 0;
                    if (lf_.toroidal)
                    {
                        Fb = lf_.sigma*toroidalBridge(h, Rb, Vb, lf_.theta);
                    }
                    else
                    {
                        Fb = 2*pi*Rb*lf_.sigma*lf_.cosTh;
                        if (h > VSMALL)
                        {
                            const scalar d =
                                0.5*h
                               *(Foam::sqrt(1 + 2*Vb/(pi*Rb*sqr(h))) - 1);
                            Fb /= (1 + h/(2*max(d, VSMALL)));
                        }
                    }
                    Fn += Fb;
                }
            }
            F1 += Fn*n;
        }

        void readLiquidForces()
        {
            if (!this->coeffDict().found("liquidForces")) return;
            const dictionary& d = this->coeffDict().subDict("liquidForces");
            lf_.active = d.getOrDefault<bool>("active", true);
            lf_.alphaName = d.getOrDefault<word>("alphaField", "alpha.water");
            debugLF_ = d.getOrDefault<bool>("debug", false);
            lf_.lub = d.getOrDefault<bool>("lubrication", false);
            if (lf_.lub)
            {
                lf_.muL = d.get<scalar>("muLiquid");
                lf_.lubMin = d.getOrDefault<scalar>("lubricationMinGap", 0.01);
                lf_.lubCut = d.getOrDefault<scalar>("lubricationCutoff", 0.5);
                lf_.dampCo = d.getOrDefault<scalar>("dampingCourant", 0.1);
            }
            lf_.vdw = d.getOrDefault<bool>("vanDerWaals", false);
            if (lf_.vdw)
            {
                lf_.AL = d.get<scalar>("hamakerLiquid");
                lf_.AG = d.getOrDefault<scalar>("hamakerGas", lf_.AL);
                lf_.vdwMin = d.getOrDefault<scalar>("vdwMinGap", 4e-10);
                lf_.vdwCut = d.getOrDefault<scalar>("vdwCutoff", 1);
            }
            lf_.edl = d.getOrDefault<bool>("doubleLayer", false);
            if (lf_.edl)
            {
                lf_.debye = d.get<scalar>("debyeLength");
                lf_.psi = d.get<scalar>("surfacePotential");
                lf_.epsR = d.getOrDefault<scalar>("relativePermittivity", 78.5);
                lf_.edlCut = d.getOrDefault<scalar>("doubleLayerCutoff", 6);
            }
            lf_.bridge = d.getOrDefault<bool>("liquidBridge", false);
            if (lf_.bridge)
            {
                lf_.sigma = d.get<scalar>("sigma");
                lf_.theta =
                    degToRad(d.getOrDefault<scalar>("bridgeContactAngle", 0));
                lf_.cosTh = Foam::cos(lf_.theta);
                lf_.Vfrac = d.getOrDefault<scalar>("bridgeVolume", 0.01);
                lf_.bridgeAlphaMin =
                    d.getOrDefault<scalar>("bridgeAlphaMin", 1e-3);
                // rabinovich (default, v0.4.0) | toroidal
                const word bm =
                    d.getOrDefault<word>("bridgeModel", "rabinovich");
                if (bm != "rabinovich" && bm != "toroidal")
                {
                    FatalIOErrorInFunction(d)
                        << "bridgeModel " << bm
                        << ": rabinovich or toroidal" << exit(FatalIOError);
                }
                lf_.toroidal = (bm == "toroidal");
            }
            Info<< "sphereContact: liquidForces lubrication " << lf_.lub
                << " vanDerWaals " << lf_.vdw << " doubleLayer " << lf_.edl
                << " liquidBridge " << lf_.bridge << endl;
        }

        //- Stiffness of the double-layer repulsion at contact (sub-steps)
        scalar liquidStiffness(const scalar Rmax) const
        {
            if (!lf_.active || !lf_.edl || lf_.debye <= 0) return 0;
            const scalar kap = 1.0/lf_.debye;
            return
                2*constant::mathematical::pi
               *constant::electromagnetic::epsilon0.value()*lf_.epsR
               *sqr(kap)*0.5*Rmax*sqr(lf_.psi)*0.25;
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
        periodic_(owner.mesh()),
        nSub_(1),
        dampCo_
        (
            this->coeffDict().template getOrDefault<scalar>
            (
                "dragDampingCourant", 0.1
            )
        )
    {
        const scalar le = Foam::log(max(e_, scalar(1e-6)));
        etaFactor_ = -le/Foam::sqrt(sqr(constant::mathematical::pi) + sqr(le));
        symImages_ =
            this->coeffDict().template getOrDefault<bool>
            (
                "symmetryImages", false
            );
        readLiquidForces();
        buildReflections();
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
        periodic_(cm.owner().mesh()),
        lf_(cm.lf_),
        nSub_(cm.nSub_),
        dampCo_(cm.dampCo_)
    {
        symImages_ = cm.symImages_;
        buildReflections();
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

        // Proximity check (travel within the step + 10% radius margin,
        // plus the range of the liquid forces when they are on)
        scalar uMax = 0;
        scalar dMaxAll = 0;
        std::vector<const typename CloudType::parcelType*> ps;
        for (const auto& p : this->owner())
        {
            ps.push_back(&p);
            uMax = max(uMax, mag(p.U()));
            dMaxAll = max(dMaxAll, p.d());
        }
        reduce(dMaxAll, maxOp<scalar>());
        dMaxStep_ = dMaxAll;
        const scalar lr = liquidRange(0.5*dMaxAll);
        for (const auto* p1 : ps)
        {
            if (possible) break;
            if (!p1->active()) continue;
            const scalar R1 = 0.5*p1->d();
            const scalar reach1 = mag(p1->U())*dt + 0.1*R1 + lr;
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
                ps, 2*uMax*dt + 0.1*dMax + lr,
                [&](const auto& p1, const auto& p2)
                {
                    if (!p1.active() && !p2.active()) return;
                    const scalar reach =
                        (mag(p1.U()) + mag(p2.U()))*dt + 0.1*0.5*p1.d() + lr;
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
            const scalar extra = 2*uMax*dt + 0.1*dMax + lr;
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

        // Drag in the sub-steps (contactDrag): largest drag rate beta/m
        scalar rDrag = 0;
        for (const auto& p : this->owner())
        {
            const auto it = contactDrag::table().cfind
            (
                labelPair(p.origProc(), p.origId())
            );
            if (it.good()) rDrag = max(rDrag, it.val().beta/p.mass());
        }
        reduce(rDrag, maxOp<scalar>());

        if (!possible)
        {
            nSub_ =
                (rDrag > 0)
              ? max(1, label(std::ceil(dt*rDrag/dampCo_))) : 1;
            return nSub_;
        }

        // Double-layer repulsion stiffens the contact (liquidForces)
        const scalar kEff = kn_ + liquidStiffness(0.5*dMaxAll);
        const scalar tc =
            constant::mathematical::pi*Foam::sqrt(0.5*mMin/kEff);
        scalar dtS = tc/nSteps_;

        // Velocity-dependent forces (lubrication, drag in the sub-steps)
        // are integrated with the velocity of the sub-step start; their
        // damping rate c dt/m must stay small (dampingCourant, default 0.1)
        // or the drag-limited speed comes out (1 + c dt/m) times too fast
        if (lf_.active && lf_.lub)
        {
            // Largest squeeze-film rate c/m*: 6 pi mu R/(lubMin m), the
            // same for a particle pair (R* = R/2, m* = m/2) and a wall
            const scalar R = 0.5*dMaxAll;
            const scalar cMax =
                6*constant::mathematical::pi*lf_.muL*R/lf_.lubMin;
            dtS = min(dtS, lf_.dampCo*mMin/max(cMax, VSMALL));
        }
        if (rDrag > 0)
        {
            dtS = min(dtS, dampCo_/rDrag);
        }
        nSub_ = max(1, label(std::ceil(dt/dtS)));
        return nSub_;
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

        // Liquid-phase forces: range beyond contact and the liquid fraction
        // at each parcel
        // Global largest diameter: from nSubCycles() of this step (the
        // diameters do not change within a step), else reduced here
        scalar dMaxL = dMaxStep_;
        if (dMaxL < 0)
        {
            dMaxL = 0;
            for (const auto* p : ps) dMaxL = max(dMaxL, p->d());
            reduce(dMaxL, maxOp<scalar>());
        }
        const scalar lr = liquidRange(0.5*dMaxL);
        std::unordered_map<const void*, scalar> aP;
        if (lf_.active)
        {
            for (const auto* p : ps) aP[p] = alphaAt(*p);
        }

        if (particleContacts_)
        forNearPairs
        (
            ps, lr,
            [&](auto& p1, auto& p2)
            {
                const scalar R1 = 0.5*p1.d();
                const scalar R2 = 0.5*p2.d();
                const vector dx(p2.position() - p1.position());
                const scalar dist = mag(dx);
                const scalar overlap = R1 + R2 - dist;
                if (overlap <= -lr || overlap <= 0 && !lf_.active)
                {
                    return;
                }
                if (dist < VSMALL)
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
                vector F1(Zero), T1(Zero), T2(Zero);
                if (overlap > 0)
                {
                    contact
                    (
                        n, overlap, R1, R2, p1.U(), p2.U(),
                        p1.omega(), p2.omega(), mEff, F1, T1, T2
                    );
                }
                if (lf_.active)
                {
                    vector FL, TL1, TL2;
                    liquidForce
                    (
                        n, -overlap, R1, R2, p1.U(), p2.U(),
                        p1.omega(), p2.omega(), mEff,
                        aP[&p1], aP[&p2], FL, TL1, TL2
                    );
                    if (debugLF_)
                    {
                        Pout<< "LFdbg h " << -overlap << " vn "
                            << ((p1.U() - p2.U()) & n) << " FLn " << (FL & n)
                            << " Fcn " << (F1 & n) << " nSub " << nSub_ << nl;
                    }
                    F1 += FL; T1 += TL1; T2 += TL2;
                }
                p1.f() += F1;
                p2.f() -= F1;
                p1.torque() += T1;
                p2.torque() += T2;
            }
        );

        // Real-referred pairs: force on the real parcel only
        if (particleContacts_)
        {
            const scalar dMax = dMaxL;
            const std::vector<Ghost> gs = gatherGhosts(dMax + lr);
            forGhostPairs
            (
                ps, gs, lr,
                [&](auto& p1, const Ghost& g)
                {
                    const scalar R1 = 0.5*p1.d();
                    const scalar R2 = 0.5*g.d;
                    const vector dx(g.x - p1.position());
                    const scalar dist = mag(dx);
                    const scalar overlap = R1 + R2 - dist;
                    if (overlap <= -lr || overlap <= 0 && !lf_.active)
                    {
                        return;
                    }
                    if (dist < VSMALL)
                    {
                        return;
                    }
                    if (!p1.active() && g.fixed) return;
                    const vector n(dx/dist);
                    const scalar m1 = p1.mass(), m2 = g.m;
                    const scalar mEff =
                        !p1.active() ? m2 : (g.fixed ? m1 : m1*m2/(m1 + m2));
                    vector F1(Zero), T1(Zero), T2(Zero);
                    if (overlap > 0)
                    {
                        contact
                        (
                            n, overlap, R1, R2, p1.U(), g.U,
                            p1.omega(), g.w, mEff, F1, T1, T2
                        );
                    }
                    if (lf_.active)
                    {
                        vector FL, TL1, TL2;
                        liquidForce
                        (
                            n, -overlap, R1, R2, p1.U(), g.U,
                            p1.omega(), g.w, mEff,
                            aP[&p1], g.a, FL, TL1, TL2
                        );
                        F1 += FL; T1 += TL1;
                    }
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
                // Liquid forces with walls: particle-wall range uses R* = R
                const scalar lrW = lf_.active ? liquidRange(2*R) : 0;
                const pointIndexHit hit =
                    nearestWall(p.position(), sqr(R + lrW));
                if (!hit.hit())
                {
                    continue;
                }
                const vector dx(hit.point() - p.position());
                const scalar dist = mag(dx);
                if (dist < VSMALL || dist >= R + lrW)
                {
                    continue;
                }
                const vector n(dx/dist);
                vector F1(Zero), T1(Zero), T2(Zero);
                if (dist < R)
                {
                    contact
                    (
                        n, R - dist, R, GREAT, p.U(), Zero,
                        p.omega(), Zero, p.mass(), F1, T1, T2
                    );
                    // Wall lever arm is R (contact point on the sphere
                    // surface)
                    T1 = ((R*n) ^ (F1 - (F1 & n)*n));
                }
                if (lf_.active)
                {
                    const scalar a = aP[&p];
                    vector FL, TL1, TL2;
                    liquidForce
                    (
                        n, dist - R, R, GREAT, p.U(), Zero,
                        p.omega(), Zero, p.mass(), a, a, FL, TL1, TL2
                    );
                    F1 += FL;
                    T1 += TL1;
                }
                p.f() += F1;
                p.torque() += T1;
            }
        }

        // Drag inside the sub-steps (contactDrag, see contactDrag.H)
        if (contactDrag::table().size())
        {
            // Sub-step (the cloud sets deltaT to it during the collisions)
            const scalar dtS = this->owner().db().time().deltaTValue();
            for (auto& p : cloud)
            {
                const auto it = contactDrag::table().cfind
                (
                    labelPair(p.origProc(), p.origId())
                );
                if (!it.good()) continue;
                const scalar b = it.val().beta;
                const scalar bI = b/(1 + b*dtS/p.mass());
                // Contact and liquid-phase forces accelerate m + m_a
                p.f() *= it.val().fm;
                p.f() -= bI*(p.U() - it.val().U);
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
