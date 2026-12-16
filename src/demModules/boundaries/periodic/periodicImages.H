/*---------------------------------------------------------------------------*\
    demInterFoam - periodic images for translational cyclic patches

Description
    Period vectors of the translationally cyclic patch pairs of a mesh,
    found from the global (all-processor) face centroids of each pair, so
    that they are the same in serial and in parallel (cyclic faces may sit
    on processorCyclic patches after decomposition). Provides
      - minImage(d): the shortest periodic image of a separation vector,
      - wrap(p):     a point moved back into the domain by whole periods,
      - shifts():    all non-zero combinations of the periods (-1, 0, 1).
    Without cyclic patches all three are the identity / empty, so particle
    geometry is unchanged in non-periodic cases.
    Rotational cyclics are not supported (warning).
\*---------------------------------------------------------------------------*/

#ifndef periodicImages_H
#define periodicImages_H

#include "polyMesh.H"
#include "cyclicPolyPatch.H"
#include "processorCyclicPolyPatch.H"
#include "boundBox.H"

namespace Foam
{

class periodicImages
{
    DynamicList<vector> periods_;
    DynamicList<vector> shifts_;
    boundBox bb_;

public:

    explicit periodicImages(const polyMesh& mesh)
    :
        bb_(mesh.points(), true)    // global bounding box
    {
        const polyBoundaryMesh& pbm = mesh.boundaryMesh();
        // Area-weighted centroid of each cyclic patch over all processors,
        // including its faces on processorCyclic patches. Only the
        // non-processor patches are reduced: they are the same on every
        // processor, while the number of processor patches differs (a list
        // of pbm.size() gave MPI_ERR_TRUNCATE on 4 slabs)
        const label nP = pbm.nNonProcessor();
        vectorField sumAx(nP, Zero);
        scalarField sumA(nP, Zero);
        boolList isCyc(nP, false);
        for (const polyPatch& pp : pbm)
        {
            label target = -1;
            if (isA<processorCyclicPolyPatch>(pp))
            {
                target = refCast<const processorCyclicPolyPatch>(pp).referPatchID();
            }
            else if (isA<cyclicPolyPatch>(pp))
            {
                target = pp.index();
            }
            if (target < 0 || target >= nP) continue;
            isCyc[target] = true;
            forAll(pp, i)
            {
                const scalar a = mag(pp.faceAreas()[i]);
                sumAx[target] += a*pp.faceCentres()[i];
                sumA[target] += a;
            }
        }
        Pstream::listReduce(sumAx, sumOp<vector>());
        Pstream::listReduce(sumA, sumOp<scalar>());
        Pstream::listReduce(isCyc, orOp<bool>());

        for (label patchi = 0; patchi < nP; ++patchi)
        {
            if (!isCyc[patchi] || !isA<cyclicPolyPatch>(pbm[patchi])) continue;
            const cyclicPolyPatch& cp = refCast<const cyclicPolyPatch>(pbm[patchi]);
            if (!cp.owner()) continue;
            const label nbr = cp.neighbPatchID();
            if (sumA[patchi] < VSMALL || sumA[nbr] < VSMALL) continue;
            if (cp.transform() == coupledPolyPatch::ROTATIONAL)
            {
                WarningInFunction
                    << "Rotational cyclic " << cp.name()
                    << ": particle periodic images not supported" << endl;
                continue;
            }
            const vector L(sumAx[nbr]/sumA[nbr] - sumAx[patchi]/sumA[patchi]);
            if (mag(L) > SMALL) periods_.append(L);
        }

        // All combinations a*L1 + b*L2 + c*L3, a, b, c in {-1, 0, 1}
        const label n = periods_.size();
        labelList c(n, -1);
        if (n)
        {
            while (true)
            {
                vector s(Zero);
                bool zero = true;
                for (label i = 0; i < n; ++i)
                {
                    s += c[i]*periods_[i];
                    if (c[i]) zero = false;
                }
                if (!zero) shifts_.append(s);
                label i = 0;
                while (i < n && c[i] == 1) { c[i] = -1; ++i; }
                if (i == n) break;
                ++c[i];
            }
            Info<< "periodicImages: periods " << periods_ << endl;
        }
    }

    bool active() const { return !shifts_.empty(); }

    const DynamicList<vector>& shifts() const { return shifts_; }

    //- Shortest periodic image of d (= x_cell - x_particle)
    vector minImage(const vector& d) const
    {
        vector best(d);
        scalar b2 = magSqr(d);
        for (const vector& s : shifts_)
        {
            const scalar m2 = magSqr(d - s);
            if (m2 < b2) { b2 = m2; best = d - s; }
        }
        return best;
    }

    //- Point moved back into the domain by whole periods (if needed)
    point wrap(const point& p) const
    {
        if (shifts_.empty() || bb_.contains(p)) return p;
        for (const vector& s : shifts_)
        {
            if (bb_.contains(p - s)) return p - s;
        }
        return p;
    }
};

} // End namespace Foam

#endif
