/*---------------------------------------------------------------------------*\
    evapInterFoam: surface tension, ported from demInterFoam (resolvedCoupling,
    branch claude/project-thread-sddoku, commit 935aa95) without the particle
    terms.

    curvature
        paraboloid  least-squares paraboloid through the PLIC facets of the
                    cell and its point neighbours (Jibben et al. 2019; after
                    TwoPhaseFlow's fitParaboloid). Cells with alpha outside
                    [aTol, 1-aTol] are left out of the fit.
        stock       the mixture's interfaceProperties (-div(nHat)).
    surfaceForce
        csf         F_f = sigma Kf snGrad(alpha)
        potential   discrete capillary energy form F_f = -alpha_f snGrad(mu),
                    mu = sigma K (nMuSmooth > 0 smooths it along the interface:
                    removes noise but feeds energy into shape oscillations,
                    so the default is 0; Lamb test) and
                    extended nMuLayers off it), alpha_f the wetted fraction
                    of the face cut by the PLIC planes (faceFraction
                    geometric). The gradient part -grad(alpha mu) is absorbed
                    by p_rgh: physical p = p_rgh + rho gh + alpha mu (alphaMu()).

    Boundaries (identical serial and parallel):
      - stencils through zoneDistribute (processor, cyclic, processorCyclic),
        periodic images shifted with periodicImages;
      - mirror planes from wall and symmetry patches of ALL processors
        (gathered once), searched by distance, so a mirror plane owned by a
        neighbouring processor is still found;
      - point-based mu extension synchronised over coupled points;
      - coupled face values from patchNeighbourField.
\*---------------------------------------------------------------------------*/

#ifndef evapCapillaryForce_H
#define evapCapillaryForce_H

#include "reconstructionSchemes.H"
#include "cutFacePLIC.H"
#include "SquareMatrix.H"
#include "zoneDistribute.H"
#include "syncTools.H"
#include "wallPolyPatch.H"
#include "symmetryPlanePolyPatch.H"
#include "symmetryPolyPatch.H"
#include "periodicImages.H"

namespace Foam
{

class evapCapillaryForce
{
    const fvMesh& mesh_;
    const volScalarField& alpha1_;
    scalar sigma_;
    word curvature_;
    word forceForm_;
    scalar aTol_;
    bool projected_;
    bool mirror_;
    label nMuSmooth_;
    label nMuLayers_;
    bool shiftFaceFraction_;

    periodicImages periodic_;
    scalarField cellRadius_;
    pointField mirrorC_;
    vectorField mirrorN_;

    mutable volScalarField Kc_;
    mutable volScalarField muCap_;
    mutable autoPtr<surfaceScalarField> Kf_;
    mutable autoPtr<surfaceScalarField> F_;
    mutable boolList hasK_;
    mutable label timeIndex_;
    mutable scalar alphaSum_;

public:

    evapCapillaryForce
    (
        const volScalarField& alpha1,
        const dictionary& dict,
        const scalar sigma
    )
    :
        mesh_(alpha1.mesh()),
        alpha1_(alpha1),
        sigma_(sigma),
        curvature_(dict.getOrDefault<word>("curvature", "paraboloid")),
        forceForm_(dict.getOrDefault<word>("surfaceForce", "potential")),
        aTol_(dict.getOrDefault<scalar>("paraboloidAlphaTol", 0.05)),
        projected_(dict.getOrDefault<bool>("projectedFitPoints", true)),
        mirror_(dict.getOrDefault<bool>("mirrorWallsAndSymmetry", true)),
        nMuSmooth_(dict.getOrDefault<label>("nMuSmooth", 0)),
        nMuLayers_(dict.getOrDefault<label>("nMuLayers", 3)),
        shiftFaceFraction_(dict.getOrDefault<bool>("shiftFaceFraction", false)),
        periodic_(mesh_),
        cellRadius_(mesh_.nCells(), Zero),
        Kc_
        (
            IOobject
            (
                "Kc", mesh_.time().timeName(), mesh_, IOobject::NO_READ,
                dict.getOrDefault<bool>("writeCurvature", false)
              ? IOobject::AUTO_WRITE : IOobject::NO_WRITE
            ),
            mesh_,
            dimensionedScalar(dimless/dimLength, Zero),
            fvPatchFieldBase::zeroGradientType()
        ),
        muCap_
        (
            IOobject("muCap", mesh_.time().timeName(), mesh_),
            mesh_,
            dimensionedScalar(dimPressure, Zero),
            fvPatchFieldBase::zeroGradientType()
        ),
        hasK_(mesh_.nCells(), false),
        timeIndex_(-1),
        alphaSum_(-1)
    {
        if (curvature_ != "paraboloid") forceForm_ = "csf";

        const pointField& pts = mesh_.points();
        const labelListList& cP = mesh_.cellPoints();
        forAll(cellRadius_, celli)
        {
            scalar r = 0;
            for (const label pi : cP[celli])
            {
                r = max(r, mag(pts[pi] - mesh_.C()[celli]));
            }
            cellRadius_[celli] = r;
        }

        if (mirror_)
        {
            DynamicList<point> fcL;
            DynamicList<vector> fnL;
            for (const polyPatch& pp : mesh_.boundaryMesh())
            {
                if
                (
                    !isA<wallPolyPatch>(pp)
                 && !isA<symmetryPlanePolyPatch>(pp)
                 && !isA<symmetryPolyPatch>(pp)
                )
                {
                    continue;
                }
                forAll(pp, i)
                {
                    fcL.append(pp.faceCentres()[i]);
                    fnL.append(pp.faceAreas()[i]/mag(pp.faceAreas()[i]));
                }
            }
            List<pointField> allC(Pstream::nProcs());
            List<vectorField> allN(Pstream::nProcs());
            allC[Pstream::myProcNo()] = fcL;
            allN[Pstream::myProcNo()] = fnL;
            Pstream::allGatherList(allC);
            Pstream::allGatherList(allN);
            DynamicList<point> gC;
            DynamicList<vector> gN;
            forAll(allC, proci)
            {
                gC.append(allC[proci]);
                gN.append(allN[proci]);
            }
            // Keep only distinct planes (normal + offset): the search per
            // cell is then over a handful of planes, not all faces
            DynamicList<point> pC;
            DynamicList<vector> pN;
            const scalar tol =
                1e-6*Foam::cbrt(gAverage(mesh_.V().field()));
            forAll(gC, i)
            {
                bool dup = false;
                forAll(pC, k)
                {
                    if
                    (
                        (gN[i] & pN[k]) > 0.999
                     && mag((gC[i] - pC[k]) & pN[k]) < tol
                    )
                    {
                        dup = true;
                        break;
                    }
                }
                if (!dup)
                {
                    pC.append(gC[i]);
                    pN.append(gN[i]);
                }
            }
            mirrorC_ = pC;
            mirrorN_ = pN;
            if (mirrorC_.size() > 50)
            {
                WarningInFunction
                    << mirrorC_.size() << " distinct wall/symmetry planes;"
                    << " curved walls are mirrored through each face plane"
                    << endl;
            }
        }

        Info<< "Surface tension: sigma " << sigma_ << ", curvature "
            << curvature_ << ", force " << forceForm_ << ", nMuSmooth "
            << nMuSmooth_ << ", nMuLayers " << nMuLayers_ << ", "
            << mirrorC_.size() << " mirror planes" << endl;
    }

    const word& curvature() const { return curvature_; }
    bool potential() const { return forceForm_ == "potential"; }

    // Recompute when alpha changed (new step or outer corrector)
    void update() const
    {
        const scalar aSum = gSum(alpha1_.primitiveField()*mesh_.V().field());
        if (Kf_ && timeIndex_ == mesh_.time().timeIndex() && aSum == alphaSum_)
        {
            return;
        }
        timeIndex_ = mesh_.time().timeIndex();
        alphaSum_ = aSum;
        fitCurvature();
        if (potential()) buildMu();
        const dimensionedScalar sig("sigma", dimMass/sqr(dimTime), sigma_);
        F_.reset
        (
            potential()
          ? (-faceFraction()*fvc::snGrad(muCap_)).ptr()
          : (sig*Kf_()*fvc::snGrad(alpha1_)).ptr()
        );
    }

    //- Force per unit face area (to be multiplied by magSf)
    tmp<surfaceScalarField> force() const
    {
        update();
        return tmp<surfaceScalarField>::New(F_());
    }

    //- alpha*mu: physical p = p_rgh + rho gh + alphaMu (zero for csf)
    tmp<volScalarField> alphaMu() const
    {
        if (!potential())
        {
            return volScalarField::New
            (
                "alphaMu", mesh_, dimensionedScalar(dimPressure, Zero)
            );
        }
        update();
        return alpha1_*muCap_;
    }

private:

    void fitCurvature() const
    {
        reconstructionSchemes& surf =
            const_cast<fvMesh&>(mesh_).lookupObjectRef<reconstructionSchemes>
            (
                "reconstructionScheme"
            );
        surf.reconstruct(true);

        const volScalarField& alpha1 = alpha1_;
        const boolList& isIface = surf.interfaceCell();
        const volVectorField& fc = surf.centre();
        const volVectorField& fn = surf.normal();
        const volVectorField gradAlpha(fvc::grad(alpha1));

        scalarField& K = Kc_.primitiveFieldRef();
        K = 0;
        hasK_ = false;

        zoneDistribute& exchange = zoneDistribute::New(mesh_);
        boolList zone(isIface);
        exchange.setUpCommforZone(zone, true);
        const Map<vector> mapCentre(exchange.getDatafromOtherProc(zone, fc));
        const Map<vector> mapNormal(exchange.getDatafromOtherProc(zone, fn));
        const Map<vector> mapCC(exchange.getDatafromOtherProc(zone, mesh_.C()));
        const Map<scalar> mapAlpha(exchange.getDatafromOtherProc(zone, alpha1));
        const labelListList& gStencil = exchange.getStencil();
        const globalIndex& gNum = exchange.globalNumbering();

        DynamicList<vector> shifts;
        shifts.append(Zero);
        shifts.append(periodic_.shifts());

        forAll(isIface, celli)
        {
            if
            (
                !isIface[celli] || mag(fn[celli]) < VSMALL
             || alpha1[celli] < aTol_ || alpha1[celli] > 1 - aTol_
            )
            {
                continue;
            }

            // Unit normal into the liquid: a drop has K = 2/R > 0
            vector n(fn[celli]/mag(fn[celli]));
            if ((n & gradAlpha[celli]) < 0) n = -n;
            const point c0
            (
                projected_
              ? point(mesh_.C()[celli] - ((mesh_.C()[celli] - fc[celli]) & n)*n)
              : point(fc[celli])
            );

            vector base(1, 0, 0);
            if (mag(n & base) > 0.8) base = vector(0, 1, 0);
            if (mag(n & base) > 0.8) base = vector(0, 0, 1);
            vector e1(base - (base & n)*n);
            e1 /= mag(e1);
            const vector e2(n ^ e1);

            DynamicList<point> pts;
            DynamicList<scalar> wts;
            const label gSelf = gNum.toGlobal(celli);
            for (const label gIdx : gStencil[celli])
            {
                if (gIdx == gSelf) continue;
                const vector nj(exchange.getValue(fn, mapNormal, gIdx));
                const scalar aj = exchange.getValue(alpha1, mapAlpha, gIdx);
                if (mag(nj) < VSMALL || aj < aTol_ || aj > 1 - aTol_) continue;
                const point Cj(exchange.getValue(mesh_.C(), mapCC, gIdx));
                vector best(Zero);
                scalar dBest = GREAT;
                for (const vector& s : shifts)
                {
                    const scalar dd = magSqr(Cj + s - mesh_.C()[celli]);
                    if (dd < dBest)
                    {
                        dBest = dd;
                        best = s;
                    }
                }
                if (projected_)
                {
                    const vector njh(nj/mag(nj));
                    const point fj(exchange.getValue(fc, mapCentre, gIdx));
                    pts.append(Cj + best - ((Cj - fj) & njh)*njh);
                }
                else
                {
                    pts.append(exchange.getValue(fc, mapCentre, gIdx) + best);
                }
                wts.append(Foam::pow(mag(nj), 0.25));
            }

            if (mirror_ && mirrorC_.size())
            {
                // Mirror planes within reach of the point neighbours
                const scalar rW = 2.02*cellRadius_[celli];
                DynamicList<label> planes;
                forAll(mirrorC_, k)
                {
                    if (mag((mesh_.C()[celli] - mirrorC_[k]) & mirrorN_[k]) < rW)
                    {
                        planes.append(k);
                    }
                }
                if (planes.size())
                {
                    const scalar w0 = Foam::pow(mag(fn[celli]), 0.25);
                    const label n0 = pts.size();
                    pts.append(c0);
                    wts.append(w0);
                    for (const label k : planes)
                    {
                        const vector& nf = mirrorN_[k];
                        const point& xf = mirrorC_[k];
                        const label nP = pts.size();
                        for (label pj = 0; pj < nP; ++pj)
                        {
                            pts.append(pts[pj] - 2*((pts[pj] - xf) & nf)*nf);
                            wts.append(wts[pj]);
                        }
                    }
                    // c0 is the origin of the fit, not a data point
                    wts[n0] = 0;
                }
            }

            SquareMatrix<scalar> A(5, Zero);
            scalarField b(5, Zero);
            label nPts = 0;
            forAll(pts, pj)
            {
                if (wts[pj] <= 0) continue;
                const vector d(pts[pj] - c0);
                const scalar x = (d & e1), y = (d & e2), z = (d & n);
                const scalar w = wts[pj];
                const scalar phi[5] = {x, y, x*x, y*y, x*y};
                for (label r = 0; r < 5; ++r)
                {
                    b[r] += w*phi[r]*z;
                    for (label s = 0; s < 5; ++s) A(r, s) += w*phi[r]*phi[s];
                }
                ++nPts;
            }
            if (nPts < 5) continue;

            bool ok = true;
            for (label k = 0; k < 5 && ok; ++k)
            {
                label piv = k;
                for (label r = k + 1; r < 5; ++r)
                {
                    if (mag(A(r, k)) > mag(A(piv, k))) piv = r;
                }
                if (mag(A(piv, k)) < SMALL*mag(A(0, 0)) + VSMALL)
                {
                    ok = false;
                    break;
                }
                if (piv != k)
                {
                    for (label s = 0; s < 5; ++s) Swap(A(k, s), A(piv, s));
                    Swap(b[k], b[piv]);
                }
                for (label r = k + 1; r < 5; ++r)
                {
                    const scalar f = A(r, k)/A(k, k);
                    for (label s = k; s < 5; ++s) A(r, s) -= f*A(k, s);
                    b[r] -= f*b[k];
                }
            }
            if (!ok) continue;
            scalarField a(5, Zero);
            for (label r = 4; r >= 0; --r)
            {
                scalar s = b[r];
                for (label q = r + 1; q < 5; ++q) s -= A(r, q)*a[q];
                a[r] = s/A(r, r);
            }
            K[celli] =
                (
                    2*a[2] + 2*a[3] + 2*a[2]*sqr(a[1]) + 2*a[3]*sqr(a[0])
                  - 2*a[4]*a[0]*a[1]
                )/Foam::pow(1 + sqr(a[0]) + sqr(a[1]), 1.5);
            hasK_[celli] = true;
        }
        Kc_.correctBoundaryConditions();

        // Face curvature (csf): mean of the interface cells either side
        Kf_.reset
        (
            new surfaceScalarField
            (
                IOobject("Kf", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless/dimLength, Zero)
            )
        );
        scalarField& Kf = Kf_->primitiveFieldRef();
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        forAll(Kf, facei)
        {
            const label o = own[facei], nb = nei[facei];
            if (hasK_[o] && hasK_[nb]) Kf[facei] = 0.5*(K[o] + K[nb]);
            else if (hasK_[o]) Kf[facei] = K[o];
            else if (hasK_[nb]) Kf[facei] = K[nb];
        }
        surfaceScalarField::Boundary& Kfb = Kf_->boundaryFieldRef();
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField KN(Kc_.boundaryField()[patchi].patchNeighbourField());
            const labelUList& fcl = pp.faceCells();
            forAll(fcl, i)
            {
                const scalar Ko = K[fcl[i]];
                const bool ho = hasK_[fcl[i]], hn = (KN[i] != 0);
                Kfb[patchi][i] =
                    (ho && hn) ? 0.5*(Ko + KN[i]) : (ho ? Ko : (hn ? KN[i] : 0));
            }
        }
    }

    void buildMu() const
    {
        const reconstructionSchemes& surf =
            mesh_.lookupObject<reconstructionSchemes>("reconstructionScheme");
        const boolList& isIface = surf.interfaceCell();
        const scalarField& K = Kc_.primitiveField();
        scalarField& mu = muCap_.primitiveFieldRef();
        boolList known(mesh_.nCells(), false);
        forAll(mu, celli)
        {
            if (isIface[celli] && hasK_[celli])
            {
                mu[celli] = sigma_*K[celli];
                known[celli] = true;
            }
            else
            {
                mu[celli] = 0;
            }
        }

        // Smoothing along the interface (area-weighted mean over interface
        // point neighbours, across coupled boundaries)
        if (nMuSmooth_ > 0)
        {
            const volVectorField& fnS = surf.normal();
            volScalarField flag
            (
                IOobject("muFlag", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::zeroGradientType()
            );
            volScalarField wS
            (
                IOobject("muW", mesh_.time().timeName(), mesh_),
                mesh_,
                dimensionedScalar(dimless, Zero),
                fvPatchFieldBase::zeroGradientType()
            );
            forAll(mu, celli)
            {
                flag[celli] = known[celli] ? 1 : 0;
                wS[celli] = mag(fnS[celli]);
            }
            boolList zoneS(known);
            zoneDistribute& exchange = zoneDistribute::New(mesh_);
            exchange.setUpCommforZone(zoneS, true);
            const labelListList& gSt = exchange.getStencil();
            const Map<scalar> mapF(exchange.getDatafromOtherProc(zoneS, flag));
            const Map<scalar> mapW(exchange.getDatafromOtherProc(zoneS, wS));
            for (label it = 0; it < nMuSmooth_; ++it)
            {
                const Map<scalar> mapMu
                (
                    exchange.getDatafromOtherProc(zoneS, muCap_)
                );
                scalarField muNew(mu);
                forAll(mu, celli)
                {
                    if (!zoneS[celli]) continue;
                    scalar sw = 0, sm = 0;
                    for (const label gIdx : gSt[celli])
                    {
                        if (exchange.getValue(flag, mapF, gIdx) > 0.5)
                        {
                            const scalar w = exchange.getValue(wS, mapW, gIdx);
                            sw += w;
                            sm += w*exchange.getValue(muCap_, mapMu, gIdx);
                        }
                    }
                    if (sw > VSMALL) muNew[celli] = sm/sw;
                }
                mu = muNew;
            }
        }

        // Extend mu off the interface, layer by layer (point sums
        // synchronised over coupled points)
        const labelListList& cellPoints = mesh_.cellPoints();
        const labelListList& pointCells = mesh_.pointCells();
        for (label layer = 0; layer < nMuLayers_; ++layer)
        {
            scalarField pS(mesh_.nPoints(), Zero), pN(mesh_.nPoints(), Zero);
            forAll(pointCells, pi)
            {
                for (const label cj : pointCells[pi])
                {
                    if (known[cj])
                    {
                        pS[pi] += mu[cj];
                        pN[pi] += 1;
                    }
                }
            }
            syncTools::syncPointList(mesh_, pS, plusEqOp<scalar>(), scalar(0));
            syncTools::syncPointList(mesh_, pN, plusEqOp<scalar>(), scalar(0));
            boolList newKnown(known);
            scalarField newMu(mu);
            forAll(mu, celli)
            {
                if (known[celli]) continue;
                scalar s = 0, nn = 0;
                for (const label pi : cellPoints[celli])
                {
                    s += pS[pi];
                    nn += pN[pi];
                }
                if (nn > 0.5)
                {
                    newMu[celli] = s/nn;
                    newKnown[celli] = true;
                }
            }
            mu = newMu;
            known = newKnown;
        }
        muCap_.correctBoundaryConditions();
    }

    // Wetted fraction of each face cut by the PLIC planes of the adjacent
    // interface cells (linear interpolate elsewhere)
    tmp<surfaceScalarField> faceFraction() const
    {
        tmp<surfaceScalarField> tAf(fvc::interpolate(alpha1_));
        scalarField& af = tAf.ref().primitiveFieldRef();
        const scalarField& magSf = mesh_.magSf().primitiveField();
        const reconstructionSchemes& surf =
            mesh_.lookupObject<reconstructionSchemes>("reconstructionScheme");
        const boolList& isI = surf.interfaceCell();
        const volVectorField& fn = surf.normal();
        const volVectorField& fc = surf.centre();
        cutFacePLIC cutFace(mesh_);
        // demInterFoam option shiftFaceFraction: plane at its mid-step
        // position (isoAdvector integrates the face flux over the step while
        // the plane moves with the local velocity)
        const vectorField* Uc =
            mesh_.foundObject<volVectorField>("U")
          ? &mesh_.lookupObject<volVectorField>("U").primitiveField()
          : nullptr;
        const scalar halfDt = 0.5*mesh_.time().deltaTValue();
        const labelUList& own = mesh_.owner();
        const labelUList& nei = mesh_.neighbour();
        forAll(af, facei)
        {
            scalar s = 0;
            label n = 0;
            for (const label ci : {own[facei], nei[facei]})
            {
                if (isI[ci] && mag(fn[ci]) > VSMALL)
                {
                    point pc(fc[ci]);
                    if (shiftFaceFraction_ && Uc) pc += halfDt*(*Uc)[ci];
                    cutFace.calcSubFace(facei, fn[ci]/mag(fn[ci]), pc);
                    s += mag(cutFace.subFaceArea())/magSf[facei];
                    ++n;
                }
            }
            if (n) af[facei] = min(max(s/n, 0.0), 1.0);
        }

        volVectorField relC("relC", fc - mesh_.C());
        relC.correctBoundaryConditions();
        volVectorField fnC("fnC", fn);
        fnC.correctBoundaryConditions();
        volScalarField isIf
        (
            IOobject("isIf", mesh_.time().timeName(), mesh_),
            mesh_,
            dimensionedScalar(dimless, Zero),
            fvPatchFieldBase::calculatedType()
        );
        forAll(isI, ci) isIf[ci] = isI[ci] ? 1 : 0;
        isIf.correctBoundaryConditions();
        surfaceScalarField::Boundary& afb = tAf.ref().boundaryFieldRef();
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const vectorField nN(fnC.boundaryField()[patchi].patchNeighbourField());
            const vectorField rN(relC.boundaryField()[patchi].patchNeighbourField());
            const scalarField iN(isIf.boundaryField()[patchi].patchNeighbourField());
            const vectorField dlt(pp.delta());
            const labelUList& fcl = pp.faceCells();
            const scalarField& mSb = pp.magSf();
            forAll(fcl, i)
            {
                const label facei = pp.start() + i;
                const label ci = fcl[i];
                scalar s = 0;
                label n = 0;
                if (isI[ci] && mag(fn[ci]) > VSMALL)
                {
                    point pc(fc[ci]);
                    if (shiftFaceFraction_ && Uc) pc += halfDt*(*Uc)[ci];
                    cutFace.calcSubFace(facei, fn[ci]/mag(fn[ci]), pc);
                    s += mag(cutFace.subFaceArea())/mSb[i];
                    ++n;
                }
                if (iN[i] > 0.5 && mag(nN[i]) > VSMALL)
                {
                    const point pc(mesh_.C()[ci] + dlt[i] + rN[i]);
                    cutFace.calcSubFace(facei, nN[i]/mag(nN[i]), pc);
                    s += mag(cutFace.subFaceArea())/mSb[i];
                    ++n;
                }
                if (n) afb[patchi][i] = min(max(s/n, 0.0), 1.0);
            }
        }
        return tAf;
    }
};

} // End namespace Foam

#endif
