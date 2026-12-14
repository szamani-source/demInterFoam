/*---------------------------------------------------------------------------*\
    demInterFoam - unresolved (point-particle) part of the coupling

    Particles with d/h below dhUnresolved are point particles: their volume
    reduces the fluid fraction alphac through a Gaussian kernel, and they
    exchange momentum through drag-type source terms. Between dhUnresolved
    and dhResolved the resolved (immersed-boundary) and unresolved
    descriptions are blended with the weight wResolved (smoothstep in d/h).
\*---------------------------------------------------------------------------*/

#include "resolvedCoupling.H"
#include "indexedOctree.H"
#include "treeDataCell.H"
#include "mathematicalConstants.H"
#include "fvcDdt.H"
#include "fvcGrad.H"
#include "fvmSup.H"
#include "interpolationCellPoint.H"
#include "reconstructionSchemes.H"
#include "OFstream.H"
#include "unitConversion.H"

// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

namespace
{
    // Value of a cell field at a point (cell-point interpolation) on the
    // processor that holds the point; summed over processors
    template<class Type>
    Foam::List<Type> pointValues
    (
        const Foam::GeometricField<Type, Foam::fvPatchField, Foam::volMesh>& f,
        const Foam::List<Foam::resolvedCoupling::particleInfo>& parts,
        const Foam::fvMesh& mesh
    )
    {
        using namespace Foam;
        interpolationCellPoint<Type> fI(f);
        List<Type> v(parts.size(), Zero);
        labelList found(parts.size(), Zero);
        forAll(parts, k)
        {
            const label ci = mesh.findCell(parts[k].x);
            if (ci >= 0)
            {
                v[k] = fI.interpolate(parts[k].x, ci);
                found[k] = 1;
            }
        }
        Pstream::listReduce(v, sumOp<Type>());
        Pstream::listReduce(found, sumOp<label>());
        forAll(v, k)
        {
            if (found[k] > 1) v[k] /= found[k];
        }
        return v;
    }
}


bool Foam::resolvedCoupling::unresolvedActive() const
{
    if (!unresolved_)
    {
        return false;
    }
    for (const scalar w : wResolved_)
    {
        if (w < 1)
        {
            return true;
        }
    }
    return false;
}


void Foam::resolvedCoupling::computeRegimeWeights()
{
    wResolved_.setSize(particles_.size());
    wResolved_ = 1.0;
    hP_.setSize(particles_.size());
    hP_ = hMin_;
    if (!unresolved_)
    {
        return;
    }

    const scalarField& V = mesh_.V();

    // Local cell size at each particle: cube root of the containing cell's
    // volume (min over processors)
    scalarList hP(particles_.size(), GREAT);
    forAll(particles_, k)
    {
        const label celli = mesh_.findCell(particles_[k].x);
        if (celli >= 0)
        {
            hP[k] = Foam::cbrt(V[celli]);
        }
    }
    Pstream::listReduce(hP, minOp<scalar>());

    forAll(particles_, k)
    {
        const scalar h = (hP[k] < GREAT) ? hP[k] : hMin_;
        const scalar s =
            min
            (
                max
                (
                    (particles_[k].d/h - dhUnresolved_)
                   /max(dhResolved_ - dhUnresolved_, SMALL),
                    0.0
                ),
                1.0
            );
        // Default: sharp switch. A partially weighted immersed boundary on
        // 1-5 cells per diameter was unstable (blended settling tests);
        // in that range the point-particle model with the kernel widened to
        // the particle size (semi-resolved) is used instead.
        if (smoothBlend_)
        {
            wResolved_[k] = s*s*(3 - 2*s);
        }
        else
        {
            // Small tolerance: on a uniform mesh d/h sits exactly at the
            // threshold and cbrt(V) rounding must not flip the regime
            wResolved_[k] =
                (particles_[k].d/h >= dhResolved_*(1 - 1e-3)) ? 1.0 : 0.0;
        }
        hP_[k] = h;
    }
}


void Foam::resolvedCoupling::updateFluidFraction
(
    const volVectorField& U,
    const volScalarField& mu
)
{
    if (!unresolved_)
    {
        return;
    }

    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    const indexedOctree<treeDataCell>& tree = mesh_.cellTree();
    const label np = particles_.size();

    // Kernel cells and weights, normalised globally so that each particle
    // deposits exactly (1 - wResolved) of its volume
    kCells_.setSize(np);
    kWeights_.setSize(np);
    scalarList sumW(np, Zero);
    forAll(particles_, k)
    {
        kCells_[k].clear();
        kWeights_[k].clear();
        if (wResolved_[k] >= 1)
        {
            continue;
        }
        const point& xk = particles_[k].x;
        const scalar w =
            max(kernelCells_*hP_[k], kernelDiameters_*particles_[k].d);
        const scalar b = 0.5*w;
        const scalar rCut = 2*w;
        kCells_[k] =
            tree.findBox(treeBoundBox(xk - vector::one*rCut, xk + vector::one*rCut));
        kWeights_[k].setSize(kCells_[k].size());
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar r2 = magSqr(C[ci] - xk);
            kWeights_[k][i] =
                (r2 < sqr(rCut)) ? V[ci]*Foam::exp(-0.5*r2/sqr(b)) : 0;
            sumW[k] += kWeights_[k][i];
        }
    }
    Pstream::listReduce(sumW, sumOp<scalar>());
    forAll(particles_, k)
    {
        if (sumW[k] > VSMALL)
        {
            kWeights_[k] /= sumW[k];
        }
        else
        {
            kWeights_[k] = 0;
        }
    }

    // Particle volume fraction
    scalarField eps(mesh_.nCells(), Zero);
    scalar Vpart = 0;
    forAll(particles_, k)
    {
        const scalar d = particles_[k].d;
        const scalar Vp =
            (1 - wResolved_[k])*constant::mathematical::pi/6*d*d*d;
        Vpart += Vp;
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            eps[ci] += Vp*kWeights_[k][i]/V[ci];
        }
    }
    const scalar Vdep = gSum(eps*V);

    alphac_.primitiveFieldRef() = max(1 - eps, alphacMin_);
    alphac_.correctBoundaryConditions();

    // Particles injected (or removed) this step: their volume appears
    // instantly, which as d(alphac)/dt would push the displaced fluid out of
    // the domain in one step. Treat the displacement as already done.
    if (np != npPrev_)
    {
        alphac_.oldTime().primitiveFieldRef() = alphac_.primitiveField();
        alphac_.oldTime().correctBoundaryConditions();
        npPrev_ = np;
    }

    // Implicit drag: kernel-averaged fluid state at each particle, drag
    // coefficient beta_k (force per relative velocity), spread with the
    // same kernel as K = sum beta w / V and Udrag = sum beta w v / sum beta w
    List<vector> Uf(np, Zero);
    scalarList rhoF(np, Zero), muF(np, Zero), epsF(np, Zero);
    forAll(particles_, k)
    {
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar w = kWeights_[k][i];
            Uf[k] += w*U[ci];
            rhoF[k] += w*rho_[ci];
            muF[k] += w*mu[ci];
            epsF[k] += w*alphac_[ci];
        }
    }
    Pstream::listReduce(Uf, sumOp<vector>());
    Pstream::listReduce(epsF, sumOp<scalar>());
    // Density and viscosity at the particle itself, not kernel averages: a
    // kernel several cells wide would let a particle in air feel the water
    // below the free surface
    rhoF = pointValues(rho_, particles_, mesh_);
    muF = pointValues(mu, particles_, mesh_);

    beta_k_.setSize(np);
    UfP_ = Uf;
    scalarField& K = Kdrag_.primitiveFieldRef();
    vectorField& Ud = Udrag_.primitiveFieldRef();
    K = 0;
    vectorField KU(mesh_.nCells(), Zero);
    forAll(particles_, k)
    {
        beta_k_[k] = 0;
        if (wResolved_[k] >= 1)
        {
            continue;
        }
        beta_k_[k] =
            dragCoeff
            (
                particles_[k].d, mag(Uf[k] - particles_[k].U),
                rhoF[k], muF[k], max(epsF[k], alphacMin_)
            );
        const scalar bk = (1 - wResolved_[k])*beta_k_[k];
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar kc = bk*kWeights_[k][i]/V[ci];
            K[ci] += kc;
            KU[ci] += kc*particles_[k].U;
        }
    }
    forAll(K, ci)
    {
        Ud[ci] = (K[ci] > VSMALL) ? KU[ci]/K[ci] : vector::zero;
    }
    Kdrag_.correctBoundaryConditions();
    Udrag_.correctBoundaryConditions();

    Info<< "unresolvedCoupling: unresolved volume " << Vpart
        << " deposited " << Vdep << ", min(alphac) "
        << gMin(alphac_.primitiveField()) << endl;
}


Foam::scalar Foam::resolvedCoupling::dragCoeff
(
    const scalar d,
    const scalar Ur,
    const scalar rho,
    const scalar mu,
    const scalar eps
) const
{
    // Di Felice (1994): F = 0.5 Cd rho A eps^(2-chi) |Ur| Ur,
    //   Cd = (0.63 + 4.8/sqrt(Re))^2, Re = eps rho |Ur| d / mu,
    //   chi = 3.7 - 0.65 exp(-(1.5 - log10 Re)^2/2)
    // returns beta = F/Ur (kg/s)
    const scalar Re = max(eps*rho*Ur*d/max(mu, VSMALL), 1e-6);
    // Single-particle Cd: Dallavalle (Di Felice's original) or
    // Clift & Gauvin (1970), which follows the standard drag curve up to
    // Re ~ 2e5 (Dallavalle is ~30% high at Re ~ 2000)
    scalar Cd = sqr(0.63 + 4.8/Foam::sqrt(Re));
    if (dragCd_ == "CliftGauvin")
    {
        Cd =
            24/Re*(1 + 0.15*Foam::pow(Re, 0.687))
          + 0.42/(1 + 42500*Foam::pow(Re, -1.16));
    }
    const scalar chi = 3.7 - 0.65*Foam::exp(-0.5*sqr(1.5 - Foam::log10(Re)));
    const scalar A = constant::mathematical::pi/4*d*d;
    // beta = 0.5 Cd rho A eps^(2-chi) |Ur|; as Ur -> 0 use the Stokes limit
    // through Cd ~ 23/Re: beta -> 0.5*23*mu*A/(eps d) eps^(2-chi)
    return 0.5*Cd*rho*A*Foam::pow(eps, 2 - chi)*max(Ur, 1e-12);
}


Foam::tmp<Foam::fvVectorMatrix> Foam::resolvedCoupling::unresolvedDragSource
(
    volVectorField& U
) const
{
    tmp<fvVectorMatrix> tS(new fvVectorMatrix(U, dimForce));
    if (!unresolved_)
    {
        return tS;
    }
    // Force on the fluid  -K (U - Udrag), implicit in U
    tS.ref() += fvm::Sp(Kdrag_, U);
    tS.ref() -= Kdrag_*Udrag_;
    // Reaction of the sub-cell capillary force (lagged one step)
    tS.ref() += fCapF_;
    return tS;
}


void Foam::resolvedCoupling::addUnresolvedForces
(
    const volVectorField& U,
    const volScalarField& p
)
{
    if (!unresolved_ || particles_.empty())
    {
        return;
    }
    const label np = particles_.size();
    const scalar dt = mesh_.time().deltaTValue();
    const volVectorField gradP(fvc::grad(p));
    // Dynamic part of the pressure gradient, cell by cell: p_rgh jumps by
    // (rho_l - rho_g) g.x across the interface, so its gradient cannot be
    // used next to it; grad p - rho g is smooth in hydrostatics
    const volVectorField gradPdyn("gradPdyn", gradP - rho_*g_);
    const vector gv(g_.value());
    const scalar pi = constant::mathematical::pi;

    // Liquid and gas densities (bulk values of the mixture)
    scalar rhoL = gMax(rho_.primitiveField());
    scalar rhoG = gMin(rho_.primitiveField());

    // Interface plane nearest each particle: signed distance s of the
    // centre from the PLIC plane (positive towards the gas) and the gas
    // normal. Searched over the particle's kernel cells, then the closest
    // candidate over all processors is kept.
    List<vector> nG(np, Zero);
    scalarList sCut(np, GREAT);
    scalarList dBest(np, GREAT);
    if
    (
        unresolvedCapillary_ && alphaPtr_
     && mesh_.foundObject<reconstructionSchemes>("reconstructionScheme")
    )
    {
        reconstructionSchemes& surf =
            const_cast<fvMesh&>(mesh_).lookupObjectRef<reconstructionSchemes>
            (
                "reconstructionScheme"
            );
        surf.reconstruct(false);
        const volVectorField& fc = surf.centre();
        const volVectorField& fn = surf.normal();
        const volScalarField& alpha = *alphaPtr_;
        const volVectorField gA(fvc::grad(alpha));
        forAll(particles_, k)
        {
            if (wResolved_[k] >= 1) continue;
            const point& x = particles_[k].x;
            forAll(kCells_[k], i)
            {
                const label ci = kCells_[k][i];
                // Interface lying on a face between a full and an empty
                // cell: no PLIC facet, the face itself is the plane
                if (alpha[ci] >= 0.5)
                {
                    for (const label fi : mesh_.cells()[ci])
                    {
                        if (!mesh_.isInternalFace(fi)) continue;
                        const label nb =
                            (mesh_.faceOwner()[fi] == ci)
                          ? mesh_.faceNeighbour()[fi]
                          : mesh_.faceOwner()[fi];
                        if (alpha[ci] < 0.99 || alpha[nb] > 0.01) continue;
                        const point& xf = mesh_.faceCentres()[fi];
                        const scalar dd = magSqr(xf - x);
                        if (dd < dBest[k])
                        {
                            vector n(mesh_.C()[nb] - mesh_.C()[ci]);
                            n /= max(mag(n), VSMALL);
                            dBest[k] = dd;
                            nG[k] = n;
                            sCut[k] = ((x - xf) & n);
                        }
                    }
                }
                if
                (
                    alpha[ci] < 0.01 || alpha[ci] > 0.99
                 || mag(fn[ci]) < VSMALL
                )
                {
                    continue;
                }
                const scalar dd = magSqr(fc[ci] - x);
                if (dd < dBest[k])
                {
                    vector n(fn[ci]/mag(fn[ci]));
                    if ((n & gA[ci]) > 0) n = -n;   // towards the gas
                    dBest[k] = dd;
                    nG[k] = n;
                    sCut[k] = ((x - fc[ci]) & n);
                }
            }
        }
        // Keep the candidate of the processor with the closest facet
        scalarList dMin(dBest);
        Pstream::listReduce(dMin, minOp<scalar>());
        forAll(particles_, k)
        {
            if (dBest[k] > dMin[k] || dMin[k] >= GREAT)
            {
                nG[k] = Zero;
                sCut[k] = 0;
            }
        }
        // Ties are vanishingly rare; average if they happen
        labelList nOwn(np, 0);
        forAll(particles_, k) if (mag(nG[k]) > 0) nOwn[k] = 1;
        Pstream::listReduce(nOwn, sumOp<label>());
        Pstream::listReduce(nG, sumOp<vector>());
        Pstream::listReduce(sCut, sumOp<scalar>());
        forAll(particles_, k)
        {
            if (nOwn[k] > 0)
            {
                nG[k] /= max(mag(nG[k]), VSMALL);
                sCut[k] /= nOwn[k];
            }
            else
            {
                sCut[k] = GREAT;
            }
        }
    }
    Fcap_.setSize(np);
    Fcap_ = Zero;
    capPhi_.setSize(np);
    capPhi_ = -1;
    const volVectorField dUdt(fvc::ddt(U) + (U & fvc::grad(U)));

    List<vector> Uf(np, Zero), gP(np, Zero), DUf(np, Zero);
    scalarList rhoF(np, Zero);
    forAll(particles_, k)
    {
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar w = kWeights_[k][i];
            Uf[k] += w*U[ci];
            gP[k] += w*gradP[ci];
            DUf[k] += w*dUdt[ci];
            rhoF[k] += w*rho_[ci];
        }
    }
    Pstream::listReduce(Uf, sumOp<vector>());
    gP = pointValues(gradP, particles_, mesh_);
    const List<vector> gPdyn(pointValues(gradPdyn, particles_, mesh_));
    Pstream::listReduce(DUf, sumOp<vector>());
    rhoF = pointValues(rho_, particles_, mesh_);

    if (rhoPrev_.size() != np)
    {
        rhoPrev_.setSize(np);
        rhoPrev_ = -1;
    }
    if (Uprev_.size() != np)
    {
        Uprev_.setSize(np);
        forAll(particles_, k) Uprev_[k] = particles_[k].U;
    }

    const scalar Cm = 0.5;
    forAll(particles_, k)
    {
        if (wResolved_[k] >= 1)
        {
            continue;
        }
        const scalar d = particles_[k].d;
        const scalar Vp = constant::mathematical::pi/6*d*d*d;
        const vector& v = particles_[k].U;
        const scalar bk = (k < beta_k_.size()) ? beta_k_[k] : 0;
        const vector Fd(bk*(Uf[k] - v));
        // Pressure force = dynamic part + sharp hydrostatic part: the
        // smeared grad p near a 10-cell-wide interface would give buoyancy
        // to a particle still in the gas
        vector Fp(-Vp*gP[k]);
        // Density seen by the added mass: the smeared point value, or the
        // sharp value from the interface geometry when it is known
        scalar rhoAM = rhoF[k];
        if (unresolvedCapillary_ && sCut[k] < GREAT && mag(nG[k]) > 0)
        {
            const scalar rhoSide = (sCut[k] > 0) ? rhoG : rhoL;
            Fp = -Vp*gPdyn[k] - Vp*rhoSide*gv;
            rhoAM = rhoSide;
        }

        // Particle cut by the interface: geometric buoyancy of the
        // submerged cap plus the sub-cell capillary force
        const scalar R = 0.5*d;
        if (unresolvedCapillary_ && mag(sCut[k]) < R && mag(nG[k]) > 0)
        {
            // phi: angle from the liquid-side pole to the contact line
            const scalar phi = Foam::acos(min(max(sCut[k]/R, -1.0), 1.0));
            // Submerged cap height and volume
            const scalar hc = R*(1 - Foam::cos(phi));
            const scalar Vsub = pi*sqr(hc)*(3*R - hc)/3;
            const scalar rhoEff = (rhoL*Vsub + rhoG*(Vp - Vsub))/Vp;
            Fp = -Vp*gPdyn[k] - Vp*rhoEff*gv;
            rhoAM = rhoEff;
            // Meniscus slope at the contact line from the contact angle
            // (theta through the liquid); positive pushes towards the gas
            const scalar Fn =
                -2*pi*R*sigma_*Foam::sin(phi)*Foam::sin(phi + theta_);
            Fcap_[k] = Fn*nG[k];
            capPhi_[k] = phi;
        }
        const vector Fam
        (
            Cm*rhoAM*Vp*(DUf[k] - (v - Uprev_[k])/max(dt, VSMALL))
        );
        // Entry impulse: the added mass grows as the particle crosses the
        // free surface, d(m_a)/dt = Cm Vp d(rho)/dt along the path, and
        // takes momentum -(v - u) dm_a/dt from the particle (von Karman).
        // The total impulse is independent of how sharply rho changes.
        vector Fent(Zero);
        if (entryImpulse_ && k < rhoPrev_.size() && rhoPrev_[k] > 0)
        {
            const scalar dma =
                Cm*Vp*max(rhoAM - rhoPrev_[k], 0.0)/max(dt, VSMALL);
            Fent = -dma*(v - Uf[k]);
        }
        const vector Fu(Fd + Fp + Fam + Fent + Fcap_[k]);
        const scalar wR = wResolved_[k];
        if (k < force_.size())
        {
            force_[k] = wR*force_[k] + (1 - wR)*Fu;
            torque_[k] = wR*torque_[k];
        }
        Uprev_[k] = v;
        rhoPrev_[k] = rhoAM;
    }

    // Log of the sub-cell capillary state
    if (unresolvedCapillary_ && Pstream::master())
    {
        static autoPtr<OFstream> capOs;
        if (!capOs)
        {
            mkDir(mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling");
            capOs.reset
            (
                new OFstream
                (
                    mesh_.time().globalPath()/"postProcessing"/"resolvedCoupling"
                   /word("capillary_" + mesh_.time().timeName() + ".dat")
                )
            );
            capOs() << "# t id z sCut phiDeg Fcapx Fcapy Fcapz Fpz" << nl;
        }
        forAll(particles_, k)
        {
            if (capPhi_[k] < 0) continue;
            capOs() << mesh_.time().value() << ' ' << particles_[k].id << ' '
                << particles_[k].x.z() << ' ' << sCut[k] << ' '
                << radToDeg(capPhi_[k]) << ' ' << Fcap_[k].x() << ' '
                << Fcap_[k].y() << ' ' << Fcap_[k].z() << nl;
        }
    }

    // Reaction on the fluid: -Fcap spread with the kernel weights
    vectorField& fc = fCapF_.primitiveFieldRef();
    fc = Zero;
    const scalarField& V = mesh_.V();
    forAll(particles_, k)
    {
        if (magSqr(Fcap_[k]) <= 0) continue;
        const scalar wU = 1 - wResolved_[k];
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            fc[ci] += wU*Fcap_[k]*kWeights_[k][i]/V[ci];
        }
    }
    fCapF_.correctBoundaryConditions();
}


// ************************************************************************* //
