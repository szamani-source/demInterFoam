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
#include "fvmLaplacian.H"
#include "fvMatrices.H"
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
        const Foam::labelList& cells
    )
    {
        using namespace Foam;
        interpolationCellPoint<Type> fI(f);
        List<Type> v(parts.size(), Zero);
        labelList found(parts.size(), Zero);
        forAll(parts, k)
        {
            const label ci = cells[k];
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


Foam::scalar Foam::resolvedCoupling::coxVoinov(const scalar un) const
{
    const scalar Ca = muL_*mag(un)/sigma_;
    const scalar th3 = pow3(theta_) - sign(un)*9*Ca*cvLogRatio_;
    return min(Foam::cbrt(max(th3, 0.0)), constant::mathematical::pi);
}


void Foam::resolvedCoupling::updateDynamicAngles()
{
    thetaR_.setSize(particles_.size());
    thetaR_ = theta_;
    if (!dynamicCA_)
    {
        return;
    }
    liquidViscosity();
    // Resolved particles: the contact line is taken to slide over the
    // sphere at the particle speed along the gas normal, which is taken
    // against gravity (liquid below the gas)
    const scalar gm = mag(g_.value());
    if (gm < VSMALL)
    {
        return;
    }
    const vector nUp(-g_.value()/gm);
    forAll(particles_, k)
    {
        thetaR_[k] = coxVoinov(particles_[k].U & nUp);
    }
}


Foam::scalar Foam::resolvedCoupling::liquidViscosity()
{
    if (muL_ < 0)
    {
        const IOdictionary tp
        (
            IOobject
            (
                "transportProperties", mesh_.time().constant(), mesh_,
                IOobject::MUST_READ, IOobject::NO_WRITE, IOobject::NO_REGISTER
            )
        );
        const wordList phases(tp.get<wordList>("phases"));
        const dictionary& pd = tp.subDict(phases[0]);
        muL_ = pd.get<scalar>("nu")*pd.get<scalar>("rho");
        Info<< "resolvedCoupling: liquid viscosity " << muL_;
        if (dynamicCA_)
        {
            Info<< ", dynamic contact angle (Cox-Voinov), ln(L/lambda) = "
                << cvLogRatio_;
        }
        Info<< endl;
    }
    return muL_;
}


void Foam::resolvedCoupling::computeRegimeWeights()
{
    wResolved_.setSize(particles_.size());
    wResolved_ = 1.0;
    hP_.setSize(particles_.size());
    hP_ = hMin_;
    pCell_.setSize(particles_.size());
    pCell_ = -1;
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
        pCell_[k] = celli;
        if (celli >= 0)
        {
            hP[k] = Foam::cbrt(V[celli]);
        }
    }
    Pstream::listReduce(hP, minOp<scalar>());
    // Density at each particle (for the boundary-layer check)
    scalarList rhoP(particles_.size(), -GREAT);
    forAll(particles_, k)
    {
        if (pCell_[k] >= 0) rhoP[k] = rho_[pCell_[k]];
    }
    Pstream::listReduce(rhoP, maxOp<scalar>());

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

        // A resolved particle needs its boundary layer (thickness about
        // d/sqrt(Re)) covered by a few cells, otherwise the drag comes out
        // too high (wide-tank settling at Re ~2500, d/h 5: about 1.7x).
        // Warn once per particle when d/h < 0.6 sqrt(Re) (reconstructed
        // forcing: 1.34x drag at d/h 10, 1.00x at d/h 20 for Re 1000).
        if (wResolved_[k] > 0 && !reWarned_.found(particles_[k].id))
        {
            const scalar rhoL = gMax(rho_.primitiveField());
            // Only in the liquid: the gas side boundary layer barely
            // matters to the particle
            const bool inLiquid = rhoP[k] > 0.5*rhoL;
            const scalar Re = !inLiquid ? 0 :
                rhoL*mag(particles_[k].U)*particles_[k].d
               /max(liquidViscosity(), VSMALL);
            if (particles_[k].d/h < 0.6*Foam::sqrt(Re))
            {
                reWarned_.insert(particles_[k].id);
                Info<< "resolvedCoupling: WARNING particle "
                    << particles_[k].id << " is resolved with d/h = "
                    << particles_[k].d/h << " at Re = " << Re
                    << "; its boundary layer needs d/h >= "
                    << 0.6*Foam::sqrt(Re) << ". Drag will be too high;"
                    << " refine the mesh or treat it as unresolved"
                    << " (raise dhResolved)." << endl;
            }
        }
    }
}


void Foam::resolvedCoupling::updateFluidFraction
(
    const volVectorField& U,
    const volScalarField& mu
)
{
    if
    (
        forceMethod_ == "surface" || forceMethod_ == "stress"
     || forceMethod_ == "probe" || forceMethod_ == "auto"
    )
    {
        if (muIB_.valid())
        {
            muIB_.ref() = mu;
        }
        else
        {
            muIB_.reset(new volScalarField("muIB", mu));
        }
    }

    if (!unresolved_)
    {
        return;
    }

    const scalarField& V = mesh_.V();
    const vectorField& C = mesh_.C();
    const indexedOctree<treeDataCell>& tree = mesh_.cellTree();
    const label np = particles_.size();

    // Kernel cells and weights, normalised globally so that each particle
    // deposits exactly (1 - wResolved) of its volume. With the diffusion
    // kernel each particle deposits into its own cell and the deposited
    // fields are smoothed afterwards (cost independent of the particle
    // count, and parallel through ordinary processor boundaries)
    kCells_.setSize(np);
    kWeights_.setSize(np);
    scalarList sumW(np, Zero);
    const bool diffusionKernel = (kernelMethod_ == "diffusion");

    // Phase of each particle for kernelPhaseWeighting: liquid fraction of
    // the cell holding the particle (owning processor), shared with all
    const scalarField* alphaW =
        (kernelPhaseWeighting_ && !diffusionKernel)
      ? &mesh_.lookupObject<volScalarField>("alpha.water").primitiveField()
      : nullptr;
    scalarList alphaP(np, Zero);
    List<scalarField> wPhase;
    scalarList sumWphase;
    if (alphaW)
    {
        scalarList found(np, Zero);
        forAll(particles_, k)
        {
            if (pCell_[k] >= 0 && pCell_[k] < mesh_.nCells())
            {
                alphaP[k] = (*alphaW)[pCell_[k]];
                found[k] = 1;
            }
        }
        Pstream::listReduce(alphaP, sumOp<scalar>());
        Pstream::listReduce(found, sumOp<scalar>());
        forAll(alphaP, k)
        {
            alphaP[k] /= max(found[k], 1.0);
        }
        wPhase.setSize(np);
        sumWphase.setSize(np, Zero);
    }
    forAll(particles_, k)
    {
        if (diffusionKernel)
        {
            kCells_[k].clear();
            kWeights_[k].clear();
            if (wResolved_[k] < 1 && pCell_[k] >= 0)
            {
                kCells_[k] = labelList(1, pCell_[k]);
                kWeights_[k] = scalarField(1, 1.0);
                sumW[k] = 1;
            }
            continue;
        }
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
        const scalar skin = kernelSkin_*hP_[k];
        const bool reuse =
            skin > 0 && k < kCand_.size()
         && kCandId_[k] == particles_[k].id
         && kCandProc_[k] == particles_[k].procId
         && kCandR_[k] == rCut
         && magSqr(periodic_.minImage(xk - kCandX_[k])) < sqr(skin);
        if (reuse)
        {
            kCells_[k] = kCand_[k];
        }
        else
        {
        const scalar rS = rCut + skin;
        kCells_[k] =
            tree.findBox(treeBoundBox(xk - vector::one*rS, xk + vector::one*rS));
        if (periodic_.active())
        {
            // Kernel cells across cyclic patches: search around each
            // periodic image of the particle too
            labelHashSet cs(kCells_[k]);
            for (const vector& sh : periodic_.shifts())
            {
                const point xi(xk + sh);
                const treeBoundBox bi
                (
                    xi - vector::one*rS, xi + vector::one*rS
                );
                if (!bi.overlaps(tree.bb())) continue;
                cs.insert(tree.findBox(bi));
            }
            kCells_[k] = cs.sortedToc();
        }
        if (skin > 0)
        {
            if (kCand_.size() != np)
            {
                kCand_.setSize(np);
                kCandX_.setSize(np, point::max);
                kCandId_.setSize(np, -1);
                kCandProc_.setSize(np, -1);
                kCandR_.setSize(np, -1);
            }
            kCand_[k] = kCells_[k];
            kCandX_[k] = xk;
            kCandId_[k] = particles_[k].id;
            kCandProc_[k] = particles_[k].procId;
            kCandR_[k] = rCut;
        }
        }
        kWeights_[k].setSize(kCells_[k].size());
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar r2 = magSqr(periodic_.minImage(C[ci] - xk));
            kWeights_[k][i] =
                (r2 < sqr(rCut)) ? V[ci]*Foam::exp(-0.5*r2/sqr(b)) : 0;
            sumW[k] += kWeights_[k][i];
        }
        if (alphaW)
        {
            const bool liquid = (alphaP[k] >= 0.5);
            wPhase[k].setSize(kCells_[k].size());
            forAll(kCells_[k], i)
            {
                const scalar a = (*alphaW)[kCells_[k][i]];
                wPhase[k][i] = kWeights_[k][i]*(liquid ? a : 1 - a);
                sumWphase[k] += wPhase[k][i];
            }
        }
    }
    Pstream::listReduce(sumW, sumOp<scalar>());
    if (alphaW)
    {
        // Use the phase weights unless the particle's phase holds almost
        // none of the kernel (particle in a thin interface cell)
        Pstream::listReduce(sumWphase, sumOp<scalar>());
        forAll(particles_, k)
        {
            if (sumWphase[k] > 1e-3*sumW[k] && wPhase[k].size())
            {
                kWeights_[k] = wPhase[k];
            }
            if (sumWphase[k] > 1e-3*sumW[k])
            {
                sumW[k] = sumWphase[k];
            }
        }
    }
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
    if (diffusionKernel)
    {
        smoothScalar(eps);
    }
    const scalar Vdep = gSum(eps*V);

    alphac_.primitiveFieldRef() = max(1 - eps, alphacMin_);
    // Relaxation in time towards the deposited value
    if (alphacTau_ > 0 && np == npPrev_)
    {
        const scalar f =
            min(mesh_.time().deltaTValue()/alphacTau_, scalar(1));
        const scalarField& aOld = alphac_.oldTime().primitiveField();
        alphac_.primitiveFieldRef() =
            aOld + f*(alphac_.primitiveField() - aOld);
    }
    alphac_.correctBoundaryConditions();
    for (const word& pn : clearPatches_)
    {
        const label patchi = mesh_.boundaryMesh().findPatchID(pn);
        if (patchi >= 0)
        {
            alphac_.boundaryFieldRef()[patchi] == 1.0;
        }
    }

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
    if (diffusionKernel)
    {
        // Fluid velocity seen by the particle: the velocity field smoothed
        // over the same bandwidth, interpolated to the particle
        volVectorField Ubar("Ubar", U);
        smoothVector(Ubar.primitiveFieldRef());
        Ubar.correctBoundaryConditions();
        Uf = pointValues(Ubar, particles_, pCell_);
        epsF = pointValues(alphac_, particles_, pCell_);
    }
    // Density and viscosity at the particle itself, not kernel averages: a
    // kernel several cells wide would let a particle in air feel the water
    // below the free surface
    rhoF = pointValues(rho_, particles_, pCell_);
    muF = pointValues(mu, particles_, pCell_);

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
        // Coarse-grained parcels (coarseGrainRatio l): a parcel of
        // diameter D stands for l^3 real particles of diameter D/l, each
        // with its own drag (Sakai & Koshizuka 2009; Bierwisch et al. 2009)
        const scalar lCG = coarseGrainRatio_;
        beta_k_[k] =
            (lCG == 1 ? 1.0 : lCG*lCG*lCG)
           *dragCoeff
            (
                particles_[k].d/lCG, mag(Uf[k] - particles_[k].U),
                rhoF[k], muF[k], max(epsF[k], alphacMin_)
            );
        scalar bk = (1 - wResolved_[k])*beta_k_[k];
        vector vk(particles_[k].U);
        if (implicitDrag_ && bk > 0)
        {
            // Partial elimination of the drag (Spalding): the particle
            // velocity at the end of the step is v' = (m v + dt (Fo + b u))
            // /(m + b dt), so the drag on the fluid b (v' - u) becomes
            // b' (v* - u) with b' = b m/(m + b dt), v* = v + dt Fo/m.
            // Stable when the particle response time is far below dt
            // (the lagged b (v - u) exchange oscillates at high loading).
            const scalar dtS = mesh_.time().deltaTValue();
            const scalar me =
                particles_[k].mass
              + (k < addedMass_.size() ? addedMass_[k] : 0);
            const vector Fo
            (
                k < Fother_.size()
              ? Fother_[k] : vector(particles_[k].mass*g_.value())
            );
            vk = particles_[k].U + dtS*Fo/me;
            bk *= me/(me + bk*dtS);
        }
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            const scalar kc = bk*kWeights_[k][i]/V[ci];
            K[ci] += kc;
            KU[ci] += kc*vk;
        }
    }
    if (diffusionKernel)
    {
        smoothScalar(K);
        smoothVector(KU);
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
    if (stokesDragFloor_ && Re <= 1e-6)
    {
        // Below the Re floor the expression above tends to zero with Ur
        // (Cd is frozen at Re = 1e-6); use the Stokes value instead, which
        // matters for um particles (floor at Ur ~ 0.1 u_Stokes) and for
        // the implicit coupling coefficients of particles at rest
        return 3*constant::mathematical::pi*mu*d*Foam::pow(eps, 1 - chi);
    }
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
    volVectorField gradP(fvc::grad(p));
    if (physicalGradP_ && lastSTF_)
    {
        gradP -= fvc::reconstruct(lastSTF_()*mesh_.magSf());
    }
    // Dynamic part of the pressure gradient, cell by cell: p_rgh jumps by
    // (rho_l - rho_g) g.x across the interface, so its gradient cannot be
    // used next to it; grad p - rho g is smooth in hydrostatics
    const volVectorField gradPdyn("gradPdyn", gradP - rho_*g_);
    const vector gv(g_.value());
    const scalar pi = constant::mathematical::pi;

    // Liquid and gas densities (bulk values of the mixture)
    scalar rhoL = gMax(rho_.primitiveField());
    scalar rhoG = gMin(rho_.primitiveField());

    // Liquid viscosity for the dynamic contact angle: from the first phase
    // in transportProperties unless given
    if (dynamicCA_)
    {
        liquidViscosity();
    }
    thetaD_.setSize(np);
    thetaD_ = theta_;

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
        // Coupled boundary faces: neighbour alpha and the direction to the
        // neighbour cell centre
        const label nInt = mesh_.nInternalFaces();
        scalarField aNbrB(mesh_.nBoundaryFaces(), -1);
        vectorField dNbrB(mesh_.nBoundaryFaces(), Zero);
        forAll(mesh_.boundary(), patchi)
        {
            const fvPatch& pp = mesh_.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField an(alpha.boundaryField()[patchi].patchNeighbourField());
            const vectorField dl(pp.delta());
            forAll(an, i)
            {
                aNbrB[pp.start() - nInt + i] = an[i];
                dNbrB[pp.start() - nInt + i] = dl[i];
            }
        }
        const indexedOctree<treeDataCell>& cTree = mesh_.cellTree();
        forAll(particles_, k)
        {
            if (wResolved_[k] >= 1) continue;
            const point& x = particles_[k].x;
            labelList search(kCells_[k]);
            if (kernelMethod_ == "diffusion")
            {
                // Cells around the particle on every processor, and around
                // its periodic images
                const scalar rb = 1.5*hP_[k];
                labelHashSet nb
                (
                    cTree.findBox(treeBoundBox(x - vector::one*rb, x + vector::one*rb))
                );
                for (const vector& sh : periodic_.shifts())
                {
                    const treeBoundBox bi
                    (
                        x + sh - vector::one*rb, x + sh + vector::one*rb
                    );
                    if (bi.overlaps(cTree.bb())) nb.insert(cTree.findBox(bi));
                }
                search = nb.sortedToc();
            }
            forAll(search, i)
            {
                const label ci = search[i];
                // Interface lying on a face between a full and an empty
                // cell: no PLIC facet, the face itself is the plane
                if (alpha[ci] >= 0.5)
                {
                    for (const label fi : mesh_.cells()[ci])
                    {
                        scalar aN;
                        vector n;
                        if (mesh_.isInternalFace(fi))
                        {
                            const label nb =
                                (mesh_.faceOwner()[fi] == ci)
                              ? mesh_.faceNeighbour()[fi]
                              : mesh_.faceOwner()[fi];
                            aN = alpha[nb];
                            n = mesh_.C()[nb] - mesh_.C()[ci];
                        }
                        else
                        {
                            // processor / cyclic face (aNbrB < 0 otherwise)
                            aN = aNbrB[fi - nInt];
                            n = dNbrB[fi - nInt];
                            if (aN < 0) continue;
                        }
                        if (alpha[ci] < 0.99 || aN > 0.01) continue;
                        const point& xf = mesh_.faceCentres()[fi];
                        const vector dxf(periodic_.minImage(xf - x));
                        const scalar dd = magSqr(dxf);
                        if (dd < dBest[k])
                        {
                            n /= max(mag(n), VSMALL);
                            dBest[k] = dd;
                            nG[k] = n;
                            sCut[k] = -(dxf & n);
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
                const vector dfc(periodic_.minImage(fc[ci] - x));
                const scalar dd = magSqr(dfc);
                if (dd < dBest[k])
                {
                    vector n(fn[ci]/mag(fn[ci]));
                    if ((n & gA[ci]) > 0) n = -n;   // towards the gas
                    dBest[k] = dd;
                    nG[k] = n;
                    sCut[k] = -(dfc & n);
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
    // Pressure gradient at the particle: cell-point interpolation (point,
    // default) or the kernel average (kernel). Next to a wall the
    // interpolation reads the wall-point values of grad(p), which carry the
    // one-sided near-wall gradient; light particles touching a wall were
    // then pressed onto it and held by friction
    const List<vector> gPk(gP);
    List<vector> gPdynK(np, Zero);
    forAll(particles_, k)
    {
        forAll(kCells_[k], i)
        {
            gPdynK[k] += kWeights_[k][i]*gradPdyn[kCells_[k][i]];
        }
    }
    Pstream::listReduce(gPdynK, sumOp<vector>());

    // MP-PIC packing stress (Harris & Crighton 1994; Snider 2001; or the
    // Srivastava & Sundaresan 2003 frictional pressure, packModel):
    // tau = Ps theta^beta / max(thetaCp - theta, eps (1 - theta)), with
    // theta = 1 - alphac the kernel-smoothed solids fraction. The particle
    // feels -Vp grad(tau)/theta, which replaces individual contacts.
    List<vector> Fpack(np, Zero);
    if (packingStress_)
    {
        volScalarField tau
        (
            IOobject("packingStress", mesh_.time().timeName(), mesh_),
            mesh_, dimensionedScalar(dimPressure, Zero)
        );
        scalarField& tf = tau.primitiveFieldRef();
        const bool ss = (packModel_ == "srivastavaSundaresan");
        forAll(tf, ci)
        {
            const scalar th = min(max(1 - alphac_[ci], 0.0), 1.0);
            if (ss)
            {
                // Frictional pressure: zero below thetaMin (no enduring
                // contacts), diverges at thetaMax
                tf[ci] =
                    th > packThetaMin_
                  ? packFr_*Foam::pow(th - packThetaMin_, packN_)
                   /Foam::pow
                    (
                        max(packThetaMax_ - th, packEps_*(1 - th)), packP_
                    )
                  : 0;
            }
            else
            {
                tf[ci] =
                    packPs_*Foam::pow(th, packBeta_)
                   /max(packThetaCp_ - th, packEps_*(1 - th));
            }
        }
        tau.correctBoundaryConditions();
        const volVectorField gradTau(fvc::grad(tau));
        packTheta_.setSize(np);
        packTheta_ = 0;
        forAll(particles_, k)
        {
            if (wResolved_[k] >= 1) continue;
            vector gT(Zero);
            scalar th = 0;
            forAll(kCells_[k], i)
            {
                const label ci = kCells_[k][i];
                gT += kWeights_[k][i]*gradTau[ci];
                th += kWeights_[k][i]*(1 - alphac_[ci]);
            }
            const scalar d = particles_[k].d;
            Fpack[k] = -gT*(constant::mathematical::pi/6*d*d*d);
            packTheta_[k] = th;
        }
        Pstream::listReduce(Fpack, sumOp<vector>());
        Pstream::listReduce(packTheta_, sumOp<scalar>());
        forAll(Fpack, k)
        {
            Fpack[k] /= max(packTheta_[k], 1e-3);
        }
    }
    gP = pointValues(gradP, particles_, pCell_);
    List<vector> gPdyn(pointValues(gradPdyn, particles_, pCell_));
    if (pGradSample_ == "kernel" && kernelMethod_ != "diffusion")
    {
        gP = gPk;
        gPdyn = gPdynK;
    }
    if (implicitDrag_)
    {
        // The pressure force on the particles lags the pressure by one
        // step; at solids fraction theta the fluid passes a fraction
        // theta/(1 - theta) of it back as an opposite pressure gradient,
        // which gives an odd-even oscillation (unstable above ~0.5).
        // Relaxing the sampled gradient with the local fluid fraction
        // eps removes that feedback: g' = g_old + eps (g - g_old).
        scalarList epsK(np, Zero);
        forAll(particles_, k)
        {
            forAll(kCells_[k], i)
            {
                epsK[k] += kWeights_[k][i]*alphac_[kCells_[k][i]];
            }
        }
        Pstream::listReduce(epsK, sumOp<scalar>());
        if (gPprev_.size() == np && gPdynPrev_.size() == np)
        {
            forAll(particles_, k)
            {
                const scalar r = min(max(epsK[k], 0.0), 1.0);
                gP[k] = gPprev_[k] + r*(gP[k] - gPprev_[k]);
                gPdyn[k] = gPdynPrev_[k] + r*(gPdyn[k] - gPdynPrev_[k]);
            }
        }
        gPprev_ = gP;
        gPdynPrev_ = gPdyn;
    }
    Pstream::listReduce(DUf, sumOp<vector>());
    if (kernelMethod_ == "diffusion")
    {
        if (UfP_.size() == np) Uf = UfP_;
        DUf = pointValues(dUdt, particles_, pCell_);
    }
    rhoF = pointValues(rho_, particles_, pCell_);
    // Local surface tension at each particle (variable-sigma module)
    const scalarList sigP
    (
        (stModel_ && stModel_->variableNormal())
      ? scalarList(pointValues(stModel_->sigmaField(), particles_, pCell_))
      : scalarList(np, sigma_)
    );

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
    addedMass_.setSize(np);
    addedMass_ = 0;
    dragCoeff_.setSize(np);
    dragCoeff_ = 0;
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
        dragCoeff_[k] = (1 - wResolved_[k])*bk;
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
            // Contact angle: static, or Cox-Voinov from the contact-line
            // speed. The line slides over the sphere as the centre moves
            // along the gas normal relative to the liquid: un < 0 moves
            // the particle into the liquid, so the liquid advances.
            scalar th = theta_;
            if (dynamicCA_)
            {
                th = coxVoinov((v - Uf[k]) & nG[k]);
            }
            thetaD_[k] = th;
            const scalar Fn =
                -2*pi*R*sigP[k]*Foam::sin(phi)*Foam::sin(phi + th);
            Fcap_[k] = Fn*nG[k];
            capPhi_[k] = phi;
        }
        // Implicit form: only the fluid acceleration stays on the right;
        // the particle acceleration goes into the mass (moveParticles)
        const vector Fam
        (
            implicitAddedMass_
          ? vector(Cm*rhoAM*Vp*DUf[k])
          : vector(Cm*rhoAM*Vp*(DUf[k] - (v - Uprev_[k])/max(dt, VSMALL)))
        );
        if (implicitAddedMass_)
        {
            addedMass_[k] = (1 - wResolved_[k])*Cm*rhoAM*Vp;
        }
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
        const vector Fu(Fd + Fp + Fam + Fent + Fcap_[k] + Fpack[k]);
        if (implicitDrag_)
        {
            if (Fother_.size() != np) Fother_.setSize(np, Zero);
            Fother_[k] =
                (1 - wResolved_[k])*(Fp + Fam + Fent + Fcap_[k] + Fpack[k])
              + particles_[k].mass*g_.value();
        }
        if (debugIB_)
        {
            const vector gPc
            (
                pCell_[k] >= 0 && pCell_[k] < mesh_.nCells()
              ? gradP[pCell_[k]] : vector::zero
            );
            Pout<< "unresolvedForce " << particles_[k].id << " x " << particles_[k].x
                << " gPcell " << gPc << " Fu " << Fu
                << " Fd " << Fd << " Fp " << Fp << " Fam " << Fam
                << " Fent " << Fent << " Fcap " << Fcap_[k]
                << " Uf " << Uf[k] << " DUf " << DUf[k] << " gP " << gP[k]
                << " gPkernel " << gPk[k]
                << endl;
        }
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
            capOs() << "# t id z sCut phiDeg Fcapx Fcapy Fcapz thetaDeg" << nl;
        }
        forAll(particles_, k)
        {
            if (capPhi_[k] < 0) continue;
            capOs() << mesh_.time().value() << ' ' << particles_[k].id << ' '
                << particles_[k].x.z() << ' ' << sCut[k] << ' '
                << radToDeg(capPhi_[k]) << ' ' << Fcap_[k].x() << ' '
                << Fcap_[k].y() << ' ' << Fcap_[k].z() << ' '
                << radToDeg(thetaD_[k]) << nl;
        }
    }

    // Reaction on the fluid: -Fcap spread with the kernel weights
    vectorField& fc = fCapF_.primitiveFieldRef();
    fc = Zero;
    const scalarField& V = mesh_.V();
    // Mass weighting (capillaryReactionMassWeighted): the kernel weights
    // are multiplied by the cell density, so the reaction goes to the
    // liquid side of the meniscus. Volume weighting puts the same force
    // density on gas cells, which accelerates the gas ~1000x faster
    // (diverged for particles sitting on bubble surfaces)
    scalarList sumRhoW(particles_.size(), Zero);
    if (capMassWeighted_)
    {
        forAll(particles_, k)
        {
            forAll(kCells_[k], i)
            {
                sumRhoW[k] += kWeights_[k][i]*rho_[kCells_[k][i]];
            }
        }
        Pstream::listReduce(sumRhoW, sumOp<scalar>());
    }
    forAll(particles_, k)
    {
        if (magSqr(Fcap_[k]) <= 0) continue;
        const scalar wU = 1 - wResolved_[k];
        forAll(kCells_[k], i)
        {
            const label ci = kCells_[k][i];
            scalar w = kWeights_[k][i];
            if (capMassWeighted_ && sumRhoW[k] > VSMALL)
            {
                w *= rho_[ci]/sumRhoW[k];
            }
            fc[ci] += wU*Fcap_[k]*w/V[ci];
        }
    }
    if (kernelMethod_ == "diffusion")
    {
        smoothVector(fc);
    }
    fCapF_.correctBoundaryConditions();

    if (crust_)
    {
        updateCrust();
    }
}


void Foam::resolvedCoupling::updateCrust()
{
    // Global particle lists (identical on every processor: particles_ is
    // all-gathered and capPhi_ comes from the reduced interface search), so
    // every processor takes the same lock decisions without communication
    const label np = particles_.size();
    labelList procId(np), id(np);
    List<point> x(np);
    scalarList d(np), solids(np, Zero);
    boolList atSurface(np, false), locked(np, false);
    forAll(particles_, k)
    {
        procId[k] = particles_[k].procId;
        id[k] = particles_[k].id;
        x[k] = particles_[k].x;
        d[k] = particles_[k].d;
        locked[k] = particles_[k].locked;
        atSurface[k] = (k < capPhi_.size() && capPhi_[k] >= 0);
    }
    if (crust_->criterion() == "solidsFraction")
    {
        // Kernel solids fraction around each particle
        forAll(particles_, k)
        {
            if (k >= kCells_.size()) continue;
            forAll(kCells_[k], i)
            {
                solids[k] += kWeights_[k][i]*(1 - alphac_[kCells_[k][i]]);
            }
        }
        Pstream::listReduce(solids, sumOp<scalar>());
    }

    const boolList was(locked);
    const label nNew =
        crust_->update(procId, id, x, d, atSurface, solids, periodic_, locked);

    if (nNew > 0)
    {
        // Make the local parcels of the newly locked particles inactive
        for (auto& p : cloud_)
        {
            const auto iter = forceIndex_.cfind(key(p.origProc(), p.origId()));
            if (!iter.good()) continue;
            const label k = iter.val();
            if (locked[k] && !was[k])
            {
                p.active(false);
                p.U() = Zero;
                p.angularMomentum() = Zero;
            }
        }
        forAll(particles_, k)
        {
            particles_[k].locked = locked[k];
            if (locked[k]) particles_[k].U = Zero;
        }
        Info<< "Crust: " << nNew << " particles locked" << endl;
    }

    if (alphaPtr_)
    {
        crust_->write(x, d, locked, *alphaPtr_, alphac_);
    }
}


// Diffusion smoothing (Sun & Xiao 2015): implicit pseudo-time diffusion with
// unit diffusivity over T = b^2/2, so that a point deposit spreads into a
// Gaussian of standard deviation b. Zero-gradient boundaries conserve the
// integral. Works across processor and cyclic boundaries like any field.
Foam::scalar Foam::resolvedCoupling::smoothingBandwidth() const
{
    scalar dMax = 0;
    forAll(particles_, k)
    {
        if (wResolved_[k] < 1) dMax = max(dMax, particles_[k].d);
    }
    const scalar hMean = Foam::cbrt(gAverage(mesh_.V()));
    return 0.5*max(kernelCells_*hMean, kernelDiameters_*dMax);
}


void Foam::resolvedCoupling::smoothScalar(scalarField& f) const
{
    const scalar b = smoothingBandwidth();
    const scalar dT = 0.5*sqr(b)/max(nSmoothSteps_, label(1));
    volScalarField phi
    (
        IOobject("smoothS", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    );
    phi.primitiveFieldRef() = f;
    phi.correctBoundaryConditions();
    const dimensionedScalar rT("rT", dimless/dimArea, 1.0/dT);
    for (label i = 0; i < nSmoothSteps_; ++i)
    {
        const volScalarField phi0("phi0", phi);
        fvScalarMatrix eq(fvm::Sp(rT, phi) - fvm::laplacian(phi) == rT*phi0);
        eq.solve(smoothSolverDict_);
    }
    f = phi.primitiveField();
}


void Foam::resolvedCoupling::smoothVector(vectorField& f) const
{
    const scalar b = smoothingBandwidth();
    const scalar dT = 0.5*sqr(b)/max(nSmoothSteps_, label(1));
    volVectorField phi
    (
        IOobject("smoothV", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedVector(dimless, Zero),
        fvPatchFieldBase::zeroGradientType()
    );
    phi.primitiveFieldRef() = f;
    phi.correctBoundaryConditions();
    const dimensionedScalar rT("rT", dimless/dimArea, 1.0/dT);
    for (label i = 0; i < nSmoothSteps_; ++i)
    {
        const volVectorField phi0("phi0", phi);
        fvVectorMatrix eq(fvm::Sp(rT, phi) - fvm::laplacian(phi) == rT*phi0);
        eq.solve(smoothSolverDict_);
    }
    f = phi.primitiveField();
}


// ************************************************************************* //
