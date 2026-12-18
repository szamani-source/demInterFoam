/*---------------------------------------------------------------------------*\
    demInterFoam - particle temperature coupling (milestone M2)

    Two-way heat exchange between the particles and the fluid energy
    equation; see particleHeat.H for the model. All particle quantities are
    computed from reduced (processor-summed) data, so every processor holds
    the same particle temperatures and the result does not depend on the
    decomposition (kernel cells across processor and cyclic patches are
    handled by the kernel weights of updateFluidFraction).
\*---------------------------------------------------------------------------*/

#include "resolvedCoupling.H"
#include "particleHeat.H"
#include "fvmSup.H"
#include "fvcSmooth.H"
#include "interpolationCellPoint.H"
#include "mathematicalConstants.H"
#include "OFstream.H"

// * * * * * * * * * * * * * * * Local Functions * * * * * * * * * * * * * //

namespace
{
    // Cell-point interpolated value at each particle (owning processor),
    // summed over processors
    Foam::scalarList particleValues
    (
        const Foam::volScalarField& f,
        const Foam::List<Foam::resolvedCoupling::particleInfo>& parts,
        const Foam::labelList& cells
    )
    {
        using namespace Foam;
        interpolationCellPoint<scalar> fI(f);
        scalarList v(parts.size(), Zero);
        scalarList found(parts.size(), Zero);
        forAll(parts, k)
        {
            const label ci = (k < cells.size()) ? cells[k] : -1;
            if (ci >= 0)
            {
                v[k] = fI.interpolate(parts[k].x, ci);
                found[k] = 1;
            }
        }
        Pstream::listReduce(v, sumOp<scalar>());
        Pstream::listReduce(found, sumOp<scalar>());
        forAll(v, k)
        {
            if (found[k] > 1) v[k] /= found[k];
        }
        return v;
    }
}


// * * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * //

Foam::scalarList Foam::resolvedCoupling::kernelAverage
(
    const volScalarField& f
) const
{
    const label np = particles_.size();
    scalarList v(np, Zero);
    if (kernelMethod_ == "diffusion")
    {
        return particleValues(f, particles_, pCell_);
    }
    forAll(particles_, k)
    {
        if (k >= kCells_.size()) continue;
        forAll(kCells_[k], i)
        {
            v[k] += kWeights_[k][i]*f[kCells_[k][i]];
        }
    }
    Pstream::listReduce(v, sumOp<scalar>());
    return v;
}


void Foam::resolvedCoupling::addSolidHeat
(
    volScalarField& T,
    volScalarField& rhoCp,
    surfaceScalarField& rhoCpPhi,
    volScalarField& kappaMix,
    const surfaceScalarField& phi
)
{
    if (!heat_ || !heat_->resolvedSolid())
    {
        return;
    }
    heat_->beginStep();

    // rho_p cp_p in the cells of each resolved particle (nearest particle)
    const scalar pi = constant::mathematical::pi;
    volScalarField rhoCpS
    (
        IOobject("rhoCpSolid", mesh_.time().timeName(), mesh_),
        mesh_,
        dimensionedScalar(rhoCp.dimensions(), Zero)
    );
    bool any = false;
    forAll(rhoCpS, ci)
    {
        const label k = owner_[ci];
        if (k < 0 || lambda_[ci] <= 0) continue;
        const particleInfo& pk = particles_[k];
        const scalar rhoP = pk.mass/(pi/6*pow3(pk.d));
        rhoCpS[ci] = rhoP*heat_->cp();
        any = true;
    }
    if (!returnReduceOr(any))
    {
        return;
    }
    rhoCpS.correctBoundaryConditions();

    // Initial temperature of resolved particles not seen before (T0 >= 0)
    {
        scalarList Tinit(particles_.size(), -1);
        forAll(particles_, k)
        {
            const labelPair kk(particles_[k].procId, particles_[k].id);
            if (!heat_->table().found(kk))
            {
                Tinit[k] = heat_->Tp(kk, -1);
            }
        }
        bool changed = false;
        forAll(T, ci)
        {
            const label k = owner_[ci];
            if (k >= 0 && lambda_[ci] > 0 && Tinit[k] >= 0)
            {
                // Blend so that cut cells keep the fluid part
                T[ci] = lambda_[ci]*Tinit[k] + (1 - lambda_[ci])*T[ci];
                changed = true;
            }
        }
        if (returnReduceOr(changed))
        {
            T.correctBoundaryConditions();
            T.oldTime() == T;
        }
    }

    const volScalarField::Internal& lam = lambda_();
    rhoCp.primitiveFieldRef() =
        (1 - lam.field())*rhoCp.primitiveField()
      + lam.field()*rhoCpS.primitiveField();
    rhoCp.correctBoundaryConditions();

    const scalar kS = heat_->k();
    forAll(kappaMix, ci)
    {
        const scalar l = lambda_[ci];
        if (l > 0)
        {
            kappaMix[ci] = 1.0/((1 - l)/kappaMix[ci] + l/kS);
        }
    }
    kappaMix.correctBoundaryConditions();

    const surfaceScalarField lamf(fvc::interpolate(lambda_));
    rhoCpPhi =
        (1 - lamf)*rhoCpPhi + fvc::interpolate(lambda_*rhoCpS)*phi;
}


Foam::scalarList Foam::resolvedCoupling::heatFluidT
(
    const volScalarField& T,
    labelList& depCell
) const
{
    const label np = particles_.size();
    const word& st = heat_->stencil();
    const scalarField& V = mesh_.V();
    const scalar lCG = coarseGrainRatio_;

    // Owning processor (lowest that holds the particle's cell) and whether
    // the cell stencil applies (auto: real diameter below the cell size)
    labelList owner(np, labelMax);
    scalarList useCell(np, Zero);
    forAll(particles_, k)
    {
        const label ci = (k < pCell_.size()) ? pCell_[k] : -1;
        if (ci < 0) continue;
        owner[k] = Pstream::myProcNo();
        const scalar dReal = particles_[k].d/lCG;
        if (st == "cell" || (st == "auto" && dReal < Foam::cbrt(V[ci])))
        {
            useCell[k] = 1;
        }
    }
    Pstream::listReduce(owner, minOp<label>());
    Pstream::listReduce(useCell, maxOp<scalar>());

    scalarList Tf(kernelAverage(T));
    scalarList Tc(np, Zero);
    depCell.setSize(np);
    forAll(particles_, k)
    {
        depCell[k] = -2;
        if (useCell[k] > 0)
        {
            depCell[k] = -1;
            const label ci = (k < pCell_.size()) ? pCell_[k] : -1;
            if (ci >= 0 && owner[k] == Pstream::myProcNo())
            {
                depCell[k] = ci;
                Tc[k] = T[ci];
            }
        }
    }
    Pstream::listReduce(Tc, sumOp<scalar>());
    forAll(particles_, k)
    {
        if (depCell[k] != -2) Tf[k] = Tc[k];
    }
    return Tf;
}


Foam::tmp<Foam::fvScalarMatrix> Foam::resolvedCoupling::particleHeatSource
(
    volScalarField& T,
    const volScalarField& kappa,
    const volScalarField& cp,
    const volScalarField& mu
)
{
    tmp<fvScalarMatrix> tM
    (
        new fvScalarMatrix(T, dimPower/dimVolume*dimVolume)
    );
    if (!heat_)
    {
        return tM;
    }
    heat_->beginStep();

    const label np = particles_.size();
    heatHA_.setSize(np);
    heatC_.setSize(np);
    heatQx_.setSize(np);
    heatHA_ = 0;
    heatC_ = 0;
    heatQx_ = 0;
    if (!unresolved_ || np == 0)
    {
        return tM;
    }

    const scalar dt = mesh_.time().deltaTValue();
    const scalar pi = constant::mathematical::pi;

    labelList depCell;
    const scalarList Tf(heatFluidT(T, depCell));
    const scalarList kf(particleValues(kappa, particles_, pCell_));
    const scalarList cpf(particleValues(cp, particles_, pCell_));
    const scalarList rhof(particleValues(rho_, particles_, pCell_));
    const scalarList muf(particleValues(mu, particles_, pCell_));

    const scalarField& V = mesh_.V();
    scalarField K(mesh_.nCells(), Zero);
    scalarField Su(mesh_.nCells(), Zero);
    scalarField Kc(mesh_.nCells(), Zero);    // cell stencil (not smoothed)
    scalarField Suc(mesh_.nCells(), Zero);
    const scalar lCG = coarseGrainRatio_;

    forAll(particles_, k)
    {
        const scalar wP = 1 - (k < wResolved_.size() ? wResolved_[k] : 1.0);
        if (wP <= 0) continue;
        const particleInfo& pk = particles_[k];
        const scalar dReal = pk.d/lCG;
        const vector Ur
        (
            (k < UfP_.size() ? UfP_[k] : vector::zero) - pk.U
        );
        const scalar Re =
            rhof[k]*mag(Ur)*dReal/max(muf[k], VSMALL);
        const scalar Pr = cpf[k]*muf[k]/max(kf[k], VSMALL);
        scalar hA =
            wP*sqr(lCG)*heat_->Nu(Re, Pr)*kf[k]*pi*pk.d;
        const scalar C = wP*pk.mass*heat_->cp();
        const labelPair kk(pk.procId, pk.id);
        const scalar Tp0 = heat_->Tp0(kk, Tf[k]);
        scalar Qx = 0;
        if (heat_->historyOn())
        {
            // Unsteady conduction (heat Basset term), see particleHeat.H:
            // Q = hA dT' + c beta [2 (dT' - dTn)/sqrt(dt) + Hold]
            const scalar tNew = mesh_.time().value();
            const scalar alphaF =
                kf[k]/max(rhof[k]*cpf[k], VSMALL);
            const scalar Rr = 0.5*dReal;
            const scalar beta = Rr/Foam::sqrt(pi*max(alphaF, VSMALL));
            const scalar c = wP*sqr(lCG)*2*pi*kf[k]*pk.d;   // 4 pi k R l^3
            scalar dTn = 0;
            const scalar Hold =
                heat_->historyIntegral(kk, tNew, tNew - dt, Tf[k] - Tp0, dTn);
            const scalar bI = c*beta*2/Foam::sqrt(dt);
            hA += bI;
            Qx = c*beta*Hold - bI*dTn;
        }
        heatHA_[k] = hA;
        heatC_[k] = C;
        heatQx_[k] = Qx;
        const scalar f = C/(C + hA*dt);
        const scalar hAe = hA*f;
        if (depCell[k] >= 0)
        {
            const label ci = depCell[k];
            Kc[ci] += hAe/V[ci];
            Suc[ci] += (hAe*Tp0 - Qx*f)/V[ci];
        }
        else if (depCell[k] == -2 && k < kCells_.size())
        {
            forAll(kCells_[k], i)
            {
                const label ci = kCells_[k][i];
                const scalar w = kWeights_[k][i]/V[ci];
                K[ci] += hAe*w;
                Su[ci] += (hAe*Tp0 - Qx*f)*w;
            }
        }
    }
    if (kernelMethod_ == "diffusion")
    {
        smoothScalar(K);
        smoothScalar(Su);
    }
    K += Kc;
    Su += Suc;

    fvScalarMatrix& M = tM.ref();
    // Source  Su - K T  (per unit volume) on the right-hand side
    M.source() -= Su*V;
    M.diag() -= K*V;
    return tM;
}


void Foam::resolvedCoupling::correctParticleHeat(const volScalarField& T)
{
    if (!heat_)
    {
        return;
    }
    heat_->beginStep();
    const label np = particles_.size();
    const scalar dt = mesh_.time().deltaTValue();

    List<labelPair> keys(np);
    forAll(particles_, k)
    {
        keys[k] = labelPair(particles_[k].procId, particles_[k].id);
    }

    // Point particles: backward Euler with the new fluid temperature
    if (unresolved_ && heatHA_.size() == np)
    {
        labelList depCell;
        const scalarList Tf(heatFluidT(T, depCell));
        forAll(particles_, k)
        {
            const scalar hA = heatHA_[k];
            const scalar C = heatC_[k];
            if (C <= 0) continue;
            const scalar Tp0 = heat_->Tp0(keys[k], Tf[k]);
            const scalar Qx = (k < heatQx_.size()) ? heatQx_[k] : 0;
            const scalar Tpn = (C*Tp0 + dt*(hA*Tf[k] + Qx))/(C + hA*dt);
            heat_->set(keys[k], Tpn);
            if (heat_->historyOn())
            {
                heat_->recordHistory
                (
                    keys[k], mesh_.time().value(), Tf[k] - Tpn
                );
            }
        }
    }

    // Resolved particles: lambda rho cp weighted mean over their cells
    if (heat_->resolvedSolid())
    {
        scalarList num(np, Zero), den(np, Zero);
        const scalarField& V = mesh_.V();
        forAll(T, ci)
        {
            const label k = owner_[ci];
            if (k < 0 || k >= np || lambda_[ci] <= 0) continue;
            const scalar w = lambda_[ci]*V[ci];
            num[k] += w*T[ci];
            den[k] += w;
        }
        Pstream::listReduce(num, sumOp<scalar>());
        Pstream::listReduce(den, sumOp<scalar>());
        forAll(particles_, k)
        {
            const scalar wR = (k < wResolved_.size()) ? wResolved_[k] : 1.0;
            if (wR >= 1 && den[k] > VSMALL)
            {
                heat_->set(keys[k], num[k]/den[k]);
            }
        }
    }
    heat_->retain(keys);

    // Log: t procId id Tp (every step, master)
    if (Pstream::master())
    {
        if (!heatLog_)
        {
            const fileName dir
            (
                mesh_.time().globalPath()/"postProcessing"/"particleHeat"
            );
            mkDir(dir);
            const scalar t0 = mesh_.time().startTime().value();
            heatLog_.reset
            (
                new OFstream
                (
                    dir/word
                    (
                        t0 > 0
                      ? "Tp_" + Time::timeName(t0) + ".dat"
                      : "Tp.dat"
                    )
                )
            );
            heatLog_() << "# t procId id Tp" << nl;
        }
        forAll(keys, k)
        {
            const auto it = heat_->table().cfind(keys[k]);
            if (!it.good()) continue;
            heatLog_() << mesh_.time().value() << ' ' << keys[k].first()
                << ' ' << keys[k].second() << ' ' << it.val() << nl;
        }
        heatLog_().flush();
    }

    if (np)
    {
        scalar Tmin = GREAT, Tmax = -GREAT, Tsum = 0;
        label n = 0;
        for (const labelPair& kk : keys)
        {
            const auto it = heat_->table().cfind(kk);
            if (!it.good()) continue;
            Tmin = min(Tmin, it.val());
            Tmax = max(Tmax, it.val());
            Tsum += it.val();
            ++n;
        }
        if (n)
        {
            Info<< "particleHeat: Tp min " << Tmin << " mean " << Tsum/n
                << " max " << Tmax << " (" << n << " particles)" << endl;
        }
    }
}


Foam::scalar Foam::resolvedCoupling::particleHeatContent() const
{
    // Point-particle heat content sum C Tp (resolved particles are part of
    // the energy field)
    if (!heat_) return 0;
    scalar E = 0;
    forAll(particles_, k)
    {
        if (k >= heatC_.size() || heatC_[k] <= 0) continue;
        E += heatC_[k]
           *heat_->Tp(labelPair(particles_[k].procId, particles_[k].id), 0);
    }
    return E;
}


Foam::scalar Foam::resolvedCoupling::particleTemperature(const label k) const
{
    if (!heat_ || k < 0 || k >= particles_.size())
    {
        return -1;
    }
    return heat_->Tp(labelPair(particles_[k].procId, particles_[k].id), -1);
}


// ************************************************************************* //
