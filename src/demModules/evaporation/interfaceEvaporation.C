#include "interfaceEvaporation.H"
#include "mathematicalConstants.H"
#include "fvm.H"
#include "fvc.H"

Foam::interfaceEvaporation::interfaceEvaporation
(
    const fvMesh& mesh,
    const dictionary& d
)
:
    mesh_(mesh),
    evapActive(d.getOrDefault<bool>("evaporation", true)),
    latentHeatActive(d.getOrDefault<bool>("latentHeat", true)),
    // interfaceDistance: alpha (volume-fraction estimate) | cellCentre
    interfaceDistance(d.getOrDefault<word>("interfaceDistance", "alpha")),
    thetaMin(d.getOrDefault<scalar>("thetaMin", 0.05)),
    smearWidth(d.getOrDefault<scalar>("smearWidth", 1.0)),
    smearCutoff(d.getOrDefault<scalar>("smearCutoff", 1e-6)),
    // HardtWondra (smeared liquid sink in continuity, default) | sharp
    liquidSink(d.getOrDefault<word>("liquidSink", "HardtWondra")),
    smearSource(d.getOrDefault<bool>("smearSource", true)),
    residualEvaporation(d.getOrDefault<bool>("residualEvaporation", false)),
    residualAlphaMin(d.getOrDefault<scalar>("residualAlphaMin", 1e-6)),
    // Thermodynamic (ambient) pressure for the saturation mole fraction and
    // the diffusivity (low-Mach: local p transients must not enter)
    pAmbient(d.getOrDefault<scalar>("pAmbient", 1.01325e5)),
    mDot
    (
        IOobject("mDot", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::AUTO_WRITE),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    psiG
    (
        IOobject("psiG", mesh.time().timeName(), mesh, IOobject::NO_READ, IOobject::NO_WRITE),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero),
        fvPatchFieldBase::zeroGradientType()
    ),
    psiL("psiL", psiG),
    divPC
    (
        IOobject("divPC", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless/dimTime, Zero)
    ),
    alphaSink("alphaSink", divPC),
    YsPsiG("YsPsiG", psiG()),
    TsPsiG("TsPsiG", psiG()*dimensionedScalar(dimTemperature, Zero)),
    QL
    (
        IOobject("QL", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimPower/dimVolume, Zero)
    ),
    YcG
    (
        IOobject("YcG", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimDensity/dimTime, Zero)
    ),
    YcYsG("YcYsG", YcG),
    interfaceFace
    (
        IOobject("interfaceFace", mesh.time().timeName(), mesh),
        mesh,
        dimensionedScalar(dimless, Zero)
    )
{
    evap.pSatModel = d.getOrDefault<word>("pSatModel", "IAPWS");
    evap.AntA = d.getOrDefault<scalar>("A", 0);
    evap.AntB = d.getOrDefault<scalar>("B", 0);
    evap.AntC = d.getOrDefault<scalar>("C", 0);
    evap.pSatConst = d.getOrDefault<scalar>("pSat", 0);
    evap.latentModel = d.getOrDefault<word>("latentHeatModel", "Watson");
    evap.L0 = d.getOrDefault<scalar>("L", 2.257e6);
    evap.Wv = d.getOrDefault<scalar>("Wv", 18.015);
    evap.Wg = d.getOrDefault<scalar>("Wg", 28.96);
    evap.D0 = d.getOrDefault<scalar>("D0", 2.6e-5);
    evap.TD0 = d.getOrDefault<scalar>("TD0", 298.15);
    evap.nD = d.getOrDefault<scalar>("nD", 1.75);
    evap.pD0 = d.getOrDefault<scalar>("pD0", 1.01325e5);
}


void Foam::interfaceEvaporation::correct
(
    const volScalarField& alpha1,
    const volScalarField& alpha2,
    const volScalarField& T,
    const volScalarField& Yv,
    const volScalarField& rho1,
    const volScalarField& rho2,
    const volScalarField& kappa1,
    const volScalarField& kappa2
)
{
    const fvMesh& mesh = mesh_;
    const Time& runTime = mesh.time();
    mDot.primitiveFieldRef() = 0;
    alphaSink = dimensionedScalar(alphaSink.dimensions(), Zero);
    QL = dimensionedScalar(QL.dimensions(), Zero);
    YcG = dimensionedScalar(YcG.dimensions(), Zero);
    YcYsG = dimensionedScalar(YcYsG.dimensions(), Zero);
    interfaceFace = dimensionedScalar(dimless, Zero);

    scalarField mDot0G(mesh.nCells(), Zero);
    scalarField YsMdG(mesh.nCells(), Zero);
    scalarField TsMdG(mesh.nCells(), Zero);

    const scalarField& V = mesh.V();

    // Interface treatment of one face, contributing only to local cells
    // (cellL / cellG are -1 when that side lies on another processor)
    auto faceTransfer = [&]
    (
        label cellL, label cellG, scalar magSf, scalar deltaCoeff,
        scalar aL, scalar aG, scalar TL, scalar TG, scalar YG,
        scalar rhoG, scalar kL, scalar kG, scalar pG, scalar& Ys,
        scalar fPore, scalar aw, scalar wfL, scalar wfG
    ) -> scalar
    {
        scalar theta = 1;
        if (interfaceDistance == "alpha")
        {
            theta = (0.5 - aG) + (1 - aL);
        }
        theta = min(max(theta, thetaMin), 1.0);

        // Interface temperature from conduction flux continuity
        scalar Ti = TL;
        if (1 - theta > SMALL)
        {
            const scalar wL = kL/(1 - theta), wG = kG/theta;
            Ti = (wL*TL + wG*TG)/(wL + wG);
        }

        Ys = evap.Ysat(Ti, pG, aw);
        const scalar Tf = 0.5*(Ti + TG);
        const scalar c =
            wfL*fPore*rhoG*evap.D(Tf, pG)*magSf*deltaCoeff/theta;      // kg/s
        const scalar md = c*(Ys - YG)/max(1 - Ys, 1e-6);                // kg/s

        if (cellG >= 0)
        {
            YcG[cellG] += c/V[cellG];
            YcYsG[cellG] += c*Ys/V[cellG];
            mDot0G[cellG] += md/V[cellG];
            YsMdG[cellG] += Ys*md/V[cellG];
            TsMdG[cellG] += Ti*md/V[cellG];
        }

        // Sharp liquid-fraction sink, split between the cells that hold
        // the interface
        const scalar wLc = min(aL, 1 - aL), wGc = wfG*min(aG, 1 - aG);
        scalar fL = 1;
        if (wLc + wGc > 1e-8) fL = wLc/(wLc + wGc);

        if (cellL >= 0)
        {
            mDot[cellL] += md/V[cellL];
            QL[cellL] += (latentHeatActive ? md*evap.L(Ti) : 0)/V[cellL];
            alphaSink[cellL] += fL*md/(rho1[cellL]*V[cellL]);
        }
        if (cellG >= 0)
        {
            alphaSink[cellG] += (1 - fL)*md/(rho1[cellG]*V[cellG]);
        }
        return md;
    };

    DynamicList<label> Lcells;
    DynamicList<scalar> LYs;
    scalarField YsCell(mesh.nCells(), -1);

    const labelUList& own = mesh.owner();
    const labelUList& nei = mesh.neighbour();
    const scalarField& dC = mesh.deltaCoeffs();
    const scalarField& magSf = mesh.magSf();

    forAll(nei, facei)
    {
        const label o = own[facei], n = nei[facei];
        const bool lo = alpha1[o] > 0.5, ln = alpha1[n] > 0.5;
        if (lo == ln) continue;
        const label L = lo ? o : n, G = lo ? n : o;
        scalar Ys;
        faceTransfer
        (
            L, G, magSf[facei], dC[facei],
            alpha1[L], alpha1[G], T[L], T[G], Yv[G],
            rho2[G], kappa1[L], kappa2[G], pAmbient, Ys,
            poreFactorPtr ? (*poreFactorPtr)[G] : 1.0,
            activityPtr ? (*activityPtr)[L] : 1.0,
            waterFactorPtr ? (*waterFactorPtr)[L] : 1.0,
            waterFactorPtr ? (*waterFactorPtr)[G] : 1.0
        );
        interfaceFace[facei] = 1;
        YsCell[L] = (YsCell[L] < 0) ? Ys : max(YsCell[L], Ys);
    }

    // Coupled (processor) faces
    forAll(mesh.boundary(), patchi)
    {
        const fvPatch& pp = mesh.boundary()[patchi];
        if (!pp.coupled()) continue;

        const labelUList& fc = pp.faceCells();
        const scalarField aN(alpha1.boundaryField()[patchi].patchNeighbourField());
        const scalarField TN(T.boundaryField()[patchi].patchNeighbourField());
        const scalarField YN(Yv.boundaryField()[patchi].patchNeighbourField());
        const scalarField rN(rho2.boundaryField()[patchi].patchNeighbourField());
        const scalarField k1N(kappa1.boundaryField()[patchi].patchNeighbourField());
        const scalarField k2N(kappa2.boundaryField()[patchi].patchNeighbourField());
        const scalarField& dCp = pp.deltaCoeffs();
        const scalarField& mSf = pp.magSf();
        const scalarField fN
        (
            poreFactorPtr
          ? poreFactorPtr->boundaryField()[patchi].patchNeighbourField()()
          : scalarField(fc.size(), 1.0)
        );
        const scalarField awN
        (
            activityPtr
          ? activityPtr->boundaryField()[patchi].patchNeighbourField()()
          : scalarField(fc.size(), 1.0)
        );
        const scalarField wfN
        (
            waterFactorPtr
          ? waterFactorPtr->boundaryField()[patchi].patchNeighbourField()()
          : scalarField(fc.size(), 1.0)
        );

        forAll(fc, i)
        {
            const label c = fc[i];
            const bool lc = alpha1[c] > 0.5, ln = aN[i] > 0.5;
            if (lc == ln) continue;
            scalar Ys;
            if (lc)
            {
                faceTransfer
                (
                    c, -1, mSf[i], dCp[i], alpha1[c], aN[i], T[c], TN[i],
                    YN[i], rN[i], kappa1[c], k2N[i], pAmbient, Ys, fN[i],
                    activityPtr ? (*activityPtr)[c] : 1.0,
                    waterFactorPtr ? (*waterFactorPtr)[c] : 1.0, wfN[i]
                );
                YsCell[c] = (YsCell[c] < 0) ? Ys : max(YsCell[c], Ys);
            }
            else
            {
                faceTransfer
                (
                    -1, c, mSf[i], dCp[i], aN[i], alpha1[c], TN[i], T[c],
                    Yv[c], rho2[c], k1N[i], kappa2[c], pAmbient, Ys,
                    poreFactorPtr ? (*poreFactorPtr)[c] : 1.0, awN[i],
                    wfN[i], waterFactorPtr ? (*waterFactorPtr)[c] : 1.0
                );
            }
            interfaceFace.boundaryFieldRef()[patchi][i] = 1;
        }
    }

    // Isolated liquid fragments (residualEvaporation): a sub-cell drop of
    // the cell's liquid volume, evaporating quasi-steadily into the gas of
    // the same cell, mdot = 4 pi r rhoG D ln(1 + B) (Sh = 2), at most the
    // fragment's mass per step; latent heat taken from the cell
    if (residualEvaporation && evapActive)
    {
        const scalarField& a = alpha1.primitiveField();
        boolList touchesLiquid(mesh.nCells(), false);
        forAll(nei, facei)
        {
            const label o = own[facei], n = nei[facei];
            if (a[n] > 0.5) touchesLiquid[o] = true;
            if (a[o] > 0.5) touchesLiquid[n] = true;
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            const scalarField aN
            (
                alpha1.boundaryField()[patchi].patchNeighbourField()
            );
            forAll(pp.faceCells(), i)
            {
                if (aN[i] > 0.5) touchesLiquid[pp.faceCells()[i]] = true;
            }
        }
        const scalar dt = runTime.deltaTValue();
        const scalar pi = constant::mathematical::pi;
        forAll(a, celli)
        {
            if
            (
                a[celli] <= residualAlphaMin || a[celli] > 0.5
             || touchesLiquid[celli]
            )
            {
                continue;
            }
            const scalar Vl = a[celli]*V[celli];
            const scalar r = Foam::cbrt(3*Vl/(4*pi));
            const scalar Ti = T[celli];
            const scalar Ys = evap.Ysat
            (
                Ti, pAmbient, activityPtr ? (*activityPtr)[celli] : 1.0
            );
            const scalar B = (Ys - Yv[celli])/max(1 - Ys, 1e-6);
            if (B <= 0) continue;
            scalar md =
                4*pi*r*rho2[celli]*evap.D(Ti, pAmbient)*Foam::log(1 + B);
            if (poreFactorPtr) md *= (*poreFactorPtr)[celli];
            if (waterFactorPtr) md *= (*waterFactorPtr)[celli];
            md = min(md, rho1[celli]*Vl/max(dt, VSMALL));
            mDot[celli] += md/V[celli];
            QL[celli] += (latentHeatActive ? md*evap.L(Ti) : 0)/V[celli];
            alphaSink[celli] += md/(rho1[celli]*V[celli]);
            mDot0G[celli] += md/V[celli];
            YsMdG[celli] += Ys*md/V[celli];
            TsMdG[celli] += Ti*md/V[celli];
        }
    }

    forAll(YsCell, celli)
    {
        if (alpha1[celli] > 0.5)
        {
            Lcells.append(celli);
            // Liquid cells away from the interface hold the saturation value
            // at their own temperature
            LYs.append
            (
                YsCell[celli] >= 0
              ? YsCell[celli]
              : evap.Ysat
                (
                    T[celli], pAmbient,
                    activityPtr ? (*activityPtr)[celli] : 1.0
                )
            );
        }
    }
    liquidCells.transfer(Lcells);
    liquidYs.transfer(LYs);

    if (liquidSink == "HardtWondra")
    {
        alphaSink = dimensionedScalar(alphaSink.dimensions(), Zero);
    }

    if (!evapActive)
    {
        mDot.primitiveFieldRef() = 0;
        alphaSink = dimensionedScalar(alphaSink.dimensions(), Zero);
        QL = dimensionedScalar(QL.dimensions(), Zero);
        mDot0G = 0; YsMdG = 0; TsMdG = 0;
    }

    // ---- Hardt-Wondra smearing and shifting of the volumetric source
    const scalar mTot = gSum(mDot.primitiveField()*V);
    dVliqDt = -gSum(mDot.primitiveField()*V/rho1.primitiveField());

    auto smearShift = [&]
    (
        const scalarField& src, const scalarField& mask, scalar target
    ) -> tmp<scalarField>
    {
        auto tres = tmp<scalarField>::New(src);
        scalarField& res = tres.ref();
        if (smearSource)
        {
            volScalarField s
            (
                IOobject("mDotSmooth", runTime.timeName(), mesh),
                mesh,
                dimensionedScalar(dimDensity/dimTime, Zero),
                fvPatchFieldBase::zeroGradientType()
            );
            s.primitiveFieldRef() = src;
            s.correctBoundaryConditions();
            const surfaceScalarField Ds(sqr(smearWidth/mesh.deltaCoeffs()));
            fvScalarMatrix sEqn
            (
                fvm::Sp(dimensionedScalar(dimless, 1), s)
              - fvm::laplacian(Ds, s)
            );
            // RHS is the unsmeared source
            sEqn.source() = src*V;
            sEqn.solve();
            res = s.primitiveField();
        }
        res *= mask;
        const scalar total = gSum(res*V);
        if (mag(total) > VSMALL)
        {
            res *= target/total;
        }
        else
        {
            // Nothing left after masking: fall back to the sharp source
            res = src;
        }
        return tres;
    };

    // Sources only in cells that are pure (to within smearCutoff) and whose
    // face neighbours are pure too, so no interface cell sees the dilatation
    // (otherwise the Stefan flow blows liquid fragments off the interface)
    scalarField maskG(pos(smearCutoff - alpha1.primitiveField()));
    scalarField maskL(pos(alpha1.primitiveField() - (1 - smearCutoff)));
    {
        const scalarField& a = alpha1.primitiveField();
        forAll(nei, facei)
        {
            const label o = own[facei], n = nei[facei];
            if (a[n] > smearCutoff) maskG[o] = 0;
            if (a[o] > smearCutoff) maskG[n] = 0;
            if (a[n] < 1 - smearCutoff) maskL[o] = 0;
            if (a[o] < 1 - smearCutoff) maskL[n] = 0;
        }
        forAll(mesh.boundary(), patchi)
        {
            const fvPatch& pp = mesh.boundary()[patchi];
            if (!pp.coupled()) continue;
            const labelUList& fc = pp.faceCells();
            const scalarField aN(alpha1.boundaryField()[patchi].patchNeighbourField());
            forAll(fc, i)
            {
                if (aN[i] > smearCutoff) maskG[fc[i]] = 0;
                if (aN[i] < 1 - smearCutoff) maskL[fc[i]] = 0;
            }
        }
    }

    if (waterFactorPtr) maskL *= waterFactorPtr->primitiveField();

    if (evapActive && mag(mTot) > VSMALL)
    {
        psiG.primitiveFieldRef() = smearShift(mDot0G, maskG, mTot);
        // Composition and temperature of the vapour that is added
        const scalar mG = gSum(mDot0G*V);
        const scalar Ysm = gSum(YsMdG*V)/(mag(mG) > VSMALL ? mG : 1);
        const scalar Tsm = gSum(TsMdG*V)/(mag(mG) > VSMALL ? mG : 1);
        YsPsiG.field() = Ysm*psiG.primitiveField();
        TsPsiG.field() = Tsm*psiG.primitiveField();

        if (liquidSink == "HardtWondra")
        {
            psiL.primitiveFieldRef() =
                smearShift(mDot.primitiveField(), maskL, mTot);
        }
        else
        {
            psiL.primitiveFieldRef() = 0;
        }
    }
    else
    {
        psiG.primitiveFieldRef() = 0;
        psiL.primitiveFieldRef() = 0;
        YsPsiG.field() = 0;
        TsPsiG.field() = 0;
    }
    if (ventMass > 0)
    {
        // Boiled vapour leaves the drop where the evaporated vapour does
        const scalar sTot = gSum(psiG.primitiveField()*V);
        if (evapActive && sTot > VSMALL)
        {
            const scalarField pv(ventMass/sTot*psiG.primitiveField());
            psiG.primitiveFieldRef() += pv;
            YsPsiG.field() += pv;
            TsPsiG.field() += ventT*pv;
        }
        else
        {
            WarningInFunction
                << "no gas-side evaporation source: boiled vapour "
                << ventMass << " kg/s not added to the gas" << endl;
        }
    }

    psiG.correctBoundaryConditions();
    psiL.correctBoundaryConditions();

    divPC.field() =
        psiG.primitiveField()/rho2.primitiveField()
      - psiL.primitiveField()/rho1.primitiveField();

    Info<< "Evaporation: mDot = " << mTot << " kg/s"
        << "  liquid volume = " << gSum(alpha1.primitiveField()*V)
        << "  liquid mass = "
        << gSum(alpha1.primitiveField()*rho1.primitiveField()*V)
        << "  vapour mass = "
        << gSum(alpha2.primitiveField()*rho2.primitiveField()
               *Yv.primitiveField()*V)
        << endl;
}
