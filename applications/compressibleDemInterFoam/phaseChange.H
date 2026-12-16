// Interface mass transfer: diffusion-limited evaporation of the liquid
// (phase 1) into the gas (phase 2), following the one-field vapour approach
// of DropletSMOKE++ (Saufi et al. 2019) with the volumetric source smeared
// and shifted off the interface as in Hardt & Wondra (2008).
//
// The liquid region is the set of cells with alpha1 > 0.5. Across every face
// between a liquid cell L and a gas cell G the vapour flux is
//     j = rho_g D (Ys(Ti) - Yv_G)/(theta |d|) |Sf|,   mdot = j/(1 - Ys)
// where theta |d| is the distance from the gas cell centre to the interface,
// estimated from the volume fractions of the two cells.
{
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
    const volScalarField kappa1(mixture.thermo1().kappa());
    const volScalarField kappa2(mixture.thermo2().kappa());

    // Interface treatment of one face, contributing only to local cells
    // (cellL / cellG are -1 when that side lies on another processor)
    auto faceTransfer = [&]
    (
        label cellL, label cellG, scalar magSf, scalar deltaCoeff,
        scalar aL, scalar aG, scalar TL, scalar TG, scalar YG,
        scalar rhoG, scalar kL, scalar kG, scalar pG, scalar& Ys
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

        Ys = evap.Ysat(Ti, pG);
        const scalar Tf = 0.5*(Ti + TG);
        const scalar c = rhoG*evap.D(Tf, pG)*magSf*deltaCoeff/theta;   // kg/s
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
        const scalar wLc = min(aL, 1 - aL), wGc = min(aG, 1 - aG);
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
            rho2[G], kappa1[L], kappa2[G], pAmbient, Ys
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
                    YN[i], rN[i], kappa1[c], k2N[i], pAmbient, Ys
                );
                YsCell[c] = (YsCell[c] < 0) ? Ys : max(YsCell[c], Ys);
            }
            else
            {
                faceTransfer
                (
                    -1, c, mSf[i], dCp[i], aN[i], alpha1[c], TN[i], T[c],
                    Yv[c], rho2[c], k1N[i], kappa2[c], pAmbient, Ys
                );
            }
            interfaceFace.boundaryFieldRef()[patchi][i] = 1;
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
              : evap.Ysat(T[celli], pAmbient)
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
