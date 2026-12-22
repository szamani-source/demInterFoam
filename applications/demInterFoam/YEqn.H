// Evaporation module: vapour mass fraction in the gas (as in
// compressibleDemInterFoam). Liquid cells hold the saturation value; across
// liquid/gas faces the diffusive flux is replaced by the implicit interface
// coupling YcG (Ys - Yv); evaporated mass enters through psiG.
if (evapActive)
{
    volScalarField& Yv = YvPtr();
    const volScalarField& T = TPtr();
    volScalarField& alphaRho2 = alphaRho2Ptr();
    interfaceEvaporation& pc = phaseChangePtr();
    alphaRho2 = alpha2*rho2;

    surfaceScalarField alphaRhoPhi2
    (
        "alphaRhoPhi2",
        (phi - advector.alphaPhi())*rho2
    );
    const bool epsFormY = coupling.unresolvedEnabled();
    if (epsFormY)
    {
        // Fluid-fraction form (gas volume = alphac alpha2 per cell volume)
        alphaRho2 *= coupling.alphac();
        alphaRhoPhi2 *= alphacf;
    }
    const volScalarField::Internal contErr2
    (
        (fvc::ddt(alphaRho2) + fvc::div(alphaRhoPhi2))()
    );
    volScalarField rhoD
    (
        "rhoD",
        rho2*dimensionedScalar(sqr(dimLength)/dimTime, pc.evap.D0)*pos0(T)
    );
    forAll(rhoD, celli)
    {
        rhoD[celli] = rho2.value()*pc.evap.D(T[celli], pc.pAmbient);
    }
    rhoD.correctBoundaryConditions();
    surfaceScalarField rhoDf
    (
        "rhoDf", fvc::interpolate(rhoD)*(1 - pc.interfaceFace)
    );
    if (epsFormY)
    {
        rhoDf *= alphacf;
        // Crust module: vapour diffusion through the pores of a dry crust,
        // rho D eps^n (n = 1.5: Bruggeman tortuosity); n = 1 (default) is
        // the fluid-fraction form above
        const particleCrust* crustPtr = coupling.crust();
        if (crustPtr && crustPtr->diffusionExponent() != 1)
        {
            rhoDf *= pow(alphacf, crustPtr->diffusionExponent() - 1);
        }
    }

    if (suspPtr && suspPtr->crustActive())
    {
        // Continuum crust: vapour diffusion through its pores
        rhoDf *= pow
        (
            fvc::interpolate(1 - suspPtr->crustSolids()),
            suspPtr->crustDiffusionExponent()
        );
        if (suspPtr->knudsenActive())
        {
            // Knudsen diffusion in series (nanoparticle crust pores)
            rhoDf *= fvc::interpolate(suspPtr->knudsenFactor());
        }
    }

    fvScalarMatrix YEqn
    (
        fvm::ddt(alphaRho2, Yv) + fvm::div(alphaRhoPhi2, Yv)
      - fvm::Sp(contErr2, Yv)
      - fvm::laplacian(rhoDf, Yv)
     ==
        pc.YsPsiG - fvm::Sp(pc.psiG(), Yv)
      + pc.YcYsG - fvm::Sp(pc.YcG, Yv)
      + fvOptions(alphaRho2, Yv)
    );
    YEqn.setValues(pc.liquidCells, pc.liquidYs);

    {
        // Guard (crust, late drying): a gas sliver whose gas volume
        // vanishes while alpha or alphac change gets a diagonal <= 0
        // (ddt minus the continuity-error term), which stops the DILU
        // preconditioner. Such cells keep their old value; normal cells
        // are untouched (no change to any other result).
        const scalarField Dg(YEqn.diag());
        DynamicList<label> badY;
        forAll(Dg, celli)
        {
            if (!(Dg[celli] > 0)) badY.append(celli);
        }
        if (returnReduceOr(badY.size()))
        {
            Info<< "YEqn: " << returnReduce(badY.size(), sumOp<label>())
                << " cell(s) with non-positive diagonal kept at old Yv"
                << endl;
            const scalarField Yold(Yv.primitiveField(), badY);
            // decoupled rows: any positive diagonal
            for (const label celli : badY) YEqn.diag()[celli] = 1;
            YEqn.setValues(badY, Yold);
        }
    }
    YEqn.relax();
    fvOptions.constrain(YEqn);
    YEqn.solve();
    fvOptions.correct(Yv);
    Yv.clamp_range(0, 1);
}
