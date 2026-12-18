// Vapour mass fraction in the gas. Liquid cells (alpha1 > 0.5) hold the
// saturation value; across liquid/gas faces the diffusive flux is replaced
// by the implicit interface coupling YcG*(Ys - Yv) built in phaseChange.H.
// Evaporated mass enters the gas through the smeared source psiG with the
// interface composition Ys (DropletSMOKE++ / Hardt-Wondra).
if (evapActive)
{
    alphaRho2 = alpha2*rho2;

    const surfaceScalarField alphaRhoPhi2
    (
        "alphaRhoPhi2",
        alphaPhi2*fvc::interpolate(rho2)
    );

    const volScalarField::Internal contErr2
    (
        (fvc::ddt(alphaRho2) + fvc::div(alphaRhoPhi2))()
    );

    volScalarField rhoD
    (
        "rhoD",
        rho2*dimensionedScalar(sqr(dimLength)/dimTime, evap.D0)
    );
    forAll(rhoD, celli)
    {
        rhoD[celli] = rho2[celli]*evap.D(T[celli], pAmbient);
    }
    rhoD.correctBoundaryConditions();

    const surfaceScalarField rhoDf("rhoDf", fvc::interpolate(rhoD)*(1 - interfaceFace));

    fvScalarMatrix YEqn
    (
        fvm::ddt(alphaRho2, Yv) + fvm::div(alphaRhoPhi2, Yv)
      - fvm::Sp(contErr2, Yv)
      - fvm::laplacian(rhoDf, Yv)
     ==
        YsPsiG - fvm::Sp(psiG(), Yv)
      + YcYsG - fvm::Sp(YcG, Yv)
      + fvOptions(alphaRho2, Yv)
    );

    YEqn.setValues(liquidCells, liquidYs);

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

    if (gasCompPtr)
    {
        updateGasComposition();
        mixture.correctThermo();
        mixture.correct();
    }
}
