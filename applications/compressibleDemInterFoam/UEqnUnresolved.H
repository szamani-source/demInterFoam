// Volume-averaged momentum equation for unresolved (point) particles, as
// demInterFoam's UEqnUnresolved.H ("model A": the fluid carries
// -alphac grad p and alphac rho g, the particles -Vp grad p and the drag),
// in the compressible form: the continuity error of the fluid-fraction
// weighted mass, d(alphac rho)/dt + div(alphac_f rhoPhi), is removed as in
// the stock compressible momentum equation.
    MRF.correctBoundaryVelocity(U);

    const volScalarField& alphac = coupling.alphac();
    // Old-time alphac*rho set explicitly (see demInterFoam): a freshly built
    // field would return the new density at the old time level
    volScalarField alphacRho("alphacRho", alphac*rho);
    alphacRho.oldTime() = alphac.oldTime()*rho.oldTime();
    const surfaceScalarField alphaRhoPhic("alphaRhoPhic", alphacf*rhoPhi);
    const volScalarField::Internal contErrc
    (
        (fvc::ddt(alphacRho) + fvc::div(alphaRhoPhic))()
    );

    fvVectorMatrix UEqn
    (
        fvm::ddt(alphacRho, U)
      + fvm::div(alphaRhoPhic, U)
      - fvm::Sp(contErrc, U)
      + MRF.DDt(alphacRho, U)
      + turbulence.divDevRhoReff(U)
      + coupling.ibSource(U)
      + coupling.unresolvedDragSource(U)
     ==
        fvOptions(rho, U)
    );

    UEqn.relax();

    fvOptions.constrain(UEqn);

    // Direct forcing for resolved (blended) particles, as in demInterFoam
    const bool predictForcing =
        coupling.useDirectForcing() && pimple.momentumPredictor();

    if (coupling.useDirectForcing() && !predictForcing)
    {
        UEqn -= coupling.directForcing(U)();
    }

    const label nSolve =
        predictForcing ? 1 + max(label(1), coupling.nForcingIter()) : 1;

    for (label iter = 0; iter < nSolve; ++iter)
    {
        if (predictForcing && iter > 0)
        {
            UEqn -= coupling.directForcing(U, iter > 1)();
        }

        if (pimple.momentumPredictor())
        {
            solve
            (
                UEqn
             ==
                fvc::reconstruct
                (
                    alphacf
                   *(
                        surfaceTensionForce()
                      - ghf*fvc::snGrad(rho)
                      - fvc::snGrad(p_rgh)
                    ) * mesh.magSf()
                )
            );

            fvOptions.correct(U);

            K = 0.5*magSqr(U);
        }
    }
