    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      - fvm::Sp(contErr, U)
      + MRF.DDt(rho, U)
      + turbulence.divDevRhoReff(U)
      + coupling.ibSource(U)
      + coupling.capillaryImplicitSource(U, alpha1)
     ==
        fvOptions(rho, U)
    );

    UEqn.relax();

    fvOptions.constrain(UEqn);

    if (pimple.momentumPredictor())
    {
        solve
        (
            UEqn
         ==
            fvc::reconstruct
            (
                (
                    surfaceTensionForce()
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                ) * mesh.magSf()
            )
        );

        fvOptions.correct(U);

        K = 0.5*magSqr(U);
    }

    // Resolved particles: immersed-boundary direct forcing (as demInterFoam),
    // added before the pressure equation
    if (coupling.useDirectForcing())
    {
        for (label iter = 0; iter < max(coupling.nForcingIter(), 1); ++iter)
        {
            UEqn -= coupling.directForcing(U, iter > 0)();

            if (pimple.momentumPredictor())
            {
                solve
                (
                    UEqn
                 ==
                    fvc::reconstruct
                    (
                        (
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
    }
