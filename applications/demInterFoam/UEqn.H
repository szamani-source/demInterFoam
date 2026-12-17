    MRF.correctBoundaryVelocity(U);

    fvVectorMatrix UEqn
    (
        fvm::ddt(rho, U) + fvm::div(rhoPhi, U)
      + MRF.DDt(rho, U)
      + turbulence->divDevRhoReff(rho, U)
      + coupling.ibSource(U)
      + coupling.capillaryImplicitSource(U, alpha1)
     ==
        fvOptions(rho, U)
    );

    if (suspPtr)
    {
        UEqn += suspPtr->divExtraStress(U);
    }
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
                    coupling.surfaceTensionForce(alpha1)
                  - ghf*fvc::snGrad(rho)
                  - fvc::snGrad(p_rgh)
                ) * mesh.magSf()
            )
        );

        fvOptions.correct(U);
    }

    // Immersed-boundary direct forcing, added before the pressure equation
    // so that the density-weighted p_rgh solve enforces div(U) = 0
    if (coupling.useDirectForcing())
    {
        UEqn -= coupling.directForcing(U)();

        if (pimple.momentumPredictor())
        {
            solve
            (
                UEqn
             ==
                fvc::reconstruct
                (
                    (
                        coupling.surfaceTensionForce(alpha1)
                      - ghf*fvc::snGrad(rho)
                      - fvc::snGrad(p_rgh)
                    ) * mesh.magSf()
                )
            );

            fvOptions.correct(U);
        }

        // Further forcing passes on the re-solved velocity: the implicit
        // viscous/convective operator spreads each correction, so one pass
        // leaves a slip of order nu*dt/h^2 inside the body
        for (label iter = 1; iter < coupling.nForcingIter(); ++iter)
        {
            UEqn -= coupling.directForcing(U, true)();

            if (pimple.momentumPredictor())
            {
                solve
                (
                    UEqn
                 ==
                    fvc::reconstruct
                    (
                        (
                            coupling.surfaceTensionForce(alpha1)
                          - ghf*fvc::snGrad(rho)
                          - fvc::snGrad(p_rgh)
                        ) * mesh.magSf()
                    )
                );

                fvOptions.correct(U);
            }
        }
    }
