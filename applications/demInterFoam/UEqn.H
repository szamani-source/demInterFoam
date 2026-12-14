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
    }
