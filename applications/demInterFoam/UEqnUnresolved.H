// Volume-averaged momentum equation for unresolved (point) particles,
// "model A": the fluid carries -alphac grad p and alphac rho g, the
// particles -Vp grad p (buoyancy) and the drag.
// The resolved immersed-boundary terms are kept for blended particles.
    MRF.correctBoundaryVelocity(U);

    const volScalarField& alphac = coupling.alphac();
    // Old-time value of alphac*rho: Euler ddt uses alphacRho.oldTime(), and
    // a freshly built field would return its current value there, i.e. the
    // new density times the old velocity. At a moving interface that is a
    // momentum source (rho^{n+1} - rho^n) U^n/dt which, with a density ratio
    // of 1000, accelerates the gas without bound (bubble columns diverged).
    volScalarField alphacRho("alphacRho", alphac*rho);
    alphacRho.oldTime() = alphac.oldTime()*rho.oldTime();
    const surfaceScalarField alphaRhoPhic("alphaRhoPhic", alphacf*rhoPhi);

    fvVectorMatrix UEqn
    (
        fvm::ddt(alphacRho, U)
      + fvm::div(alphaRhoPhic, U)
      + MRF.DDt(alphacRho, U)
      + turbulence->divDevRhoReff(rho, U)
      + coupling.ibSource(U)
      + coupling.unresolvedDragSource(U)
     ==
        fvOptions(rho, U)
    );

    if (suspPtr)
    {
        UEqn += suspPtr->divExtraStress(U);
    }
    UEqn.relax();

    fvOptions.constrain(UEqn);

    // Immersed-boundary direct forcing for resolved particles. The force is
    // computed from the forcing-free predicted velocity (Uhlmann 2005) and,
    // with nForcingIter > 1, re-applied to the re-solved velocity: the
    // implicit viscous operator spreads each correction, so a force taken
    // from the old-time velocity leaves a slip of order nu*dt/h^2 inside
    // the body (2-4x low drag at low Re)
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
                        coupling.surfaceTensionForce(alpha1)
                      - ghf*fvc::snGrad(rho)
                      - fvc::snGrad(p_rgh)
                    ) * mesh.magSf()
                )
            );

            fvOptions.correct(U);
        }
    }
